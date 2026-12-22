"""The round closing cap of an inner body: its shape, where it starts, how far it reaches, and how two caps nest.

At a height h above the start plane the cap is the true offset section there, shrunk inside itself by
k = sqrt(1 - (h / R)^3), R the reach (design/INNER-BODIES.md, rules 2 to 4). It leaves the body with no change of slope
or curvature and closes on one point at CLOSE_AT of the chord. Heights are square to the start plane, and every section
of the cap lies in a plane parallel to it. Along the cap s = sqrt(1 - h / R) runs from 1 at the start to 0 at the tip.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.interpolate import CubicSpline

from . import inner, offset, rounding

CLOSE_AT = 0.5
# The four conditions on a start (rule 3), and the caps' share of a pair's clearance (rule 4).
REACH_CHORDS = 0.35
MIN_THICK_MM = 1.0
END_BELOW_MM = 0.3
MIN_RADIUS_MM = 5.0
PAIR_GAP_MM = 0.001
PLANNED_GAP_MM = 0.0005           # what the plan may use of it: the drawn curves need the rest
# A shrunk section that stands out of the true one by less than this has not left it.
CONTAIN_MM = 0.001
# The start is searched for in steps of this, or of this share of the way to the end where that is more, then narrowed.
SEARCH_STEP_MM = 0.25
SEARCH_STEP_SHARE = 0.02
START_TOLERANCE_MM = 0.01
REACH_TOLERANCE_MM = 0.005
# Chord fractions of the sampled sections, and their spacing back from the end: from the first gap, growing to the last
# or to a share of the way to the end.
_THETA = np.pi * np.arange(61) / 60
FRACTIONS = 0.5 * (1 - np.cos(_THETA))
FIRST_GAP_MM, GAP_GROWTH, LAST_GAP_MM, GAP_SHARE = 0.1, 1.3, 1.5, 0.08
OUTLINE_LEVELS = np.linspace(1.0, 0.0, 81)
MODEL_LEVELS = np.r_[1.04, np.linspace(1.0, 0.1, 25), 0.06, 0.03]
GAP_LEVELS = np.r_[np.linspace(1.0, 0.1, 19), 0.05, 0.0]


def factor(s):
    """How much of the true section is left at s; all of it below the start, where s is over 1."""
    return np.sqrt(np.maximum(0.0, 1 - np.maximum(0.0, 1 - np.square(s)) ** 3))


def locate(wing, where):
    """The position of a place along the wing: an outer station's name, or {"up": mm}, {"outboard": mm} for where the
    line through the leading edges last passes that coordinate."""
    if isinstance(where, str):
        if where not in wing.outer.names:
            raise ValueError(f"The wing has no station {where}")
        return float(wing.outer.names.index(where))
    if not isinstance(where, dict) or len(where) != 1 or not set(where) <= {"up", "outboard"}:
        raise ValueError(f"A place is a station's name, {{'up': mm}} or {{'outboard': mm}}, not {where!r}")
    (key, value), = where.items()
    if not isinstance(value, (int, float)) or not math.isfinite(value):
        raise ValueError(f"{key} must be a number of mm, not {value!r}")
    side = np.array([p.origin for p in wing.planes]) @ getattr(wing.outer, key) - value
    at = np.flatnonzero((side[:-1] <= 0) != (side[1:] <= 0))
    if not len(at):
        raise ValueError(f"The leading edge nowhere passes {key} {value:g} mm")
    k = int(at[-1])
    return float(k + side[k] / (side[k] - side[k + 1]))


def _frame2(points):
    """Nose, chord axis, axis across it, chord, and the two skins' heights across it, of a (2, n, 3) section."""
    nose, tail = points[:, 0].mean(axis=0), points[:, -1].mean(axis=0)
    chord = float(np.linalg.norm(tail - nose))
    axis = (tail - nose) / chord
    middle = len(FRACTIONS) // 2
    across = points[0, middle] - points[1, middle]
    across = offset._unit(across - (across @ axis) * axis)
    return nose, axis, across, chord, (points - nose) @ across


def shrink(points, k, camber):
    """A (2, n, 3) section, given at FRACTIONS, shrunk by k about CLOSE_AT: as a whole, or with camber along its camber
    line and in thickness."""
    nose, axis, across, chord, y = _frame2(points)
    line = CubicSpline(_THETA, 0.5 * (y[0] + y[1]))
    x = (points - nose) @ axis / chord
    to = CLOSE_AT + k * (x - CLOSE_AT)
    theta = lambda x: np.arccos(np.clip(1 - 2 * x, -1.0, 1.0))  # noqa: E731
    if camber:
        y = line(theta(to)) + k * (y - line(theta(x)))
    else:
        y = line(theta(CLOSE_AT)) + k * (y - line(theta(CLOSE_AT)))
    return nose + (chord * to)[..., None] * axis + y[..., None] * across


def stands_out(points, camber, factors=np.linspace(0.02, 0.98, 25)):
    """The most a (2, n, 3) section, shrunk by any of the factors, stands out of itself across the chord."""
    nose, axis, across, chord, y = _frame2(points)
    skins = [CubicSpline(_THETA, side) for side in y]
    worst = -math.inf
    for k in factors:
        small = shrink(points, k, camber)
        theta = np.arccos(np.clip(1 - 2 * ((small - nose) @ axis) / chord, -1.0, 1.0))
        out = (small - nose) @ across
        worst = max(worst, float((out[0] - skins[0](theta[0])).max()), float((skins[1](theta[1]) - out[1]).max()))
    return worst


class Depth:
    """One depth of a wing near its end: the true offset sections there, sampled from the end inboard as they are
    needed, with a cubic along the span through each chord fraction."""

    def __init__(self, wing, d, end, radius=None):
        self.wing, self.d, self.end, self.radius = wing, float(d), float(end), radius
        noses = np.array([p.origin for p in wing.planes])
        self.along = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(noses, axis=0), axis=1))]
        self.top = self.length(self.end)
        self._z, self._rows, self._next, self._gap, self._spline = [], [], self.top - FIRST_GAP_MM, FIRST_GAP_MM, None

    def length(self, position):
        return float(np.interp(position, np.arange(len(self.along)), self.along))

    def position(self, length):
        return float(np.interp(length, self.along, np.arange(len(self.along))))

    def section(self, plane, position=None, **tags):
        """The true offset section on a plane, its nose rounded if this depth has a radius, or None."""
        found = self.wing.section(plane, self.d, position, **tags)
        return found if found is None or self.radius is None else self.shape(found)

    def shape(self, section):
        """The section with its nose rounded, and the most wall that added."""
        section = rounding.round_nose(section, self.radius)
        if "rounded" in section:
            section["rounded"]["extra_mm"] = float(self.wing.skin.wall(section["rounded"]["points"]).max()) - self.d
        return section

    def _sample_down_to(self, length):
        """Sections from the end to below a length along the wing. One that cannot be made ends the body there."""
        while self._next > 0 and (len(self._z) < 4 or self._z[-1] > length):
            z = self._next
            position = self.position(z)
            try:
                rows = self._sample(position)
                self._z.append(z)
                self._rows.append(rows)
            except rounding.RoundingRefusal as error:
                # too thin near the end to round: the end of what can be used, unless nothing at all can be
                self._z, self._rows, self._rounding = [], [], error
            except (offset.OffsetRefusal, ValueError):
                self._z, self._rows = [], []
            self._spline = None
            self._gap = min(self._gap * GAP_GROWTH, max(LAST_GAP_MM, GAP_SHARE * (self.top - z)))
            self._next = z - self._gap if z - self._gap > 0 or z == 0 else 0.0
            if z == 0:
                break

    def _sample(self, position):
        """The section at a position, as its points at FRACTIONS along each skin (2, 61, 3)."""
        section = self.section(self.wing.plane_at(position), position)
        if section is None:
            raise offset.OffsetRefusal("There is no inner section here")
        keys = {(side, f): (side, f) for side in ("upper", "lower") for f in FRACTIONS[1:-1]}
        points, frame = inner._lens_points(section, keys)
        return np.array([[frame["nose"], *(points[side, f] for f in FRACTIONS[1:-1]), end]
                         for side, end in (("upper", frame["P"][0]), ("lower", frame["P"][-1]))])

    def _sample_only(self, lengths):
        """Take these sections, up the wing, instead of sampling down from the end."""
        self._z = [float(z) for z in lengths[::-1]]
        self._rows = [self._sample(self.position(z)) for z in self._z]
        self._next, self._spline = 0.0, None

    @property
    def highest(self):
        """The length along the wing of the highest section sampled."""
        self._sample_down_to(self.top)
        if not self._z and getattr(self, "_rounding", None):
            raise self._rounding                         # no section anywhere takes the nose radius
        return self._z[0] if self._z else 0.0

    def rows(self, base, heights):
        """The true sections (n, 2, 61, 3) at heights above the plane base, on planes parallel to it."""
        heights = np.asarray(heights, float)
        start = self.length(self.wing.position_of(base))
        self._sample_down_to(start + min(0.0, heights.min()) - LAST_GAP_MM)
        if len(self._z) < 4:
            raise getattr(self, "_rounding", None) or offset.OffsetRefusal(
                "Too little of the offset is left to end in a cap")
        if self._spline is None:
            self._spline = CubicSpline(np.array(self._z[::-1]), np.array(self._rows[::-1]))
        c, knots = self._spline.c, self._spline.x
        side, row = np.arange(2)[None, :, None], np.arange(len(FRACTIONS))[None, None, :]
        up, z = -base.n, start + heights[:, None, None] * np.ones((1, 2, len(FRACTIONS)))
        for _ in range(12):                        # each row's own place on its plane
            i = np.clip(np.searchsorted(knots, z, side="right") - 1, 0, len(knots) - 2)
            dz = (z - knots[i])[..., None]
            a = c[:, i, side, row]
            points = ((a[0] * dz + a[1]) * dz + a[2]) * dz + a[3]
            slope = (3 * a[0] * dz + 2 * a[1]) * dz + a[2]
            miss = heights[:, None, None] - (points - base.origin) @ up
            if np.abs(miss).max() < 1e-9:
                break
            z = z + miss / (slope @ up)
        return points

    def measure(self, base):
        """Thickness and chord of the body on a plane."""
        _, _, _, chord, y = _frame2(self.rows(base, [0.0])[0])
        return {"thick_mm": float((y[0] - y[1]).max()), "chord_mm": chord}

    def room(self, base):
        """How far above a plane the true offset runs out."""
        return float((self.wing.plane_at(self.end).origin - base.origin) @ -base.n)

    def sampled(self, base):
        """How far above a plane there are sections to shrink."""
        return float((self.wing.plane_at(self.position(self.highest)).origin - base.origin) @ -base.n)

    def cap_rows(self, base, reach, levels, camber):
        true = self.rows(base, reach * (1 - np.square(levels)))
        return np.array([shrink(section, float(factor(s)), camber) for section, s in zip(true, levels)])

    def outline_radius(self, base, reach):
        """The least radius of the cap's outline seen from the side, leading edge over the tip to trailing edge."""
        rows = self.cap_rows(base, reach, OUTLINE_LEVELS, False)
        edges = np.concatenate([rows[:, :, 0].mean(axis=1), rows[-2::-1, :, -1].mean(axis=1)])
        q = np.r_[-OUTLINE_LEVELS, OUTLINE_LEVELS[-2::-1]]
        z, x = CubicSpline(q, (edges - base.origin) @ -base.n), CubicSpline(q, (edges - base.origin) @ base.a)
        at = np.linspace(-0.995, 0.995, 4001)
        bend = np.abs(z(at, 1) * x(at, 2) - x(at, 1) * z(at, 2)) / (z(at, 1) ** 2 + x(at, 1) ** 2) ** 1.5
        return float(1 / bend.max())

    def judge(self, base, reach=None, first=False):
        """The four conditions on a cap started on a plane (reach None: REACH_CHORDS of the chord there): what it
        measures, and what it misses. first stops at the first miss."""
        if min(self.room(base), self.sampled(base)) <= 0:
            room = self.room(base)
            return {"fits": False, "reach_mm": float(reach or 0.0), "end_below_run_out_mm": room,
                    "misses": [f"the offset runs out {abs(room):.2f} mm {'above' if room > 0 else 'below'} the start"]}
        found = self.measure(base)
        found["reach_mm"] = REACH_CHORDS * found["chord_mm"] if reach is None else float(reach)
        found["reach_chords"] = found["reach_mm"] / found["chord_mm"]
        found["end_below_run_out_mm"] = self.room(base) - found["reach_mm"]
        misses = []
        if found["thick_mm"] < MIN_THICK_MM:
            misses.append(f"it is {found['thick_mm']:.2f} mm thick at the start, under {MIN_THICK_MM:g}")
        below = found["end_below_run_out_mm"]
        if below <= 0:
            misses.append(f"the cap would end {-below:.2f} mm past where the offset runs out")
        elif below < END_BELOW_MM:
            misses.append(f"the cap would end {below:.2f} mm below where the offset runs out, under {END_BELOW_MM:g}")
        found["fits"] = found["reach_mm"] < min(self.room(base), self.sampled(base))
        if not found["fits"] and below > 0:
            misses.append("there are no offset sections up to the cap's end")
        if not (misses and first) and found["fits"]:
            found["outline_radius_mm"] = self.outline_radius(base, found["reach_mm"])
            if found["outline_radius_mm"] < MIN_RADIUS_MM:
                misses.append(f"the cap's outline is only {found['outline_radius_mm']:.2f} mm round, under "
                              f"{MIN_RADIUS_MM:g}")
        return {**found, "misses": misses}


# ---------------------------------------------------------------- two caps of a pair
def model(rows):
    """inner.InnerModel of (n, 2, m, 3) section rows."""
    count = rows.shape[2]
    anchors = [0, *range(4, count - 4, 4), count - 1]
    last = count - 1
    return inner.InnerModel([{"upper": section[0][::-1], "lower": section[1],
                              "anchors": {"upper": [last - i for i in anchors[::-1]], "lower": anchors}}
                             for section in rows])


# The searches for a gap start at these of the nearest samples on each skin, and two skins' nearest points this close in
# distance are one point on a shared edge.
GAP_SEEDS = (0, 3, 8)
SAME_EDGE_MM = 1e-6
GAP_CANDIDATES = 250


def signed_gap(shallow, points, chunk=4000):
    """Distance of each point to a body modelled by inner.InnerModel, negative for a point outside it."""
    from scipy.spatial import cKDTree

    best, inner_side = np.full((2, len(points)), np.inf), np.zeros((2, len(points)), bool)
    middle = [s.sample(1.0, [s.M / 2])[0] for s in shallow.halves]
    for h, surface in enumerate(shallow.halves):
        mine = shallow.labels[:, 0] == h
        labels, tree = shallow.labels[mine], cKDTree(shallow.cloud[mine])
        e = surface.evaluate([surface.M / 2], [1.0])
        inward = 1.0 if np.cross(e["Xt"], e["Xs"])[0] @ (middle[1 - h] - middle[h]) > 0 else -1.0

        def jets(t, s, surface=surface):
            e = surface.evaluate(t, s)
            return e["X"], e["Xt"], e["Xs"], e["Xtt"], e["Xts"], e["Xss"]

        bounds = ((0.0, surface.M - 1.0), (0.0, surface.K - 1.0))
        near = tree.query(points, k=max(GAP_SEEDS) + 1)[1]
        for seed in GAP_SEEDS:
            for lo in range(0, len(points), chunk):
                p, at = points[lo:lo + chunk], labels[near[lo:lo + chunk, seed]]
                t, s, dist, foot = offset._station_foot(jets, p, at[:, 1], at[:, 2], bounds)
                e = surface.evaluate(t, s)
                side = inward * ((p - foot) * np.cross(e["Xt"], e["Xs"])).sum(1)
                better = np.flatnonzero(dist < best[h, lo:lo + chunk])
                best[h, lo + better], inner_side[h, lo + better] = dist[better], side[better] >= 0
    nearer = best.argmin(axis=0)
    inside = inner_side[nearer, np.arange(len(points))]
    shared = np.abs(best[0] - best[1]) <= SAME_EDGE_MM
    return np.where(np.where(shared, inner_side.all(axis=0), inside), 1.0, -1.0) * best.min(axis=0)


def least_gap(shallow, points):
    """The least of signed_gap over the points, and the point it is at.

    Each point's nearest sample and the tangent plane there give a quick reading, no larger than the gap but for the
    skin's own curve. Only the GAP_CANDIDATES smallest are measured. Where the bodies cross the reading is negative, but
    not always the lowest there is."""
    label = shallow.labels[shallow.tree.query(points)[1]]
    quick = np.empty(len(points))
    for h, surface in enumerate(shallow.halves):
        mine = np.flatnonzero(label[:, 0] == h)
        for part in np.array_split(mine, math.ceil(len(mine) / 4000)) if len(mine) else ():
            e = surface.evaluate(label[part, 1], label[part, 2])
            normal = offset._unit(np.cross(e["Xt"], e["Xs"]))
            quick[part] = np.abs(((points[part] - e["X"]) * normal).sum(axis=1))
    chosen = points[np.argsort(quick)[:GAP_CANDIDATES]]
    gap = signed_gap(shallow, chosen)
    return float(gap.min()), chosen[int(gap.argmin())]


def cap_gap(shallow_model, deep, base, reach, camber):
    """The least gap from a deeper body's cap to the shallower one's."""
    return least_gap(shallow_model, deep.cap_rows(base, reach, GAP_LEVELS, camber).reshape(-1, 3))[0]


def nested_reach(shallower, deep, base, reach, camber):
    """The longest reach, no more than the one given, that keeps the deeper cap the pair's clearance less
    PLANNED_GAP_MM from every shallower one: shallower lists (Depth, reach)."""
    models = [(model(other.cap_rows(base, r, MODEL_LEVELS, camber)), deep.d - other.d) for other, r in shallower]
    holds = lambda r: all(cap_gap(m, deep, base, r, camber) >= gap - PLANNED_GAP_MM for m, gap in models)  # noqa: E731
    high = min([reach, *(r - (deep.d - other.d) for other, r in shallower)])      # tip to tip, straight up
    if high > 0 and holds(high):
        return high
    low = high
    while low > 0.3 * reach:
        low, high = 0.93 * low, low
        if holds(low):
            break
    else:
        raise offset.OffsetRefusal(f"No cap at {deep.d:g} mm keeps the pair's clearance")
    while high - low > REACH_TOLERANCE_MM:
        middle = 0.5 * (low + high)
        low, high = (middle, high) if holds(middle) else (low, middle)
    return low


# ---------------------------------------------------------------- where the caps start
def needs_camber(depths, base):
    """Whether any of the depths' sections from the start plane up leaves itself when shrunk as a whole."""
    for depth in depths:
        reach = min(REACH_CHORDS * depth.measure(base)["chord_mm"], 0.98 * depth.sampled(base))
        for section in depth.rows(base, reach * np.array([0.0, 0.5, 1.0])):
            if stands_out(section, False) > CONTAIN_MM:
                return True
    return False


def _reaches(depths, partners, base, pinned, first=False):
    """Judge every depth's cap on one start plane, shallowest first, each deeper of a pair shortened to nest."""
    out, camber = {}, None
    for depth in sorted(depths, key=lambda x: x.d):
        found = depth.judge(base, pinned.get(depth.d), first)
        with_ = [(other, out[other.d]["reach_mm"]) for other in depths
                 if other.d < depth.d and frozenset((other.d, depth.d)) in partners]
        # shortened, a cap has a rounder outline and more room above it, so what it misses is judged again
        if with_ and depth.d not in pinned and "thick_mm" in found and not (first and found["thick_mm"] < MIN_THICK_MM):
            camber = needs_camber(depths, base) if camber is None else camber
            room = 0.999 * min(depth.room(base), depth.sampled(base))
            reach = nested_reach(with_, depth, base, min(found["reach_mm"], room), camber)
            if reach < found["reach_mm"]:
                found = {**depth.judge(base, reach, first), "shortened_from_mm": found["reach_mm"]}
        out[depth.d] = found
        if first and found["misses"]:
            break
    return out


def place(depths, partners=frozenset(), *, seam=None, start=None, reaches=None):
    """Where the caps of depths that share a start plane begin and how far they reach.

    Without a pinned start it is the furthest one that meets the four conditions for every depth. Returns (position,
    plane, {depth: measures}, camber) or raises OffsetRefusal. partners holds a frozenset of two depths per pair. A
    pinned start or reach only has to leave room for the cap; what it misses is listed with its measures."""
    wing, reaches = depths[0].wing, reaches or {}
    if start is None:
        start = _furthest(depths, partners, seam, reaches)
    base = wing.plane_at(start)
    for depth in depths:
        if start >= depth.end:
            raise offset.OffsetRefusal(f"The {depth.d:g} mm offset runs out below the cap's start")
    found = _reaches(depths, partners, base, reaches)
    for depth in depths:
        if not found[depth.d]["fits"]:
            raise offset.OffsetRefusal(f"The {depth.d:g} mm offset runs out {depth.room(base):.2f} mm above the cap's "
                                       f"start, short of its {found[depth.d]['reach_mm']:.2f} mm reach")
        if seam is not None and start < seam - 1e-9:       # more than a rounding of its position
            found[depth.d]["misses"].append("the cap starts below the top print seam")
    return start, base, found, needs_camber(depths, base)


def _furthest(depths, partners, seam, reaches):
    lead = depths[0]
    floor = lead.length(seam or 0.0)
    top = min(depth.top for depth in depths)
    if top <= floor:
        least = min(depths, key=lambda x: x.top)
        raise offset.OffsetRefusal(f"The {least.d:g} mm offset runs out below the top print seam")

    def good(z, nested=partners):
        try:
            found = _reaches(depths, nested, lead.wing.plane_at(lead.position(z)), reaches, True)
        except rounding.RoundingRefusal:
            raise
        except offset.OffsetRefusal:                    # no cap of the pair's clearance fits here
            return False
        return not any(f["misses"] for f in found.values())

    # Nesting the caps is slow to work out, so first without it. Shortened caps can start a little further out than that,
    # so with it from there outboard while it is good, or inboard if it is not.
    highest = top - END_BELOW_MM
    z = _scan(lambda z: good(z, frozenset()), top, highest, floor)
    if partners and (z is None or not good(z)):
        z = _scan(good, top if z is None else z, highest if z is None else z - SEARCH_STEP_MM, floor)
    elif partners:
        beyond = z + SEARCH_STEP_MM
        while beyond < highest and good(beyond):
            z, beyond = beyond, beyond + SEARCH_STEP_MM
        z = _narrow(good, z, beyond)
    if z is None:
        found = _reaches(depths, partners, lead.wing.plane_at(lead.position(floor)), reaches)
        missed = {d: ", and ".join(f["misses"]) for d, f in found.items() if f["misses"]}
        why = "; ".join(f"at {d:g} mm deep {m}" if len(depths) > 1 else m for d, m in missed.items())
        raise offset.OffsetRefusal("No cap start " + ("above the top print seam" if seam else "on the wing")
                                   + f" works. At the lowest, {why}")
    return lead.position(z)


def _scan(good, above, z, floor):
    """The furthest good length along the wing, from z inboard to the floor, or None; above is known to be bad."""
    top = above
    while not good(z := max(z, floor)):
        if z == floor:
            return None
        above, z = z, z - max(SEARCH_STEP_MM, SEARCH_STEP_SHARE * (top - z))
    return _narrow(good, z, above)


def _narrow(good, z, above):
    """The furthest good length between z, which is good, and above, which is not, to START_TOLERANCE_MM."""
    while above - z > START_TOLERANCE_MM:
        middle = 0.5 * (z + above)
        z, above = (middle, above) if good(middle) else (z, middle)
    return z


QUICK_SECTIONS = 9


def fits_at(wing, d, start, *, radius=None, reach=None, pinned=False, outline=True):
    """Whether a cap started at one position leaves room for itself and, unless the start is pinned, meets the conditions
    on thickness, end and (with outline) outline radius: judge()'s answer from a few sections near the start, without
    looking for the offset's end."""
    along = Depth(wing, d, wing.last, radius)
    base, low = wing.plane_at(start), along.length(start)
    try:
        if not wing.holds(base, d, start):
            return False
        _, _, _, chord, y = _frame2(along._sample(start))
        if not pinned and (y[0] - y[1]).max() < MIN_THICK_MM:
            return False
        reach = REACH_CHORDS * chord if reach is None else reach
        # the furthest position the offset must still hold, square to the start plane
        above = Cap(along, start, reach, False)
        need = reach + (0.0 if pinned else END_BELOW_MM)
        if need >= above._heights[-1]:
            return False
        plane, position = above.plane(need)
        if position > wing._limit(d) or not wing.holds(plane, d, position):
            return False
        if pinned or not outline:
            return True
        top = along.length(above.plane(reach)[1])
        along._sample_only(np.linspace(low, top, QUICK_SECTIONS))
        return along.outline_radius(base, reach) >= MIN_RADIUS_MM
    except rounding.RoundingRefusal:
        raise
    except offset.OffsetRefusal:
        return False


# ---------------------------------------------------------------- the cap itself
class Cap:
    """The closing cap on its own true offset sections, one made for each height asked for."""

    def __init__(self, depth, start, reach, camber):
        self.depth, self.start, self.reach, self.camber = depth, float(start), float(reach), bool(camber)
        self.base = depth.wing.plane_at(self.start)
        self.up = -self.base.n
        k = int(self.start)
        planes = [self.base, *depth.wing.planes[k + 1:]]
        self._heights = np.array([(p.origin - self.base.origin) @ self.up for p in planes])
        self._positions = np.r_[self.start, np.arange(k + 1, len(depth.wing.planes))]
        self._true = {}

    def plane(self, h):
        """The plane h above the start, its origin on the line through the outer noses, and its position."""
        k = int(np.flatnonzero(self._heights[1:] >= h)[0])
        f = (h - self._heights[k]) / (self._heights[k + 1] - self._heights[k])
        position = float((1 - f) * self._positions[k] + f * self._positions[k + 1])
        near = self.depth.wing.plane_at(position)
        origin = near.origin + (h - (near.origin - self.base.origin) @ self.up) * self.up
        a = near.a - (near.a @ self.up) * self.up
        return offset.Plane(origin, a, np.cross(self.base.n, a)), position

    def true(self, s):
        """The true section at s, its frame, and the camber line across its chord as a function of the fraction."""
        if s not in self._true:
            plane, position = self.plane(self.reach * (1 - s * s))
            section = self.depth.section(plane, position)
            if section is None:
                raise offset.OffsetRefusal(f"No inner section {self.reach * s * s:.2f} mm below the cap's tip")
            inside = np.unique(np.r_[FRACTIONS[4:-4:4], CLOSE_AT])
            points, frame = inner._lens_points(section, {(side, f): (side, f) for side in ("upper", "lower")
                                                         for f in inside})
            across = np.cross(plane.n, frame["axis"])
            middle = [0.5 * (points["upper", f] + points["lower", f]) for f in inside]
            line = CubicSpline(np.r_[0.0, inside, 1.0], np.r_[0.0, [(m - frame["nose"]) @ across for m in middle], 0.0])
            centre = middle[int(np.flatnonzero(inside == CLOSE_AT)[0])]
            self._true[s] = section, frame, across, line, centre
        return self._true[s]

    def shrunk(self, s, points):
        """Points of the true section at s, where the cap has them."""
        _, frame, across, line, centre = self.true(s)
        k, points = float(factor(s)), np.asarray(points, float)
        if not self.camber:
            return centre + k * (points - centre)
        x = (points - frame["nose"]) @ frame["axis"] / frame["chord"]
        to = CLOSE_AT + k * (x - CLOSE_AT)
        y = line(to) + k * ((points - frame["nose"]) @ across - line(x))
        return frame["nose"] + (frame["chord"] * to)[..., None] * frame["axis"] + np.asarray(y)[..., None] * across

    def section(self, s):
        section = dict(self.true(s)[0])
        plane = section["plane"]
        section["points"] = self.shrunk(s, section["points"])
        section["outline"] = plane.to_2d(section["points"])
        section["corners"] = [{**c, "xyz": self.shrunk(s, c["xyz"]).tolist()} for c in section["corners"]]
        for corner in section["corners"]:
            corner["xy"] = plane.to_2d(np.array(corner["xyz"])).tolist()
        section.update(kind="cap", cap_s_mm=self.reach * (1 - s * s), closing_factor=float(factor(s)))
        return section

    def guide_rows(self, s, keys):
        """Where each guide crosses the cap at s."""
        section, frame = self.true(s)[:2]
        points, _ = inner._lens_points(section, {key: key for key in keys if isinstance(key, tuple)})
        points["le"], points["te"] = frame["nose"], frame["P"][0]
        return {key: self.shrunk(s, points[key]) for key in keys}

    @property
    def tip(self):
        return self.true(0.0)[4]

    def leaves(self, s):
        """How far the cap stands out of the true section at s."""
        section, frame = self.true(s)[:2]
        plane = section["plane"]
        true = plane.to_2d(inner._dense(frame["P"][:frame["cut"] + 1], 4)), \
            plane.to_2d(inner._dense(frame["P"][frame["cut"]:], 4))
        loop = np.vstack([true[0], true[1][1:]])
        return outside(plane.to_2d(self.shrunk(s, frame["P"])), loop)


def outside(points, loop):
    """The furthest any of the points stands outside a closed outline, 0 where none does."""
    a, b = loop, np.roll(loop, -1, axis=0)
    p = points[:, None]
    above = (a[:, 1] > p[..., 1]) != (b[:, 1] > p[..., 1])
    rise = np.where(b[:, 1] == a[:, 1], 1.0, b[:, 1] - a[:, 1])
    crosses = above & (p[..., 0] < a[:, 0] + (p[..., 1] - a[:, 1]) * (b[:, 0] - a[:, 0]) / rise)
    out = points[crosses.sum(axis=1) % 2 == 0]
    if not len(out):
        return 0.0
    step = b - a
    f = np.clip(((out[:, None] - a) * step).sum(-1) / np.maximum((step * step).sum(-1), 1e-300), 0.0, 1.0)
    return float(np.linalg.norm(out[:, None] - (a + f[..., None] * step), axis=2).min(axis=1).max())
