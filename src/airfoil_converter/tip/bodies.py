"""The inner bodies of a wing: one closed body per depth, with its sections, guides, tip point and measured wall.

build() takes an OuterWing and the depths, places the closing caps (closing), and gives back a ClosedBody per depth or
the reason there is none; one refused depth never costs the others. What is written follows what SolidWorks was proven
to build in design/inner-bodies/spike (design/INNER-BODIES.md, rule 7). Nothing here writes a file.
"""

from __future__ import annotations

import contextlib
import math
from dataclasses import dataclass, field

import numpy as np

from .. import export, geometry, writer
from . import closing, inner, offset
from .closing import CLOSE_AT

# Guide fractions on each skin. The outer wing's 47.5 and 50 % are 45 and 55 % here: a guide within GUIDE_CLEAR of where
# the cap closes would run up its crest and turn square into the tip within a hundredth of a millimetre.
FRACTIONS = (0.01, 0.02, 0.035, 0.05, 0.075, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.45, 0.55, 0.60, 0.75, 0.90, 0.95)
GUIDE_CLEAR = 0.025
STEP_MM = 0.011                   # no two written rows closer than this (the outer S3F curves' own limit)
WALL_MM = 0.005
# Heights in the cap, as s, at which every guide has a row. Only the first also gets a section: SolidWorks refused or
# could not reopen bodies with more of them beside the guides.
CAP_LEVELS = (0.95, 0.90, 0.84, 0.78, 0.71, 0.64, 0.56, 0.46, 0.34)
CAP_SECTION_UP_TO = 0.15          # of the reach
# Past the last height each row stands at this times the s before it: the first that keeps the guides within the turn.
# SolidWorks has built 0.60 and 0.65. Closer rows turn less each, so 0.70 is there for a cap neither will do for; it has
# not been tried. Where none will do, a guide's last rows are dropped, at the proven ratios first.
PROVEN_RATIOS = (0.60, 0.65)
ROW_RATIOS = (*PROVEN_RATIOS, 0.70)
CUT_RATIOS = (0.65, 0.60, 0.70)
# The most a guide may turn between two rows near the tip. The outer sections do not carry the outer guides' last rows,
# so this is what S3F's own outer guides turn there, which SolidWorks builds.
TURN_LIMIT_DEG = 26.11
# The last row before the tip may move this far to bring two guides in line there. S3F needs 0.00005 mm; a cap three
# times as long needs 0.001, still far under the 0.01 mm the printer can show.
END_MOVE_MM = 0.002
GAP_FRACTIONS = (0.25, 0.5, 0.75)
SHORTEN_BY, SHORTEN_TRIES = 0.99, 4


@dataclass
class ClosedBody:
    d: float
    stem: str
    sections: list                 # the true offset sections, then one of the cap
    drawn: list                    # inner.draw_section of each: the upper and lower halves, joined at the nose
    guides: dict                   # feature name to rows; the last row is the tip
    roles: dict                    # feature name to export role
    tip: np.ndarray
    tip_row: str
    pairs: list                    # the guides to hold in line at the tip, as plan.boundary_plan takes them
    cap: dict
    report: dict = field(repr=False)
    notes: tuple = ()              # what a person should know about the body (row_skin.InnerBody.notes)
    model: object = field(repr=False, default=None)     # inner.InnerModel of the last sections and the cap, as drawn
    cap_points: object = field(repr=False, default=None)


@dataclass
class Result:
    bodies: dict                   # depth to ClosedBody
    refused: dict                  # depth to why there is none
    pairs: list                    # what was measured between the two bodies of each pair
    deepest: dict = field(default_factory=dict)     # refused depth to the deepest that works, or None


@contextlib.contextmanager
def _minimum_step(mm):
    """The least step between written rows, which draw_section thins to, set to mm and put back after."""
    before = geometry.MIN_STEP
    geometry.MIN_STEP = mm
    try:
        yield
    finally:
        geometry.MIN_STEP = before


def stem_of(d):
    """in150 for 1.5 mm; in1505 for 1.505."""
    whole = f"{d * 100:.6f}".rstrip("0").rstrip(".")
    return export.wing_base("in" + whole.replace(".", "p").rjust(3, "0"))


def region(wing, section):
    """Which part of the wing a section is in, by the outer stations' kinds."""
    if section["kind"] == "cap":
        return "closing cap"
    kind = wing.outer.kinds[math.ceil(section["start"] - 1e-9)]
    return "outer cap" if kind == "cap" else kind


def _spread(values, labels):
    return {str(name): {"min_mm": float(values[labels == name].min()), "max_mm": float(values[labels == name].max())}
            for name in dict.fromkeys(labels.tolist())}


# ---------------------------------------------------------------- the whole job
def build(wing, depths, *, pairs=(), top_seam=None, starts=None, reaches=None, nose_radius=None, fractions=FRACTIONS,
          turn_limit_deg=TURN_LIMIT_DEG, progress=None):
    """The inner bodies of a row_skin.OuterWing at depths (mm).

    pairs: two depths each; a pair shares its cap's start plane, and the deeper cap is shortened to keep the clearance.
    top_seam: the place (closing.locate) no cap may start below. starts: depth to a pinned place for its cap's start.
    reaches: depth to a pinned reach (mm). nose_radius: one radius (mm) for every depth, or depth to radius.
    Raises ValueError for a request that makes no sense; a depth that cannot be made is in the result's refused."""
    note = progress or (lambda message: None)
    depths, partners, pins, reaches, radii = _request(wing, depths, pairs, starts, reaches, nose_radius, fractions)
    seam = None if top_seam is None else closing.locate(wing, top_seam)
    result = Result({}, {}, [])

    def refuse(d, why, placed=False):
        if placed:
            also = "Depth is not the cause: at this depth there is room for a closing cap"
        else:
            deepest = result.deepest[d] = deepest_offset(wing, seam, pins.get(d), reaches.get(d), radii[d], below=d)
            also = f"The deepest offset that works is {deepest:.2f} mm" if deepest else \
                "No shallower offset leaves room for a closing cap there either"
        result.refused[d] = f"{d:g} mm: {why}. {also}"
        note(f"refused {result.refused[d]}")

    with _minimum_step(1.01 * STEP_MM):          # so that rounding a row cannot bring two closer than STEP_MM
        made = {}
        for d in depths:
            try:
                if not wing.holds(wing.planes[0], d, 0.0):
                    raise offset.OffsetRefusal("The offset leaves no section in the centre plane")
                body = wing.offset(d)
                made[d] = body, closing.Depth(wing, d, body.end, radii[d])
                note(f"{d:g} mm: offset, ends near {wing.outer.names[round(body.end)]}")
            except offset.OffsetRefusal as error:
                refuse(d, error)
        for group in _groups(depths, partners):
            placed, members = None, [d for d in group if d in made]
            while members and placed is None:
                try:
                    start = next((pins[d] for d in members if d in pins), None)
                    placed = closing.place([made[d][1] for d in members], partners, seam=seam, start=start,
                                           reaches={d: reaches[d] for d in members if d in reaches})
                except offset.OffsetRefusal as error:
                    # the deepest goes first: it has the least room, and the others may still share a start
                    refuse(members.pop(), error)
            for d in members:
                try:
                    shallower = [result.bodies[e] for e in members if e < d and e in result.bodies
                                 and frozenset((d, e)) in partners]
                    close = lambda: _close(wing, *made[d], placed, fractions, turn_limit_deg, note)  # noqa: E731
                    result.bodies[d], gaps = _nested(close, shallower, made[d][1], placed, d in reaches, note)
                    result.pairs += gaps
                except offset.OffsetRefusal as error:
                    refuse(d, error, placed=True)
    result.pairs.sort(key=lambda pair: pair["depths_mm"])
    return result


def _nested(close, shallower, depth, placed, pinned, note):
    """A closed body and its gap to each shallower body of a pair. Where the drawn curves lose the clearance the plan
    kept, the cap is shortened a little more, unless its reach is pinned: then the pair is only marked as failing."""
    _, base, measures, _ = placed
    for _ in range(SHORTEN_TRIES):
        body = close()
        gaps = [_pair(other, body) for other in shallower]
        if pinned or all(gap["passes"] for gap in gaps):
            return body, gaps
        before = measures[depth.d]
        reach = SHORTEN_BY * before["reach_mm"]
        note(f"{depth.d:g} mm: gap {min(gap['least_gap_in_caps_mm'] for gap in gaps):.4f} mm, reach cut to {reach:.2f}")
        measures[depth.d] = {**depth.judge(base, reach),
                             "shortened_from_mm": before.get("shortened_from_mm", before["reach_mm"])}
    raise offset.OffsetRefusal("The drawn cap does not keep the pair's clearance")


def _request(wing, depths, pairs, starts, reaches, nose_radius, fractions):
    number = lambda v: isinstance(v, (int, float)) and v is not True and math.isfinite(v) and v > 0  # noqa: E731
    depths = list(depths)
    if not depths or not all(map(number, depths)) or len(set(depths)) != len(depths):
        raise ValueError("Give one or more different depths, each a number of mm above 0")
    depths = sorted(float(d) for d in depths)
    partners = set()
    for pair in pairs:
        if len(set(pair)) != 2 or not set(pair) <= set(depths):
            raise ValueError(f"A pair is two of the depths asked for, not {tuple(pair)}")
        partners.add(frozenset(float(d) for d in pair))
    starts, reaches = dict(starts or {}), dict(reaches or {})
    radii = nose_radius if isinstance(nose_radius, dict) else {d: nose_radius for d in depths}
    for what, asked in (("start", starts), ("reach", reaches), ("nose radius", radii)):
        if not set(asked) <= set(depths):
            raise ValueError(f"A {what} is given for a depth not asked for")
    if not all(map(number, reaches.values())) or not all(r is None or number(r) for r in radii.values()):
        raise ValueError("A reach and a nose radius are numbers of mm above 0")
    radii = {d: radii.get(d) for d in depths}
    pins = {float(d): closing.locate(wing, place) for d, place in starts.items()}
    for group in _groups(depths, partners):
        if len({pins[d] for d in group if d in pins}) > 1:
            raise ValueError("The two bodies of a pair share one start: pin them at the same place")
        if len({radii[d] for d in group}) > 1:
            raise ValueError("The two bodies of a pair take one nose radius")
    for f in fractions:
        if not 0 < f < 1 or abs(f - CLOSE_AT) <= GUIDE_CLEAR + 1e-9:
            raise ValueError(f"No guide may run at {100 * f:g} % of the chord: the cap closes at {100 * CLOSE_AT:g} %, "
                             f"and guides stay more than {100 * GUIDE_CLEAR:g} % from it")
    return depths, frozenset(partners), pins, {float(d): float(r) for d, r in reaches.items()}, radii


def _groups(depths, partners):
    """The depths in sets joined by pairs, each set from the shallowest to the deepest."""
    groups = [{d} for d in depths]
    for pair in partners:
        joined = set().union(*(g for g in groups if g & pair))
        groups = [g for g in groups if not g & pair] + [joined]
    return sorted((sorted(g) for g in groups), key=lambda g: g[0])


# ---------------------------------------------------------------- the deepest offset that works
def has_room(wing, d, seam=None, start=None, reach=None, radius=None, outline=True):
    """Whether an offset leaves room for a closing cap: at its pinned start, or at the lowest place it may start. The
    wing thins toward the tip, so an offset with no room there has none further out."""
    floor = start if start is not None else seam or 0.0
    return wing.holds(wing.planes[0], d, 0.0) and closing.fits_at(
        wing, d, floor, radius=radius, reach=reach, pinned=start is not None, outline=outline)


def deepest_offset(wing, seam=None, start=None, reach=None, radius=None, below=math.inf):
    """The deepest offset under a depth, in hundredths of a mm, with room for its cap, or None.

    Found on the conditions that take a section or two to check, and only then on the outline."""
    if not math.isfinite(below):
        below = wing.deepest(0.0) + 0.01
    high = math.ceil(100 * below - 1e-6)
    for outline in (False, True):
        works = lambda steps: has_room(wing, steps / 100, seam, start, reach, radius, outline)  # noqa: E731, B023
        if outline and (high == 1 or works(high - 1)):
            break
        low = 0
        while high - low > 1:
            middle = (low + high) // 2
            low, high = (middle, high) if works(middle) else (low, middle)
    return (high - 1) / 100 if high > 1 else None


# ---------------------------------------------------------------- one closed body
def _close(wing, body, depth, placed, fractions, turn_limit, note):
    start, base, measures, camber = placed
    d, measures = body.d, measures[body.d]
    cap = closing.Cap(depth, start, measures["reach_mm"], camber)
    sections, drawn, wall = wing.written(body, base, fractions, depth.shape if depth.radius else None)
    blunt = next((s for s, item in zip(sections, drawn) if item["blunt"]), None)
    if blunt is not None:
        raise offset.OffsetRefusal(f"The inner trailing edge stays blunt near {wing._near(blunt)}, and the closing cap "
                                   "is only made for a sharp one; a deeper offset closes it")
    note(f"{d:g} mm: {len(sections)} sections below the cap")
    below = len(sections)
    level = next(s for s in CAP_LEVELS if 1 - s * s <= CAP_SECTION_UP_TO)
    sections = [*sections, cap.section(level)]
    drawn = [*drawn, inner.draw_section(sections[-1], fractions, fractions)]
    for item in drawn:                    # one trailing-edge point, not two a rounding error apart
        if np.linalg.norm(item["lower"][-1] - item["upper"][0]) < 1e-9:
            item["lower"][-1] = item["upper"][0]

    stem = stem_of(d)
    names = inner._guide_layout(stem, fractions, (None, None), False)[2]
    tip = cap.tip
    tip_row = writer.format_points([tuple(tip)]).removesuffix(writer.LINE_ENDING)
    tip = np.array(inner.xyz(tip_row))
    made, cut = {}, {}
    turn_of = lambda rows: inner.guide_arrival(rows, cap.up)["max_turn_deg"]  # noqa: E731

    def turn_at(ratio):
        try:
            made[ratio] = _guide_rows(cap, drawn, names, ratio, cap.tip)
        except offset.OffsetRefusal:                 # a section just under the tip that cannot be made
            return math.inf
        return turn_of({key: np.vstack([*rows, tip]) for key, rows in made[ratio][0].items()})

    def turn_cut(ratio):
        if ratio not in made:
            return math.inf
        cut[ratio] = _cut_guides(made[ratio][0], drawn, names, tip, turn_limit)
        return turn_of(cut[ratio][0])

    ratio, turns = _row_ratio(turn_at, turn_cut, turn_limit)
    if ratio not in made:
        raise offset.OffsetRefusal("The sections just under the cap's tip cannot be made")
    guides, approach, dropped = cut.get(ratio) or _cut_guides(made[ratio][0], drawn, names, tip, turn_limit)
    reached = made[ratio][1]
    pairs, readings = inner._tangent_pairs(guides, names, drawn[-1]["axis"], tip, False, cap.up, approach, CLOSE_AT,
                                           END_MOVE_MM)
    note(f"{d:g} mm: guides at row ratio {ratio:g}")

    levels = [level, *reached]
    leaves = max(cap.leaves(s) for s in levels if s > 1e-3)
    named = {names[key][0]: value for key, value in guides.items()}
    round_nose = any("rounded" in s for s in sections) or drawn[-1]["cut"]["how"] == "offset nose"
    model_sections = _as_drawn(drawn, guides, names, fractions, cap.up, round_nose)
    report, failures = _measure(wing, d, sections, drawn, named, model_sections, tip, below, turn_limit, readings, cap)
    if leaves > closing.CONTAIN_MM:
        failures.append(f"the cap stands {leaves:.4f} mm out of the true section")
    report = {
        "depth_mm": d, "ends": {"runs_out": body.ran_out, "near": wing.outer.names[round(body.end)],
                                "resumes_at": body.resumes_at},
        "cap": {**{k: v for k, v in measures.items() if k != "fits"}, "start_position": start,
                "start_mm": base.origin.tolist(), "tip_mm": tip.tolist(), "closes_at_chord": CLOSE_AT,
                "shrinks": "along the camber line and in thickness" if camber else "as a whole",
                "stands_out_of_true_section_mm": leaves, "section_at_s": level},
        "guide_row_ratio": ratio, "guide_row_ratio_built_before": ratio in PROVEN_RATIOS,
        "guide_turn_by_ratio_deg": {str(r): t if math.isfinite(t) else None for r, t in turns.items()},
        "last_rows_dropped": dropped, "sections_below_cap": below,
        "added_sections": sum(bool(s.get("refined")) for s in sections), "wall_below_cap": wall,
        "guides_off_the_cap": _off_cap(cap, guides, names, levels),
        "nose_rounding": _rounding_report(wing, sections[:below], cap, levels, depth.radius), **report,
    }
    if failures:
        raise offset.OffsetRefusal("The body fails its checks: " + "; ".join(failures))
    first = max(0, below - 3)
    return ClosedBody(d, stem, sections, drawn, named, dict(names.values()), tip, tip_row, pairs, report["cap"], report,
                      body.notes, inner.InnerModel(model_sections[first:]), below - first)


def _row_ratio(turn_at, turn_cut, limit):
    """The row ratio to use, and the most any guide turns at each that was tried: the first of ROW_RATIOS within the
    limit, or else the first of CUT_RATIOS that is within it with the guides' last rows dropped."""
    turns = {}
    for ratio in ROW_RATIOS:
        turns[ratio] = turn_at(ratio)
        if turns[ratio] <= limit:
            return ratio, turns
    return next((ratio for ratio in CUT_RATIOS if turn_cut(ratio) <= limit), CUT_RATIOS[0]), turns


def _cut_guides(rows, drawn, names, tip, limit):
    """Each guide's rows with the tip, its rows past the last section, and how many of its last were dropped because it
    turned more than the limit into the tip."""
    approach = {key: rows[key][len(drawn):] for key in names}
    guides = {key: np.vstack([*rows[key], tip]) for key in names}
    used = {key: list(range(len(approach[key]))) for key in names}
    return guides, approach, inner._truncate_arrival(guides, approach, used, names, limit)


def _guide_rows(cap, drawn, names, ratio, tip):
    """Every guide's rows: one on each section, then on up the cap to within a step of the tip."""
    rows, done = {key: [item["guides"][key] for item in drawn] for key in names}, set()
    levels, s, reached = [x for x in CAP_LEVELS if 1 - x * x > CAP_SECTION_UP_TO], CAP_LEVELS[-1], []
    while len(done) < len(names) and s > 1e-4:
        s = levels.pop(0) if levels else s * ratio
        reached.append(s)
        for key, point in cap.guide_rows(s, [k for k in names if k not in done]).items():
            if np.linalg.norm(point - tip) < 1.1 * STEP_MM:
                done.add(key)
            elif np.linalg.norm(point - rows[key][-1]) >= 1.1 * STEP_MM:
                rows[key].append(point)
    return rows, reached


def _as_drawn(drawn, guides, names, fractions, up, round_nose=False):
    """The body as its curves give it, for inner.InnerModel: every section, then on toward the tip the guides' rows at
    each height, taken as a section. It ends where the first guide runs out of rows, just below the tip.

    A round nose, the airfoil's own or a rounded one, lies between the leading-edge guide and the first on each skin, where
    no row shows it: there the last section's own nose is carried on, stretched to those three guides."""
    sides = {"upper": ["te", *(("upper", f) for f in sorted(fractions, reverse=True)), "le"],
             "lower": ["le", *(("lower", f) for f in sorted(fractions)), "te"]}
    out = list(drawn)
    for n in range(len(drawn), min(map(len, guides.values())) - 1):
        item = {side: np.array([guides[key][n] for key in keys]) for side, keys in sides.items()}
        if np.ptp(np.vstack([item["upper"], item["lower"]]) @ up) > 1e-3:
            break                                  # a guide skipped a row: past here the rows are not one height
        anchors = {side: list(range(len(keys))) for side, keys in sides.items()}
        if round_nose:
            _carry_nose(item, anchors, drawn[-1])
        out.append({**item, "anchors": anchors})
    return out


def _carry_nose(item, anchors, last):
    """Put the last section's nose between the leading edge and the first guides of a section made of guide rows."""
    first = {"upper": last["anchors"]["upper"][-2], "lower": last["anchors"]["lower"][1]}
    ends = np.array([last["upper"][-1], last["lower"][first["lower"]], last["upper"][first["upper"]]])
    to = np.array([item["upper"][-1], item["lower"][1], item["upper"][-2]])
    nose = {"upper": last["upper"][first["upper"] + 1:-1], "lower": last["lower"][1:first["lower"]]}
    basis = np.linalg.pinv((ends[1:] - ends[0]).T)
    for side, points in nose.items():
        moved = to[0] + (points - ends[0]) @ basis.T @ (to[1:] - to[0])
        rows, count = item[side], len(moved)
        if side == "upper":
            item[side] = np.vstack([rows[:-1], moved, rows[-1:]])
            anchors[side][-1] += count
        else:
            item[side] = np.vstack([rows[:1], moved, rows[1:]])
            anchors[side][1:] = [n + count for n in anchors[side][1:]]


def _off_cap(cap, guides, names, levels):
    """How far each drawn guide runs from the cap past the last section, halfway between its rows. No section holds the
    skin there, so this and the wall on the guides are its check."""
    from scipy.spatial import cKDTree

    worst = {"max_mm": 0.0}
    drawn = {key: cKDTree(inner._dense(rows[-(len(levels) + 4):], 256)) for key, rows in guides.items()}
    for upper, lower in zip(levels[:-1], levels[1:]):
        s = 0.5 * (upper + lower)
        for key, point in cap.guide_rows(s, list(guides)).items():
            gap = float(drawn[key].query(point)[0])
            if gap > worst["max_mm"]:
                worst = {"max_mm": gap, "guide": names[key][0], "below_tip_mm": cap.reach * s * s}
    return worst


def _rounding_report(wing, sections, cap, levels, radius):
    """The most wall the nose rounding added and the most it moved the nose aft, by region."""
    if radius is None:
        return None
    out = {}
    shaped = [(region(wing, s), s) for s in sections] + [("closing cap", cap.true(s)[0]) for s in levels]
    for name, section in shaped:
        here = out.setdefault(name, {"extra_wall_mm": 0.0, "nose_moved_aft_mm": 0.0})
        if rounded := section.get("rounded"):
            here["extra_wall_mm"] = max(here["extra_wall_mm"], rounded["extra_mm"])
            here["nose_moved_aft_mm"] = max(here["nose_moved_aft_mm"], rounded["moved_aft_mm"])
    return {"radius_mm": radius, "by_region": out}


def _measure(wing, d, sections, drawn, guides, model_sections, tip, below, turn_limit, pairs, cap):
    """The wall SolidWorks' curves will hold (the natural cubic through each), and every limit they must keep."""
    wall = lambda points: wing.skin.wall(points) - d  # noqa: E731
    where = np.array([region(wing, s) for s in sections], dtype=object)

    dense = [(n, inner._dense(item[side], inner.DRAWN_SAMPLES)) for n, item in enumerate(drawn)
             for side in ("upper", "lower")]
    owner, points = np.concatenate([np.full(len(p), n) for n, p in dense]), np.vstack([p for _, p in dense])
    on_sections = wall(points)
    excess_sections = wing._beyond_rounding(on_sections, points, owner, sections)

    points, gap = [], []
    for surface in inner.InnerModel(model_sections).halves:
        for k in range(surface.K - 1):
            for f in GAP_FRACTIONS:
                points.append(surface.sample(k + f, np.arange(surface.M, dtype=float)))
                gap.append(np.full(surface.M, k))
    points, gap = np.vstack(points), np.concatenate(gap)
    between = wall(points)
    excess_between = wing._beyond_rounding(between, points, gap, sections)
    labels = np.r_[where[1:], np.full(len(model_sections) - len(sections), "past the last section", dtype=object)]
    labels[:below - 1] = where[:below - 1]

    points, section = [], []
    for rows in guides.values():
        curve, knots = inner._spline(rows)
        t = np.concatenate([np.linspace(a, b, 8, endpoint=False) for a, b in zip(knots[:-1], knots[1:])])
        points.append(curve(t))
        section.append(np.searchsorted(knots, t, side="right") - 1)
    points, section = np.vstack(points), np.concatenate(section)
    on_guides = wall(points)
    excess_guides = wing._beyond_rounding(on_guides, points, section, sections)
    part = np.where(section < below - 1, "below cap", np.where(section < len(sections) - 1, "cap",
                                                               "past the last section"))

    steps = {name: float(np.linalg.norm(np.diff(rows, axis=0), axis=1).min()) for name, rows in [
        *guides.items(), *((f"section {n + 1} {side}", item[side]) for n, item in enumerate(drawn)
                           for side in ("upper", "lower"))]}
    least_step = min(steps, key=steps.get)
    joined = all(np.array_equal(item["upper"][-1], item["lower"][0]) and
                 np.array_equal(item["upper"][0], item["lower"][-1]) for item in drawn)
    arrival, separation = inner.guide_arrival(guides, cap.up), inner.guide_separation(guides)
    tip_wall = float(wall(tip[None])[0])
    in_cap = np.concatenate([on_sections[owner >= below], between[gap >= below - 1], on_guides[part != "below cap"],
                             [tip_wall]])
    readings = {
        "wall_error_at_sections": _spread(on_sections, where[owner]),
        "wall_error_between_sections": _spread(between, labels[gap]),
        "wall_error_on_guides": _spread(on_guides, part), "tip_wall_error_mm": tip_wall,
        "wall_error_in_cap": {"min_mm": float(in_cap.min()), "max_mm": float(in_cap.max())},
        "guide_turn_near_tip": {k: arrival[k] for k in ("worst_guide", "max_turn_deg")},
        "guide_turn_limit_deg": turn_limit,
        "guide_separation": separation, "least_step": {"curve": least_step, "mm": steps[least_step]},
        "tangent_pairs": pairs,
    }
    failures = []
    for label, values, excess, free in (
            ("sections", on_sections, excess_sections, owner >= below),
            ("between sections", between, excess_between, gap >= below - 1),
            ("guides", on_guides, excess_guides, part != "below cap")):
        if values.min() < -WALL_MM:
            failures.append(f"wall on {label} {values.min():.4f} mm under the depth")
        if excess[~free].max() > WALL_MM:
            failures.append(f"wall on {label} below the cap {excess[~free].max():.4f} mm over the depth")
    if tip_wall < -WALL_MM:
        failures.append(f"wall at the tip {tip_wall:.4f} mm under the depth")
    if steps[least_step] < STEP_MM - 1e-8:
        failures.append(f"rows {steps[least_step]:.5f} mm apart in {least_step}")
    if not joined:
        failures.append("a section's halves do not meet")
    if arrival["max_turn_deg"] > turn_limit:
        failures.append(f"guide {arrival['worst_guide']} turns {arrival['max_turn_deg']:.2f} deg near the tip, over "
                        f"{turn_limit:g}")
    if separation["min_mm"] < inner.GUIDE_SEPARATION_MM:
        failures.append(f"guides {separation['guides']} share a row")
    failures += [f"tangent pair {p['first']} / {p['second']} {p['off_opposite_deg']:.4f} deg off opposite"
                 for p in pairs if p["gated"] and not p["passes"]]
    return readings, failures


def _pair(shallow, deep):
    """The least gap between two caps, on both bodies as drawn."""
    points = []
    for surface in deep.model.halves:
        rows = np.arange(0.0, surface.M, 2.0)
        points += [surface.sample(k + f, rows) for k in range(deep.cap_points - 1, surface.K - 1)
                   for f in (0.0, 0.25, 0.5, 0.75)]
    gap, at = closing.least_gap(shallow.model, np.vstack([*points, deep.tip]))
    clearance = deep.d - shallow.d
    return {"depths_mm": [shallow.d, deep.d], "clearance_mm": clearance, "least_gap_in_caps_mm": gap,
            "at_mm": at.tolist(), "passes": gap >= clearance - closing.PAIR_GAP_MM}
