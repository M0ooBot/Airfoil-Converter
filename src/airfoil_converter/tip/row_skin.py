"""Inner bodies of a wing given as its outer sections, root to tip (outer_file): the true offset, with no cap law.

The whole outer skin, cap sections included, is one RowSurface: a natural cubic along the span through every point
index. OuterWing offsets it by the true 3D distance in any plane, finds where the offset runs out, and lists the
sections to write below a closing cap, with stations added where the wall between two of them strays.

For the closing cap: take body = wing.offset(d); body.end is where the offset runs out. Choose a start plane below
it, then wing.written(body, start_plane, fractions) gives the sections up to and on that plane, and
wing.section(plane, d) the true offset section on any plane above it.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from types import SimpleNamespace

import numpy as np

from . import inner, offset
from .outer_file import _crossing

# Samples along each skin of a section before its offset is trimmed: at least this many, every row among them.
SKIN_SAMPLES = 240
# The end of the offset is found to this much of height, the deepest offset to this much of depth.
END_TOLERANCE_MM = 1e-5
DEPTH_TOLERANCE_MM = 1e-4
# Where the centre plane refuses an offset outright, deeper ones are tried this many hundredths of a mm past it.
WINDOW_STEPS = 10
# Where the wall is read between two written sections, as fractions of the gap.
GAP_FRACTIONS = tuple(np.linspace(0.1, 0.9, 9))
REREAD_GAPS = 3
DISTANCE_CHUNK = 20000
# A drawn point this little behind a rounded nose's arc still counts as on it.
ROUNDED_MARGIN_MM = 0.05
# A trailing edge narrower than this is a sharp one: it gets no strip samples.
STRIP_OPEN_MM = 1e-9


class RowSkin(offset.OuterSkin):
    """OuterSkin of a wing given only as rows, its cap included: one patch, and a strip where the edge is blunt."""

    def __init__(self, patch, aft, samples):
        """samples holds the q of the points to seed searches from on each skin (offset.Branch)."""
        from scipy.spatial import cKDTree

        surface = patch.surface
        rows = np.r_[patch.branch_t(0, samples[0])[::-1], patch.branch_t(1, samples[1][1:])]
        self.ROW_SPACING = offset.OuterSkin.ROW_SPACING * (surface.M - 1) / (len(rows) - 1)
        corners = surface.points[:, [0, -1]]
        self.wing = patch
        self.blunt = bool((corners[:, 0] != corners[:, 1]).any())
        self.seam_sigma, self.root_sigma = surface.K - 1.0, -0.5
        # OuterSkin asks its cap which way is aft, to tell the inside of a strip; no point is ever nearest a cap here
        self.cap = SimpleNamespace(reach=1.0, chord=aft)
        sigmas = [np.array([-0.5, -0.25])]
        for k, gap in enumerate(np.linalg.norm(np.diff(surface.points[:, patch.nose_at], axis=0), axis=1)):
            n = max(2, math.ceil(gap / 0.5))
            sigmas.append(k + np.arange(n) / n)
        sigmas = np.concatenate([*sigmas, [surface.K - 1.0]])
        kind = np.where(rows <= patch.nose_at, self.WING_UPPER, self.WING_LOWER)
        clouds = [surface.sample(s, rows) for s in sigmas]
        labels = [np.column_stack([kind, rows, np.full(len(rows), s)]) for s in sigmas]
        if self.blunt:
            ends = surface.rows_at(sigmas, which=[0, surface.M - 1])[0]
            open_ = np.linalg.norm(ends[:, 1] - ends[:, 0], axis=1) > STRIP_OPEN_MM
            ends, at = ends[open_], sigmas[open_]
            for lam in np.linspace(0.0, 1.0, 9):
                clouds.append((1 - lam) * ends[:, 0] + lam * ends[:, 1])
                labels.append(np.column_stack([np.full(len(at), self.WING_STRIP), np.full(len(at), lam), at]))
        self.sigmas = sigmas
        self.cloud, self.labels = np.vstack(clouds), np.vstack(labels)
        self.tree = cKDTree(self.cloud)

    # Rescans for nearer feet that the cloud's seeds missed, from every local minimum of the distance with a rise
    # between it and the foot found: along the section through the foot, if within RESCAN_REACH_MM of the foot's own
    # distance, and along its row over the cloud's SPAN_SAMPLES spans either side; and from a blunt strip near by.
    RESCAN_CHUNK = 1000
    RESCAN_REACH_MM = 3.0
    RESCAN_SEEDS = 4
    SPAN_SAMPLES = 16
    STRIP_REACH_MM = 1.0

    def distance(self, points, **options):
        """OuterSkin.distance, then searched again from every other place that could hold a nearer foot.

        The cloud's samples stand up to about 0.3 mm apart, so where the distance has two minima a few rows apart
        (round a nose about as round as the offset, or at a trailing edge) the seeds can all fall in the wrong one."""
        points = np.atleast_2d(np.asarray(points, float))
        out = super().distance(points, **options)
        for lo in range(0, len(points), self.RESCAN_CHUNK):
            self._rescan(points[lo:lo + self.RESCAN_CHUNK], {k: v[lo:lo + self.RESCAN_CHUNK] for k, v in out.items()})
        return out

    # distance() takes a point as inside by which way its nearest skin faces. That fails at a sharp edge, and where the
    # skins overlap by a hair (the reader allows outer_file.OVERLAP_MM): under a crossed trailing edge the nearest skin
    # is the upper one, and a point outside the wing reads as inside it. So a point whose foot is on an edge, or any
    # point if a section crosses itself, is inside only if it is inside the section through its foot.
    frames = None

    def watch_inside(self, planes):
        """Give the skin its sections' planes, for the check above."""
        points = self.wing.surface.points
        self.frames = np.array([[p.a, p.b] for p in planes])                                       # (K, 2, 3)
        self.crossed = any(_crossing(plane.to_2d(loop)) for plane, loop in zip(planes, points))
        # the spanwise cubic can close a blunt edge past zero between two stations, as where it shuts and stays shut
        between = (np.arange(len(points) - 1)[:, None] + np.array([0.25, 0.5, 0.75])).ravel()
        k = np.floor(between).astype(int)
        f = (between - k)[:, None, None]
        frames = (1 - f) * self.frames[k] + f * self.frames[k + 1]
        flat = np.einsum("nmj,nij->nmi", self.wing.surface.points_at(between), frames)
        self.crossed = self.crossed or any(_crossing(loop) for loop in flat)
        # a section's own curve bows this far off the straight lines the check draws through its points
        half = np.arange(self.wing.surface.M - 1) + 0.5
        bow = [np.linalg.norm(self.wing.surface.sample(float(k), half) - 0.5 * (loop[:-1] + loop[1:]), axis=1).max()
               for k, loop in enumerate(points)]
        self.near_mm = 2.0 * max(bow)

    def _outside(self, points, sigma, rows):
        """Which points are outside the sections at sigma, whose rows are given: seen along the section's normal, the
        section must wind once round them, upper trailing edge to nose to lower. A loop the overlap leaves winds the
        other way."""
        k = np.clip(np.floor(sigma).astype(int), 0, len(self.frames) - 2)
        f = np.clip(sigma - k, 0.0, 1.0)[:, None, None]
        frame = (1 - f) * self.frames[k] + f * self.frames[k + 1]
        x, y = np.einsum("nmj,nij->inm", rows - points[:, None], frame)
        x2, y2 = np.roll(x, -1, axis=1), np.roll(y, -1, axis=1)
        side = x * y2 - x2 * y
        turns = ((y <= 0) & (y2 > 0) & (side > 0)).sum(1).astype(int) - ((y > 0) & (y2 <= 0) & (side < 0)).sum(1)
        return turns < 1

    def _rescan(self, points, out):
        surface = self.wing.surface
        M = surface.M
        bounds = ((0.0, M - 1.0), (self.root_sigma, self.seam_sigma))
        best = np.abs(out["distance"])
        t1, s1 = out["params"][:, 0].copy(), out["params"][:, 1].copy()
        on_strip = out["patch"] == self.WING_STRIP
        t1[on_strip] = np.where(t1[on_strip] < 0.5, 0.0, M - 1.0)          # a strip foot's lam, as a row
        # along the section through the foot
        foot_row = np.clip(np.round(t1), 0, M - 1).astype(int)
        level = np.linalg.norm(surface.points_at(s1) - points[:, None], axis=2)      # (n, M)
        n, i = np.nonzero(self._lowest(level) & self._beyond_ridge(level, foot_row)
                          & (level < best[:, None] + self.RESCAN_REACH_MM))
        order = np.lexsort((level[n, i], n))
        n, i = n[order], i[order]
        keep = np.arange(len(n)) - np.searchsorted(n, n) < self.RESCAN_SEEDS
        n, i = n[keep], i[keep]
        if len(n):
            a, b, dist, foot = offset._station_foot(self._wing_eval, points[n], i.astype(float), s1[n], bounds)
            self._keep(points, out, best, n, dist, foot, a, b, None)
        # along the span through its row (this row only: it can miss at a swept kink, INNER-BODIES.md step 1)
        reach = self.SPAN_SAMPLES
        near = np.searchsorted(0.5 * (self.sigmas[1:] + self.sigmas[:-1]), s1)
        span = self.sigmas[np.clip(near[:, None] + np.arange(-reach, reach + 1), 0, len(self.sigmas) - 1)]
        along = surface._rows_near(span.ravel(), np.repeat(foot_row, span.shape[1])[:, None])[0][:, 0]
        along = along.reshape(len(points), -1, 3)
        gap = np.linalg.norm(along - points[:, None], axis=2)
        step = np.linalg.norm(np.diff(along, axis=1), axis=2)
        margin = 0.5 * np.maximum(np.pad(step, ((0, 0), (1, 0))), np.pad(step, ((0, 0), (0, 1))))
        n, j = np.nonzero(self._lowest(gap) & self._beyond_ridge(gap, np.full(len(points), reach))
                          & (gap < gap[:, reach, None] + margin))
        if len(n):
            a, b, dist, foot = offset._station_foot(self._wing_eval, points[n], t1[n], span[n, j], bounds)
            self._keep(points, out, best, n, dist, foot, a, b, None)
        if self.blunt:                                   # the strip, where it is little further off at the foot's span
            ends = surface.rows_at(s1, which=[0, M - 1])[0]
            edge = ends[:, 1] - ends[:, 0]
            lam = np.clip(((points - ends[:, 0]) * edge).sum(1) / np.maximum((edge * edge).sum(1), 1e-300), 0.0, 1.0)
            gap = np.linalg.norm(ends[:, 0] + lam[:, None] * edge - points, axis=1)
            n = np.flatnonzero(~on_strip & (gap < best + self.STRIP_REACH_MM))
            if len(n):
                a, b, dist, foot = offset._station_foot(self._wing_strip, points[n], lam[n], s1[n],
                                                        ((0.0, 1.0), bounds[1]))
                self._keep(points, out, best, n, dist, foot, a, b, self.WING_STRIP)
        if self.frames is not None:
            t, on_strip = out["params"][:, 0], out["patch"] == self.WING_STRIP
            edge = np.where(on_strip, (t <= 0.0) | (t >= 1.0), (t <= 0.0) | (t >= M - 1.0))
            n = np.flatnonzero((out["distance"] > self.near_mm) & (self.crossed | edge))
            if len(n):
                sigma = out["params"][n, 1]
                n = n[self._outside(points[n], sigma, surface.points_at(sigma))]
                out["distance"][n] *= -1.0

    @staticmethod
    def _lowest(gap):
        """Which samples of each row of gap are no further than either neighbour."""
        out = np.ones(gap.shape, bool)
        out[:, 1:] &= gap[:, 1:] <= gap[:, :-1]
        out[:, :-1] &= gap[:, :-1] <= gap[:, 1:]
        return out

    @staticmethod
    def _beyond_ridge(gap, foot):
        """Which samples of each row of gap (n, M) have the distance rise somewhere between them and the foot's."""
        out = np.zeros(gap.shape, bool)
        index = np.arange(gap.shape[1])
        for flip in (False, True):
            g, f = (gap[:, ::-1], gap.shape[1] - 1 - foot) if flip else (gap, foot)
            past = np.where(index >= f[:, None], g, -np.inf)
            highest = np.maximum.accumulate(past, axis=1)
            beyond = (index > f[:, None] + 1) & (g < np.pad(highest[:, :-1], ((0, 0), (1, 0)), constant_values=-np.inf)
                                                 - 1e-9)
            out |= beyond[:, ::-1] if flip else beyond
        return out

    def _keep(self, points, out, best, n, dist, foot, a, b, strip):
        """Take each search's foot where it is nearer than the best so far, with its sign."""
        for m in np.flatnonzero(dist < best[n]):
            k = n[m]
            if dist[m] >= best[k]:                       # a point may have several searches
                continue
            best[k] = dist[m]
            if strip is None:
                normal = self.wing.frame([a[m]], [b[m]])["N"][0]
                inside = (points[k] - foot[m]) @ normal >= 0
                out["patch"][k] = self.WING_UPPER if a[m] <= self.wing.nose_at else self.WING_LOWER
            else:
                inside = (points[k] - foot[m]) @ self.cap.chord <= 0
                out["patch"][k] = strip
            out["distance"][k] = dist[m] if inside else -dist[m]
            out["foot"][k], out["params"][k] = foot[m], (a[m], b[m])

    def wall(self, points):
        """distance() in pieces that keep its memory down."""
        return np.concatenate([self.distance(points[i:i + DISTANCE_CHUNK])["distance"]
                               for i in range(0, len(points), DISTANCE_CHUNK)])


@dataclass(frozen=True)
class InnerBody:
    """ran_out is False where the body ends d short of the last outer section instead: a wing with no cap is shut flat
    there, and what closes a cap past its last ring is not in the file."""
    d: float
    sections: list              # the true offset section at every outer station before the end
    end: float                  # the position where the offset runs out
    end_plane: offset.Plane
    ran_out: bool
    resumes_at: str | None      # an outer station past the end that would hold a section again
    notes: tuple = ()           # what a person should know about the body, in plain words


class OuterWing:
    """A wing's outer skin and the planes of its sections. Positions along it are station numbers, 0 at the root."""

    def __init__(self, outer):
        self.outer = outer
        self.planes = outer.planes
        self.patch = offset.WingPatch(outer.points, outer.nose_index)
        self.last = len(outer.planes) - 1
        self.samples = []
        for rows in (outer.nose_index, outer.points.shape[1] - 1 - outer.nose_index):
            n = rows * math.ceil(SKIN_SAMPLES / rows)
            self.samples.append(np.arange(n + 1) / n)
        self.skin = RowSkin(self.patch, outer.aft, self.samples)
        self.skin.watch_inside(outer.planes)

    # ---------------------------------------------------------------- planes
    def plane_at(self, position):
        """The section plane at a position: a station's own, or turned evenly from one to the next."""
        k = min(int(position), self.last - 1)
        f = position - k
        if f in (0.0, 1.0):
            return self.planes[k + int(f)]
        p, q = self.planes[k], self.planes[k + 1]
        normal = offset._unit((1 - f) * p.n + f * q.n)
        a = (1 - f) * p.a + f * q.a
        a = a - (a @ normal) * normal
        return offset.Plane((1 - f) * p.origin + f * q.origin, a, np.cross(normal, a))

    def position_of(self, plane):
        """The position where the line through the sections' noses meets the plane, nearest the plane's origin."""
        noses = np.array([p.origin for p in self.planes])
        side = (noses - plane.origin) @ plane.n
        k = np.flatnonzero((side[:-1] <= 0) != (side[1:] <= 0))
        if not len(k):
            return float(np.abs(side).argmin())
        f = side[k] / (side[k] - side[k + 1])
        at = noses[k] + f[:, None] * (noses[k + 1] - noses[k])
        best = int(np.linalg.norm(at - plane.origin, axis=1).argmin())
        return float(k[best] + f[best])

    # ---------------------------------------------------------------- one section
    def section(self, plane, d, position=None, **tags):
        """The true offset section on a plane, as inner.draw_section takes it, or None where there is none."""
        start = self.position_of(plane) if position is None else float(position)
        found = offset.inner_section(self.patch, plane, d, start, self.skin, samples=self.samples)
        if found is None:
            if self.holds(plane, d, start):
                raise offset.OffsetRefusal("There is an inner section, but its offset could not be trimmed")
            return None
        return {"kind": "wing", "station": None, "cap_s_mm": None, "name": None, "plane": plane, "start": start,
                **tags, **found}

    def station(self, k, d):
        return self.section(self.planes[k], d, k, name=self.outer.names[k], station=k + 1)

    def holds(self, plane, d, position):
        """Whether the plane holds any point d inside the skin, however thin the section there is.

        Every such section has its edge on the skins' own offsets, so the offset points are measured, ever closer
        round the best one."""
        for side, q in enumerate(self.samples):
            branch = offset.Branch(self.patch, side, plane, d, position)
            width = q[1] - q[0]
            for _ in range(6):
                at = branch.at(q)
                wall = self.skin.distance(at["point"])["distance"]
                wall[at["miss"] > offset.PLANE_MISS_LIMIT_MM] = -np.inf
                best = int(wall.argmax())
                if wall[best] >= d - offset.VALID_TOLERANCE_MM:
                    return True
                q = np.linspace(max(q[best] - width, 0.0), min(q[best] + width, 1.0), 25)
                width = q[1] - q[0]
        return False

    def deepest(self, position):
        """The greatest offset that leaves anything on the plane at a position."""
        plane = self.plane_at(position)
        k = min(int(round(position)), self.last)
        lo, hi = 0.0, float(np.ptp(self.planes[k].to_2d(self.outer.points[k])[:, 1]))     # the section's height
        while hi - lo > DEPTH_TOLERANCE_MM:
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if self.holds(plane, mid, position) else (lo, mid)
        return lo

    # ---------------------------------------------------------------- the body
    def offset(self, d):
        """The inner body at depth d: its sections from the root to where the offset runs out, and that end."""
        if not (isinstance(d, (int, float)) and math.isfinite(d) and d > 0):
            raise offset.OffsetRefusal("The inward offset must be a finite distance above 0 mm")
        sections, failed, resumes = [], None, None
        limit = self._limit(d)
        for k in range(int(limit) + 1):
            ended = failed is not None or len(sections) < k
            try:
                section = self.station(k, d)
            except offset.OffsetRefusal as error:
                failed = failed or (None if ended else (k, error))
                continue
            if section is None:
                continue
            if failed:
                # a section too thin to trace just before the end is the end; one with more wing past it is not
                raise self._refused_at(failed[0], d, f"No inner section at {self.outer.names[failed[0]]} with an offset "
                                                     f"of {d:g} mm: {failed[1]}")
            if ended:
                resumes = self.outer.names[k]
                break
            sections.append(section)
        if not sections:
            if failed and failed[0] == 0:
                refusal = self._refused_at(0, d, f"An offset of {d:g} mm is refused at {self.outer.names[0]}, in the "
                                                 f"centre plane: {failed[1]}")
                if refusal.past_window_mm:                # refused rather than run out: a deeper offset has a section
                    raise refusal
            raise offset.OffsetRefusal(f"An offset of {d:g} mm leaves no section at {self.outer.names[0]}, in the "
                                       f"centre plane. The deepest with a section there is {self._deepest_body():.2f} mm")
        end, ran_out = self._end(len(sections) - 1, d, limit)
        notes = tuple(f"At {s['name']} an offset of {d:g} mm falls into separate parts, with a waist between them too "
                      "thin for it. Only the main part is built." for s in sections if s["lumps"])
        return InnerBody(float(d), sections, end, self.plane_at(end), ran_out, resumes, notes)

    def _short_of_last(self, position):
        """How far the whole last outer section stands past the plane at a position."""
        plane = self.plane_at(position)
        return float(((plane.origin - self.outer.points[-1]) @ plane.n).min())

    def _limit(self, d):
        """The furthest position whose plane is d short of the last outer section, or -1. Up to it every foot of the
        offset stands on the skin."""
        k = next((k for k in range(self.last, -1, -1) if self._short_of_last(k) >= d), -1)
        return -1.0 if k < 0 else self._last_where(lambda p: self._short_of_last(p) >= d, k, k + 1)

    def _last_where(self, test, lo, hi):
        """The last position between two in one station gap that passes the test; lo passes and hi does not."""
        k = min(int(lo), self.last - 1)
        gap = np.linalg.norm(self.planes[k + 1].origin - self.planes[k].origin)
        while (hi - lo) * gap > END_TOLERANCE_MM:
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if test(mid) else (lo, mid)
        return float(lo)

    def builds(self, k, steps):
        """Whether an offset of steps hundredths of a mm has a section at station k."""
        try:
            return self.station(k, steps / 100) is not None
        except offset.OffsetRefusal:
            return False

    def _refused_at(self, k, d, text):
        """The refusal of depth d at station k. Refusals can come in a window of depths, and halving from the deepest
        that works would land under it, so past_window_mm is the next depth with a section at k, or None. Whether the
        rest of a body can be made at that depth is not looked at here."""
        first = math.floor(100 * d + 1e-6) + 1
        deeper = next((s for s in range(first, first + WINDOW_STEPS) if self.builds(k, s)), None)
        error = offset.OffsetRefusal(text)
        error.station, error.past_window_mm = k, None if deeper is None else deeper / 100
        return error

    def _deepest_body(self):
        """The deepest offset, in hundredths, with a section in the centre plane."""
        works = lambda steps: self.builds(0, steps)  # noqa: E731
        steps = math.floor(100 * min(self.deepest(0), self._short_of_last(0)))
        low, high = 0, steps + 1
        while high - low > 1:                            # the first try is nearly always the answer
            low, high = (steps, high) if works(steps) else (low, steps)
            steps = (low + high) // 2
        return low / 100

    def _end(self, k, d, limit):
        """Where the offset runs out past station k, the last with a section, and whether it does before the limit."""
        holds = lambda position: self.holds(self.plane_at(position), d, position)  # noqa: E731
        before = k
        for position in [*range(k + 1, int(limit) + 1), limit]:
            if not holds(position):
                return self._last_where(holds, before, position), True
            before = position
        return limit, False

    # ---------------------------------------------------------------- the sections to write
    def written(self, body, stop, fractions, shape=None):
        """The sections to write from the root up to and on the plane stop, where the closing cap takes over, with
        guides at the chord fractions. Returns (sections, drawn, wall): drawn as inner.draw_section gives them, wall
        the least and greatest error of the drawn wall, on the sections' own curves and between them.

        shape, if given, is applied to every section (the nose rounding). Where it took material off, section["rounded"],
        the wall may be thicker by that much; only what is beyond it counts as error.

        A section is added halfway between two wherever the wall drawn between them is more than
        inner.WALL_LIMIT_MM off the depth, and every gap is read once more when no more are needed.
        A section whose own drawn curve is that far off is refused."""
        d = body.d
        position = self.position_of(stop)
        if position >= body.end:
            raise offset.OffsetRefusal(f"The sections cannot run past where the {d:g} mm offset ends")
        # an outer station closer than REFINE_MIN_GAP_MM under the stop would put two rows of every guide together
        sections = [s for s in body.sections if s["start"] < position
                    and np.linalg.norm(self.plane_at(position).origin - s["plane"].origin) >= inner.REFINE_MIN_GAP_MM]
        last = self.section(stop, d, position)
        if last is None:
            raise offset.OffsetRefusal(f"No inner section on the last plane with an offset of {d:g} mm")
        sections.append(last)
        if len(sections) < 2:
            raise offset.OffsetRefusal("The last plane is too close to the centre plane")
        shape = shape or (lambda section: section)
        sections = [shape(s) for s in sections]
        drawn = [inner.draw_section(s, fractions, fractions) for s in sections]
        gaps = None                                      # all of them
        while True:
            error, gap, points = self._between(drawn, d, gaps)
            error = self._beyond_rounding(error, points, gap, sections)
            bad = np.unique(gap[np.abs(error) > inner.WALL_LIMIT_MM])
            if not len(bad) and gaps is not None:
                gaps = None                              # the gaps near the added stations hold: read them all again
                continue
            if not len(bad):
                own = self._on_sections(drawn, d, sections)
                for k, values in enumerate(own):
                    if np.abs(values).max() > inner.WALL_LIMIT_MM:
                        worst = values[np.abs(values).argmax()]
                        raise offset.OffsetRefusal(f"The drawn section near {self._near(sections[k])} is {worst:+.4f} "
                                                   f"mm off an offset of {d:g} mm")
                own = np.concatenate(own)
                return sections, drawn, {"min_mm": float(min(error.min(), own.min())),
                                         "max_mm": float(max(error.max(), own.max()))}
            # a new station moves the splines through its neighbours; the change dies away within REREAD_GAPS
            gaps = sorted({n for j, k in enumerate(bad) for n in range(k + j + 1 - REREAD_GAPS, k + j + 1 + REREAD_GAPS)
                           if 0 <= n < len(sections) + len(bad) - 1})
            for k in bad[::-1]:
                first, second = sections[k], sections[k + 1]
                if np.linalg.norm(first["plane"].origin - second["plane"].origin) < 2 * inner.REFINE_MIN_GAP_MM:
                    worst = error[gap == k]
                    raise offset.OffsetRefusal(
                        f"The wall near {self._near(first)} stays {worst[np.abs(worst).argmax()]:+.4f} mm off an "
                        f"offset of {d:g} mm with sections under {2 * inner.REFINE_MIN_GAP_MM:g} mm apart")
                plane, _, start = inner._interpolated_plane(first, second, None)
                extra = self.section(plane, d, start, refined=True)
                if extra is None:
                    raise offset.OffsetRefusal(f"No inner section past {self._near(first)} with an offset of {d:g} mm")
                extra = shape(extra)
                sections.insert(k + 1, extra)
                drawn.insert(k + 1, inner.draw_section(extra, fractions, fractions))

    def _near(self, section):
        return self.outer.names[int(round(section["start"]))]

    @staticmethod
    def _beyond_rounding(error, points, gap, sections):
        """The wall error less what rounding the noses of the sections at either end of each point's gap took off."""
        allowed = np.zeros(len(points))
        for k in np.unique(gap):
            mine = np.flatnonzero(gap == k)
            for section in sections[k:k + 2]:
                if rounded := section.get("rounded"):
                    ahead = (points[mine] - rounded["nose"]) @ rounded["axis"]
                    near = mine[ahead <= rounded["back_mm"] + ROUNDED_MARGIN_MM]
                    allowed[near] = np.maximum(allowed[near], rounded["extra_mm"])
        return np.where(error > 0, np.maximum(error - allowed, 0.0), error)

    def _on_sections(self, drawn, d, sections):
        """The wall error along each drawn section's own curves, as SolidWorks draws them."""
        dense = [np.vstack([inner._dense(item[side], inner.DRAWN_SAMPLES) for side in ("upper", "lower")])
                 for item in drawn]
        points, owner = np.vstack(dense), np.repeat(np.arange(len(dense)), [len(p) for p in dense])
        error = self._beyond_rounding(self.skin.wall(points) - d, points, owner, sections)
        return np.split(error, np.cumsum([len(p) for p in dense])[:-1])

    def _between(self, drawn, d, gaps=None):
        """The drawn body's wall error in these gaps between its sections (all of them if None), a blunt edge's strip
        included, the gap each reading is in and where it was taken."""
        upper, lower = (offset.RowSurface(np.array([inner._model_rows(item, side) for item in drawn]))
                        for side in ("upper", "lower"))
        points, owner = [], []
        for k in range(len(drawn) - 1) if gaps is None else gaps:
            blunt = drawn[k]["blunt"] or drawn[k + 1]["blunt"]
            for f in GAP_FRACTIONS:
                halves = [surface.sample(k + f, np.arange(surface.M, dtype=float)) for surface in (upper, lower)]
                if blunt:
                    halves.append(np.linspace(halves[0][0], halves[1][-1], 5)[1:-1])
                points += halves
                owner += [k] * sum(map(len, halves))
        points = np.vstack(points)
        return self.skin.wall(points) - d, np.array(owner), points
