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

# Samples along each skin of a section before its offset is trimmed: at least this many, every row among them.
SKIN_SAMPLES = 240
# The end of the offset is found to this much of height, the deepest offset to this much of depth.
END_TOLERANCE_MM = 1e-5
DEPTH_TOLERANCE_MM = 1e-4
# Where the wall is read between two written sections, as fractions of the gap.
GAP_FRACTIONS = (0.25, 0.5, 0.75)
DISTANCE_CHUNK = 20000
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
        self.cloud, self.labels = np.vstack(clouds), np.vstack(labels)
        self.tree = cKDTree(self.cloud)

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
                raise offset.OffsetRefusal(f"No inner section at {self.outer.names[failed[0]]} with an offset of "
                                           f"{d:g} mm: {failed[1]}")
            if ended:
                resumes = self.outer.names[k]
                break
            sections.append(section)
        if not sections:
            raise offset.OffsetRefusal(f"An offset of {d:g} mm leaves no section at {self.outer.names[0]}, in the "
                                       f"centre plane. The deepest offset that works is {self._deepest_body():.2f} mm")
        end, ran_out = self._end(len(sections) - 1, d, limit)
        return InnerBody(float(d), sections, end, self.plane_at(end), ran_out, resumes)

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

    def _deepest_body(self):
        """The deepest offset, in hundredths, with a section in the centre plane."""
        steps = math.floor(100 * min(self.deepest(0), self._short_of_last(0)))
        while steps > 0:
            try:
                if self.station(0, steps / 100):
                    break
            except offset.OffsetRefusal:
                pass
            steps -= 1
        return steps / 100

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
    def written(self, body, stop, fractions):
        """The sections to write from the root up to and on the plane stop, where the closing cap takes over, with
        guides at the chord fractions. Returns (sections, drawn, wall): drawn as inner.draw_section gives them, wall
        the drawn wall's error between them.

        A section is added halfway between two wherever the wall drawn between them is more than
        inner.WALL_LIMIT_MM off the depth."""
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
        drawn = [inner.draw_section(s, fractions, fractions) for s in sections]
        while True:
            error, gap = self._between(drawn, d)
            bad = np.unique(gap[np.abs(error) > inner.WALL_LIMIT_MM])
            if not len(bad):
                return sections, drawn, {"min_mm": float(error.min()), "max_mm": float(error.max())}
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
                sections.insert(k + 1, extra)
                drawn.insert(k + 1, inner.draw_section(extra, fractions, fractions))

    def _near(self, section):
        return self.outer.names[int(round(section["start"]))]

    def _between(self, drawn, d):
        """The drawn body's wall error between its sections, a blunt edge's strip included, and the gap each is in."""
        upper, lower = (offset.RowSurface(np.array([inner._model_rows(item, side) for item in drawn]))
                        for side in ("upper", "lower"))
        points, gaps = [], []
        for k in range(len(drawn) - 1):
            blunt = drawn[k]["blunt"] or drawn[k + 1]["blunt"]
            for f in GAP_FRACTIONS:
                halves = [surface.sample(k + f, np.arange(surface.M, dtype=float)) for surface in (upper, lower)]
                if blunt:
                    halves.append(np.linspace(halves[0][0], halves[1][-1], 5)[1:-1])
                points += halves
                gaps += [k] * sum(map(len, halves))
        return self.skin.wall(np.vstack(points)) - d, np.array(gaps)
