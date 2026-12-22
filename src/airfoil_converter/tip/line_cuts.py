"""How many times over a solid holds a point, by every cut of a ray from it with the solid's faces. Used by step_check.

A cut can not be skipped. Each face is split into its Bezier patches, whose surface lies within the hull of its control
points. A patch, or a part of one, is dropped only where that hull is clear of the ray, and is halved until it is dropped or
is shown to be cut once at the most: there the patch, seen along the ray, is so near a flat one that no two of its points
fall together (SINGLE). Newton's search then finds the cut, or the part is halved again. A ray is not settled, and says
nothing, where parts are left after DEEPEST halvings (it grazes a face), where it passes within EDGE_MM of an edge, or where
the point lies on a face.
"""

from __future__ import annotations

from math import comb

import numpy as np

SLACK_MM = 1e-9               # a hull this close to the ray is not clear of it; far over the rounding of the coordinates
EDGE_MM = 2e-5                # twice the most an edge may lie off its faces (step_check.TOLERANCE_MM)
# With every derivative of the patch, scaled so that its mean is 1 along each side and 0 across, within this of that mean,
# no two points of it fall together: it would take 0.5.
SINGLE = 0.4
DEEPEST, MOST_PARTS = 60, 20_000
INSIDE = 1e-6                 # a cut this far past a part's side, in part lengths, is still its own: the next finds it too


class Cuts:
    """The faces and edges of a shape, ready to be cut. known is false where a face is no plane, Bezier or B-spline, or an
    edge has no curve: then nothing is settled."""

    def __init__(self, faces, edges):
        self.faces, self.known = [], True
        surfaces, curves = {}, {}                    # by their count of poles: the poles (x w, y w, z w, w), and whose
        for n, face in enumerate(faces):
            made = _face_patches(face)
            if made is None:
                self.known = False
                continue
            surface, trim, side, patches = made
            self.faces.append((surface, trim, side))
            for poles, box in patches:
                surfaces.setdefault(poles.shape, []).append((poles, box, n))
        for edge in edges:
            pieces = _curve_pieces(edge)
            self.known &= pieces is not None
            for poles in pieces or ():
                curves.setdefault(poles.shape, []).append(poles)
        self.surfaces = [(poles, box, face, *_balls(poles))
                         for poles, box, face in (map(np.array, zip(*found)) for found in surfaces.values())]
        self.curves = [(np.array(found), *_balls(np.array(found))) for found in curves.values()]

    def layers(self, point, ray):
        """How many more times the ray from point leaves the solid than it enters it, or None where that is not settled:
        0 for a point in air, 1 in material, anything else where the solid's skins have passed through each other."""
        if not self.known:
            return None
        point, ray = np.asarray(point, float), np.asarray(ray, float) / np.linalg.norm(ray)
        across = np.cross(ray, np.eye(3)[np.abs(ray).argmin()])
        across /= np.linalg.norm(across)
        axes = np.stack([across, np.cross(ray, across), ray], axis=1)           # right-handed
        if any(self._near(curves, point, axes) for curves in self.curves):
            return None
        count = 0
        for group in self.surfaces:
            found = self._through(group, point, axes)
            if found is None:
                return None
            count += found
        return count

    @staticmethod
    def _near(curves, point, axes):
        """Whether the ray passes within EDGE_MM of a curve, as near as halving it DEEPEST times tells."""
        poles, centre, radius = curves
        left = _seen(poles[_reached(centre, radius + EDGE_MM, point, axes)], point, axes)
        for _ in range(DEEPEST):
            room = EDGE_MM * left[..., 3]
            by = room[..., None]
            beside = ((left[..., :2] <= by).any(axis=1) & (left[..., :2] >= -by).any(axis=1)).all(axis=1)
            left = left[beside & (left[..., 2] >= -room).any(axis=1)]
            if not len(left):
                return False
            if len(left) > MOST_PARTS:
                break
            left = np.concatenate(_halves(left, 1))
        return True

    def _through(self, group, point, axes):
        """The cuts of the ray with a group of patches, out of the solid less into it, or None."""
        poles, boxes, faces, centre, radius = group
        rows = np.flatnonzero(_reached(centre, radius + SLACK_MM, point, axes))
        left, low, size = _seen(poles[rows], point, axes), np.zeros((len(rows), 2)), np.ones((len(rows), 2))
        cuts = {}                                    # by face: (uv, how close counts as the same cut, sign)
        for level in range(DEEPEST):
            flat = left.reshape(len(left), left.shape[1] * left.shape[2], 4)
            keep = ((flat[..., :2] <= SLACK_MM).any(axis=1) & (flat[..., :2] >= -SLACK_MM).any(axis=1)).all(axis=1)
            keep &= (flat[..., 2] >= -SLACK_MM).any(axis=1)
            left, low, size, rows = left[keep], low[keep], size[keep], rows[keep]
            if not len(left):
                return sum(sign for found in cuts.values() for *_, sign in found)
            if len(left) > MOST_PARTS:
                return None
            sign, at, ahead = _single_cuts(left)
            for i in np.flatnonzero(sign):
                if abs(ahead[i]) <= SLACK_MM:
                    return None                      # the point is on the face
                if ahead[i] > 0 and not self._add(cuts, int(faces[rows[i]]), boxes[rows[i]], low[i] + at[i] * size[i],
                                                  int(sign[i]), point + ahead[i] * axes[:, 2]):
                    return None
            more = sign == 0
            left, low, size, rows = left[more], low[more], size[more], rows[more]
            side = level % 2
            first, second = _halves(left, 1 + side)
            size = size * np.where(np.arange(2) == side, 0.5, 1.0)
            left, low = np.concatenate([first, second]), np.concatenate([low, low + size * (np.arange(2) == side)])
            size, rows = np.concatenate([size, size]), np.concatenate([rows, rows])
        return None

    def _add(self, cuts, number, box, at, sign, where):
        """Add a cut unless it is there already, found by the part next to it. False where it cannot be told."""
        from OCP.TopAbs import TopAbs_IN, TopAbs_OUT
        from OCP.gp import gp_Pnt2d

        surface, trim, side = self.faces[number]
        uv, same = box[0] + at * (box[1] - box[0]), 4 * INSIDE * (box[1] - box[0])
        for other, near, its in cuts.setdefault(number, []):
            if np.all(np.abs(uv - other) <= np.maximum(same, near)):
                return its == side * sign                        # one cut has one sign: two that close are not settled
        found = surface.Value(*map(float, uv))
        if np.linalg.norm(np.array([found.X(), found.Y(), found.Z()]) - where) > EDGE_MM:
            return False                                         # not where the face itself is
        state = trim.Perform(gp_Pnt2d(*map(float, uv)))
        if state == TopAbs_IN:
            cuts[number].append((uv, same, side * sign))
        return state in (TopAbs_IN, TopAbs_OUT)


def _face_patches(face):
    """A face's surface, what tells whether a place on it is on the face, 1 or -1 as its normal points out or in, and its
    Bezier patches with their corners in u and v; None for a surface that is no plane, Bezier or B-spline."""
    from OCP.BRep import BRep_Tool
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    from OCP.BRepTools import BRepTools
    from OCP.BRepTopAdaptor import BRepTopAdaptor_FClass2d
    from OCP.Geom import Geom_RectangularTrimmedSurface
    from OCP.GeomAbs import GeomAbs_BezierSurface, GeomAbs_BSplineSurface, GeomAbs_Plane
    from OCP.GeomConvert import GeomConvert, GeomConvert_BSplineSurfaceToBezierSurface
    from OCP.TopAbs import TopAbs_REVERSED

    surface, geometry = BRepAdaptor_Surface(face), BRep_Tool.Surface_s(face)
    if surface.GetType() == GeomAbs_Plane:
        geometry = Geom_RectangularTrimmedSurface(geometry, *BRepTools.UVBounds_s(face))
    elif surface.GetType() not in (GeomAbs_BezierSurface, GeomAbs_BSplineSurface):
        return None
    spline = GeomConvert.SurfaceToBSplineSurface_s(geometry)
    if spline.IsUPeriodic():
        spline.SetUNotPeriodic()
    if spline.IsVPeriodic():
        spline.SetVNotPeriodic()
    us, vs = ([knot(i) for i in range(1, count + 1)] for knot, count in ((spline.UKnot, spline.NbUKnots()),
                                                                         (spline.VKnot, spline.NbVKnots())))
    split, patches = GeomConvert_BSplineSurfaceToBezierSurface(spline), []
    if (split.NbUPatches(), split.NbVPatches()) != (len(us) - 1, len(vs) - 1):
        return None
    for i, j in np.ndindex(len(us) - 1, len(vs) - 1):
        patch = split.Patch(i + 1, j + 1)
        patches.append((np.array([[_weighed(patch.Pole(m, n), patch.Weight(m, n)) for n in range(1, patch.NbVPoles() + 1)]
                                  for m in range(1, patch.NbUPoles() + 1)]),
                        np.array([[us[i], vs[j]], [us[i + 1], vs[j + 1]]])))
    return surface, BRepTopAdaptor_FClass2d(face, 1e-7), -1 if face.Orientation() == TopAbs_REVERSED else 1, patches


def _curve_pieces(edge):
    """The Bezier pieces of an edge, none for one that is a mere point; None for one without a curve."""
    from OCP.BRep import BRep_Tool
    from OCP.BRepAdaptor import BRepAdaptor_Curve
    from OCP.Geom import Geom_TrimmedCurve
    from OCP.GeomConvert import GeomConvert, GeomConvert_BSplineCurveToBezierCurve

    if BRep_Tool.Degenerated_s(edge):
        return []
    curve, ends = BRep_Tool.Curve_s(edge, 0.0, 1.0), BRepAdaptor_Curve(edge)
    if curve is None:
        return None
    split = GeomConvert_BSplineCurveToBezierCurve(GeomConvert.CurveToBSplineCurve_s(
        Geom_TrimmedCurve(curve, ends.FirstParameter(), ends.LastParameter())))
    return [np.array([_weighed(piece.Pole(m), piece.Weight(m)) for m in range(1, piece.NbPoles() + 1)])
            for piece in (split.Arc(i) for i in range(1, split.NbArcs() + 1))]


def _weighed(pole, weight):
    return pole.X() * weight, pole.Y() * weight, pole.Z() * weight, weight


def _balls(poles):
    """A ball round each patch's or curve's control points."""
    points = poles.reshape(len(poles), -1, 4)
    points = points[..., :3] / points[..., 3:]
    centre = 0.5 * (points.min(axis=1) + points.max(axis=1))
    return centre, np.linalg.norm(points - centre[:, None], axis=2).max(axis=1)


def _reached(centre, radius, point, axes):
    """Which balls the ray may touch."""
    seen = (centre - point) @ axes
    return (np.hypot(seen[:, 0], seen[:, 1]) <= radius) & (seen[:, 2] >= -radius)


def _seen(poles, point, axes):
    """Poles along the ray (third) and across it (first two), from its start, still times their weight."""
    return np.concatenate([(poles[..., :3] - point * poles[..., 3:]) @ axes, poles[..., 3:]], axis=-1)


def _halves(poles, axis):
    """The control points of the two halves of each Bezier patch or curve, halved along an axis (de Casteljau)."""
    row = np.moveaxis(poles, axis, 0)
    first, second = [row[0]], [row[-1]]
    while len(row) > 1:
        row = 0.5 * (row[1:] + row[:-1])
        first.append(row[0])
        second.append(row[-1])
    return np.moveaxis(np.array(first), 0, axis), np.moveaxis(np.array(second[::-1]), 0, axis)


def _bernstein(degree, at):
    """The Bernstein polynomials of a degree at each place, and their derivatives."""
    powers = lambda n: np.stack([comb(n, k) * at**k * (1 - at)**(n - k) for k in range(n + 1)], axis=1)  # noqa: E731
    low, none = powers(degree - 1), np.zeros((len(at), 1))
    return powers(degree), degree * (np.hstack([none, low]) - np.hstack([low, none]))


def _single_cuts(poles):
    """For each part: the sign of its one cut with the ray, by whether u, v and the ray are right-handed there, or 0 where
    it has none or may have several; the cut's place in the part; and how far along the ray it is."""
    count, degrees = len(poles), (poles.shape[1] - 1, poles.shape[2] - 1)
    sign, at = np.zeros(count, int), np.full((count, 2), 0.5)
    slopes = [(degrees[side] * np.diff(poles[..., :2], axis=1 + side)).reshape(count, -1, 2) for side in (0, 1)]
    mean = np.stack([slope.mean(axis=1) for slope in slopes], axis=2)
    size = np.linalg.norm(mean, axis=1).prod(axis=1)
    turn = mean[:, 0, 0] * mean[:, 1, 1] - mean[:, 0, 1] * mean[:, 1, 0]
    good = np.flatnonzero(np.abs(turn) > 1e-9 * size)
    inverse = np.linalg.inv(mean[good])
    for side, slope in enumerate(slopes):
        off = np.abs(np.einsum("nij,nkj->nki", inverse, slope[good]) - np.eye(2)[side]).max(axis=(1, 2)) \
            if len(good) else np.empty(0)
        good, inverse = good[off <= SINGLE], inverse[off <= SINGLE]
    ahead = np.zeros(count)
    if not len(good):
        return sign, at, ahead
    here, net, moved = at[good], poles[good], np.full(len(good), np.inf)
    for _ in range(40):
        (u, du), (v, dv) = _bernstein(degrees[0], here[:, 0]), _bernstein(degrees[1], here[:, 1])
        value = np.einsum("ni,nj,nijk->nk", u, v, net)
        slope = np.stack([np.einsum("ni,nj,nijk->nk", *along, net[..., :2]) for along in ((du, v), (u, dv))], axis=2)
        turned = slope[:, 0, 0] * slope[:, 1, 1] - slope[:, 0, 1] * slope[:, 1, 0]
        turned = np.where(np.abs(turned) > 1e-300, turned, np.inf)
        step = np.column_stack([slope[:, 1, 1] * value[:, 0] - slope[:, 0, 1] * value[:, 1],
                                slope[:, 0, 0] * value[:, 1] - slope[:, 1, 0] * value[:, 0]]) / turned[:, None]
        if moved.max() < 1e-12:
            break
        there = np.clip(here - step, -0.5, 1.5)
        moved, here = np.abs(there - here).max(axis=1), there
    hit = (np.abs(value[:, :2]).max(axis=1) <= SLACK_MM) & (np.abs(here - 0.5) <= 0.5 + INSIDE).all(axis=1)
    sign[good[hit]], at[good[hit]] = np.sign(turn[good[hit]]).astype(int), here[hit]
    ahead[good[hit]] = value[hit, 2] / value[hit, 3]
    return sign, at, ahead
