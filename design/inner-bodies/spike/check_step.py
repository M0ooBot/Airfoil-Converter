"""Check inner bodies built in SolidWorks, from their STEP files: the shape, the wall to S3F's outer skin, and the joint gap
between two bodies of a pair. Runs in WSL and never talks to SolidWorks.

    python design/inner-bodies/spike/check_step.py <FW-v1 repo> --bundles <folder of bundles> \\
        in250c=<STEP> in265c=<STEP> [--pair in250c in265c] [--out <report.json>]

Each body is named after its bundle, which is refused unless its hashes match, its report says it passes, its depth, cap
and tip are those spike.json gives the body, and its check points are the file pinned in spike.json or, for newer
bundles, in the bundle's report (both, where both pin one). The planned faces and edges come from the bundle. The outer
skin is the surface the bundle was generated from (build_spike.Wing, through the stations of the S3F SolidWorks master),
not a second STEP. Needs numpy, scipy and cadquery-ocp. Run it with a memory limit, as for build_spike.py.

A body passes when
- it is one valid solid, right side out, with the planned number of faces, exactly one of them flat: the root, at x = 0;
- its top is at the planned tip within END_MM;
- the wall is nowhere under the depth by more than WALL_MM + FOLLOW_MM, nor over it by more below the cap. WALL_MM is what
  the written curves are held to, FOLLOW_MM what SolidWorks may add in following them;
- no edge or vertex has a tolerance over TOLERANCE_MM, which could hide a slit that OpenCascade then calls valid;
- in the cap, where the wall has no upper limit, every sample lies on the intended cap within SHAPE_MM, or CREST_SHAPE_MM
  in the last CREST_HEIGHT_MM under the tip, where no section holds the skin. Each face is one skin of the intended cap,
  the one its samples lie nearest, and its samples are measured to that skin only, signed. The intended cap is made here
  afresh: true offset sections shrunk by the closing rule, as spike.json's settings for the body say;
- in the cap the two skins never cross, and where the intended cap is at least THIN_FROM_MM thick they stay at least
  THIN_FRACTION of that apart;
- every check point of the bundle lies on it within SHAPE_MM, or CREST_SHAPE_MM in the last CREST_HEIGHT_MM.
A pair passes when the deeper body's skin lies inside the shallower's, the gap within GAP_MM of the depths' difference
below the caps, and in the caps at least that difference less CAP_GAP_MM.

How it samples: every face but the root is triangulated and the triangles split until none is longer than 0.7 of a cell;
one point is then kept in each cell of CELLS_MM and put on the face itself. The report gives the furthest any of the skin
lies from a kept point. A defect narrower than that can go unseen unless it changes the faces. The pair check uses every
kept point.

How it reads a distance to a body (the pair gap, the check points, how far apart the cap's skins are): from each point a
Newton search for the nearest point on each face, started on every part of the face's mesh within START_MM of the mesh's
own nearest. The mesh lies within MESH_MM of the face, so the part holding the true nearest point is among them, and the
search refines it on the face to well under 1e-4 mm. A search can only read too large, which could lift a gap that is
too small into the allowed band. So in each pair the 100 lowest readings, the 100 highest and 300 at random are read
again by OpenCascade (a sixth of a second each, too slow for every point), and the pair fails if the two differ by more
than SEARCH_MM anywhere; no reading is replaced. Inside or outside is told by the face's normal where the nearest point
is inside a face, and by a solid classifier where it is on an edge. Where the search lands on a part of the surface that
was cut away from the face, OpenCascade's distance is used instead.
"""

from __future__ import annotations

import argparse
import json
import sys
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SOURCES = ("design/inner-bodies/spike/spike.json", "design/inner-bodies/spike/check_step.py",
           "design/inner-bodies/spike/build_spike.py", "src/airfoil_converter/tip/inner.py",
           "src/airfoil_converter/tip/offset.py")       # what the checks and the intended cap are made from
sys.path.insert(0, str(HERE))

import build_spike  # noqa: E402
from build_spike import inner, offset, swboundary  # noqa: E402

WALL_MM, FOLLOW_MM = 0.005, 0.001
GAP_MM = 0.010                # the two bodies' own WALL_MM each
CAP_GAP_MM = 0.001
# The last CREST_HEIGHT_MM under the tip, where no section holds the skin, needs up to 0.0094 on the real bodies
# (in150b); CREST_SHAPE_MM is about three times that.
SHAPE_MM, CREST_SHAPE_MM, CREST_HEIGHT_MM = 0.020, 0.030, 2.0
# The real bodies keep 0.89 (in140) or more of the intended thickness where it is 0.02 or more. Under that the skins meet at their
# shared edges, and samples there read 0 apart.
THIN_FRACTION, THIN_FROM_MM = 0.5, 0.02
TOLERANCE_MM = 1e-5           # the real STEPs read at most 5.2e-7 (in140)
END_MM = 0.05
ROOT_MM = 1e-3                # the root face lies at x = 0 within this
SEARCH_MM = 0.001
CREST_MM = 1.0                # the crest region: the cap's last millimetre of height
EDGE_BAND_MM = 1.0            # this close to the nose or tail line the "edge" cells apply
CELLS_MM = {"wing": 2.5, "winglet": 1.5, "edge": 0.5, "cap": 0.2, "crest": 0.1}
MESH_MM, MESH_RAD = 0.02, 0.1
START_MM, SPLIT_MM = 3 * MESH_MM, 1.0     # where searches start (see above); mesh triangles split to this for finding it


# ---------------------------------------------------------------- the solid
def read_step(path):
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.STEPControl import STEPControl_Reader

    reader = STEPControl_Reader()
    if reader.ReadFile(str(path)) != IFSelect_RetDone:
        raise ValueError(f"Could not read {path}")
    reader.SetSystemLengthUnit(1.0)
    if reader.TransferRoots() == 0:
        raise ValueError(f"No STEP roots transferred from {path}")
    return reader.OneShape()


def parts(shape, kind):
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SOLID, TopAbs_VERTEX
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS

    wanted, cast = {"solid": (TopAbs_SOLID, TopoDS.Solid_s), "face": (TopAbs_FACE, TopoDS.Face_s),
                    "edge": (TopAbs_EDGE, TopoDS.Edge_s), "vertex": (TopAbs_VERTEX, TopoDS.Vertex_s)}[kind]
    found, walk = [], TopExp_Explorer(shape, wanted)
    while walk.More():
        found.append(cast(walk.Current()))
        walk.Next()
    return found


def volume_of(solid):
    """Negative for a solid whose faces point inward."""
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps

    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(solid, props)
    return props.Mass()


def is_root(face):
    """Whether a face is the flat cut at the centreline."""
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    from OCP.GeomAbs import GeomAbs_Plane

    surface = BRepAdaptor_Surface(face)
    if surface.GetType() != GeomAbs_Plane:
        return False
    plane = surface.Plane()
    return abs(plane.Axis().Direction().X()) > 1 - 1e-9 and abs(plane.Location().X()) <= ROOT_MM


def is_flat(face):
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    from OCP.GeomAbs import GeomAbs_Plane

    return BRepAdaptor_Surface(face).GetType() == GeomAbs_Plane


def closest_on_triangles(p, tri):
    """The nearest point of each triangle tri[i] (N, 3, 3) to p[i], and its barycentric weights (Ericson's regions)."""
    tri = np.asarray(tri, float)
    a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
    dot = lambda x, y: (x * y).sum(axis=1)  # noqa: E731
    ab, ac = b - a, c - a
    d1, d2 = dot(ab, p - a), dot(ac, p - a)
    d3, d4 = dot(ab, p - b), dot(ac, p - b)
    d5, d6 = dot(ab, p - c), dot(ac, p - c)
    va, vb, vc = d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2
    safe = lambda x: np.where(np.abs(x) > 1e-300, x, 1e-300)  # noqa: E731
    on_ab, on_ac = d1 / safe(d1 - d3), d2 / safe(d2 - d6)
    on_bc = (d4 - d3) / safe((d4 - d3) + (d5 - d6))
    total = safe(va + vb + vc)
    v, w = vb / total, vc / total
    zero, one = np.zeros_like(d1), np.ones_like(d1)
    weights = np.select(
        [((d1 <= 0) & (d2 <= 0))[:, None], ((d3 >= 0) & (d4 <= d3))[:, None], ((vc <= 0) & (d1 >= 0) & (d3 <= 0))[:, None],
         ((d6 >= 0) & (d5 <= d6))[:, None], ((vb <= 0) & (d2 >= 0) & (d6 <= 0))[:, None],
         ((va <= 0) & (d4 - d3 >= 0) & (d5 - d6 >= 0))[:, None]],
        [np.column_stack([one, zero, zero]), np.column_stack([zero, one, zero]), np.column_stack([1 - on_ab, on_ab, zero]),
         np.column_stack([zero, zero, one]), np.column_stack([1 - on_ac, zero, on_ac]),
         np.column_stack([zero, 1 - on_bc, on_bc])],
        np.column_stack([1 - v - w, v, w]))
    return (weights[:, :, None] * tri).sum(axis=1), weights


class Face:
    """One skin face: samples all over it (uv, and near where they lie), and the search for the nearest point on it."""

    def __init__(self, face, cell):
        from OCP.BRep import BRep_Tool
        from OCP.BRepAdaptor import BRepAdaptor_Surface
        from OCP.BRepMesh import BRepMesh_IncrementalMesh
        from OCP.BRepTools import BRepTools
        from OCP.BRepTopAdaptor import BRepTopAdaptor_FClass2d
        from OCP.TopAbs import TopAbs_REVERSED
        from OCP.TopLoc import TopLoc_Location
        from scipy.spatial import cKDTree

        self.shape, self.surface = face, BRepAdaptor_Surface(face)
        self.trim = BRepTopAdaptor_FClass2d(face, 1e-7)
        self.bounds = BRepTools.UVBounds_s(face)
        self.out = -1.0 if face.Orientation() == TopAbs_REVERSED else 1.0
        BRepMesh_IncrementalMesh(face, MESH_MM, False, MESH_RAD, True)
        place = TopLoc_Location()
        mesh = BRep_Tool.Triangulation_s(face, place)
        if mesh is None or not mesh.HasUVNodes():
            raise ValueError("A face could not be triangulated")
        count, move = range(1, mesh.NbNodes() + 1), place.Transformation()          # a moved face's mesh is not moved
        nodes = np.array([(q.X(), q.Y(), q.Z(), p.X(), p.Y())
                          for q, p in ((mesh.Node(i).Transformed(move), mesh.UVNode(i)) for i in count)])
        corners = np.array([mesh.Triangle(i).Get() for i in range(1, mesh.NbTriangles() + 1)]) - 1
        samples, todo = [nodes], nodes[corners]                      # (T, 3, xyzuv)
        while len(todo):
            sides = np.stack([np.linalg.norm(todo[:, a, :3] - todo[:, b, :3], axis=1) for a, b in ((0, 1), (1, 2), (2, 0))])
            middle = todo.mean(axis=1)
            long = sides.max(axis=0) > 0.7 * cell(middle[:, :3])
            samples.append(middle[~long])
            # halve the longest side of the others
            turn = (sides.argmax(axis=0)[long][:, None] + np.arange(3)) % 3
            a, b, c = np.moveaxis(todo[long][np.arange(int(long.sum()))[:, None], turn], 1, 0)
            half = 0.5 * (a + b)
            todo = np.concatenate([np.stack([a, half, c], 1), np.stack([half, b, c], 1)])
        samples = np.vstack(samples)
        self.near, self.uv = samples[:, :3], samples[:, 3:]
        self.tree = cKDTree(self.near)
        # the mesh, split until no side is longer than SPLIT_MM, to find where to start the search for a nearest point
        done, todo = [], nodes[corners]
        while len(todo):
            sides = np.stack([np.linalg.norm(todo[:, a, :3] - todo[:, b, :3], axis=1) for a, b in ((0, 1), (1, 2), (2, 0))])
            long = sides.max(axis=0) > SPLIT_MM
            done.append(todo[~long])
            turn = (sides.argmax(axis=0)[long][:, None] + np.arange(3)) % 3
            a, b, c = np.moveaxis(todo[long][np.arange(int(long.sum()))[:, None], turn], 1, 0)
            half = 0.5 * (a + b)
            todo = np.concatenate([np.stack([a, half, c], 1), np.stack([half, b, c], 1)])
        self.mesh = np.concatenate(done).astype(np.float32)                    # (T, 3, xyzuv), only to start from
        centres = self.mesh[:, :, :3].mean(axis=1, dtype=float)
        self.centres = cKDTree(centres)
        self.reach = float(np.linalg.norm(self.mesh[:, :, :3] - centres[:, None], axis=2).max()) + 1e-3

    def starts(self, points):
        """Where to start the search for each point's nearest point on the face: the nearest point of each part of the
        mesh within START_MM of the mesh's own nearest, one to a MESH_MM cube. Returns the mesh's distance from each point,
        and the starts as point rows and uv."""
        import itertools

        tri = self.mesh[:, :, :3]
        _, near = self.centres.query(points, k=min(8, len(tri)))
        near = near.reshape(len(points), -1)
        rows = np.repeat(np.arange(len(points)), near.shape[1])
        upper = np.full(len(points), np.inf)
        np.minimum.at(upper, rows, np.linalg.norm(points[rows] - closest_on_triangles(points[rows], tri[near.ravel()])[0],
                                                  axis=1))
        # a part within D of a point has its centre within D + reach of it
        found = self.centres.query_ball_point(points, upper + START_MM + self.reach)
        counts = np.array([len(f) for f in found])
        rows, parts = np.repeat(np.arange(len(points)), counts), np.fromiter(itertools.chain.from_iterable(found), int,
                                                                              int(counts.sum()))
        foot, weights = closest_on_triangles(points[rows], tri[parts])
        dist = np.linalg.norm(points[rows] - foot, axis=1)
        best = np.full(len(points), np.inf)
        np.minimum.at(best, rows, dist)
        keep = dist <= best[rows] + START_MM
        rows, foot = rows[keep], foot[keep]
        uv = (weights[keep][:, :, None] * self.mesh[parts[keep], :, 3:].astype(float)).sum(axis=1)
        first = np.unique(np.column_stack([rows, np.floor(foot / MESH_MM)]), axis=0, return_index=True)[1]
        return best, rows[first], uv[first]

    def at(self, rows):
        points = (self.surface.Value(float(u), float(v)) for u, v in self.uv[rows])
        return np.array([(p.X(), p.Y(), p.Z()) for p in points]).reshape(-1, 3)

    def jet(self, u, v):
        from OCP.gp import gp_Pnt, gp_Vec

        p, vectors = gp_Pnt(), [gp_Vec() for _ in range(5)]
        self.surface.D2(u, v, p, *vectors)
        return [np.array([q.X(), q.Y(), q.Z()]) for q in (p, *vectors)]

    def foot(self, point, u, v, iterations=40):
        """The nearest point of the face's surface reached from (u, v): its distance; whether point lies inside the body
        there, or None where the normal cannot say (the nearest point is on an edge); and whether that nearest point
        was cut away from the face, as by a notch. Newton on half the squared distance; at a bound the search goes on
        along it."""
        from OCP.TopAbs import TopAbs_OUT
        from OCP.gp import gp_Pnt2d

        lows, highs = np.array(self.bounds[0::2]), np.array(self.bounds[1::2])
        at = np.array([u, v], float)
        x, a, b, aa, bb, ab = self.jet(*at)
        r = x - point
        for _ in range(iterations):
            g = np.array([r @ a, r @ b])
            h = np.array([[a @ a + r @ aa, a @ b + r @ ab], [a @ b + r @ ab, b @ b + r @ bb]])
            gauss = np.array([[a @ a, a @ b], [a @ b, b @ b]])
            free = ~(((at <= lows) & (g > 0)) | ((at >= highs) & (g < 0)))
            free &= np.diag(gauss) > 1e-20                       # a collapsed edge has no direction along it
            if not free.any():
                break
            here = np.ix_(free, free)
            h = h[here] if np.linalg.eigvalsh(h[here]).min() > 1e-9 * np.trace(gauss[here]) else gauss[here]
            step = np.zeros(2)
            step[free] = np.linalg.lstsq(h, -g[free], rcond=None)[0]
            for _ in range(30):                                  # shorten until the distance does not grow
                there = np.clip(at + step, lows, highs)
                jet = self.jet(*there)
                if np.linalg.norm(jet[0] - point) <= np.linalg.norm(r) * (1 + 1e-15):
                    break
                step = step / 2
            else:
                break
            moved = np.abs(there - at) / (highs - lows)
            at, (x, a, b, aa, bb, ab) = there, jet
            r = x - point
            if moved.max() < 1e-12:
                break
        dist, normal = float(np.linalg.norm(r)), np.cross(a, b) * self.out
        edge = 1e-9 * (highs - lows)
        size = dist * np.linalg.norm(normal)
        if np.any(at <= lows + edge) or np.any(at >= highs - edge) or size <= 0 or abs(r @ normal) < 0.9999 * size:
            side = None
        else:
            side = bool(r @ normal > 0)
        return dist, side, self.trim.Perform(gp_Pnt2d(*map(float, at))) == TopAbs_OUT


class Body:
    """A solid, what its bundle planned for it (name, d, start, reach, tip, faces, edges, checks, and off_cap(points), the
    distance to the intended cap) and its readings.

    outer knows the surroundings: height(points) above the plane heights run from, -inf where they mean nothing;
    region(points) below the cap and the distance to the outer skin; cell(points) for the sampling."""

    def __init__(self, shape, planned, outer):
        from OCP.BRep import BRep_Tool
        from OCP.BRepCheck import BRepCheck_Analyzer
        from scipy.spatial import cKDTree

        self.planned, self.name, self.d = planned, planned.name, planned.d
        self.solids, faces = parts(shape, "solid"), parts(shape, "face")
        self.shape, self.failures = shape, []
        roots, flat = [f for f in faces if is_root(f)], [f for f in faces if is_flat(f)]
        valid = bool(BRepCheck_Analyzer(shape).IsValid())
        volume = sum(volume_of(solid) for solid in self.solids)
        tolerance = {kind: max((BRep_Tool.Tolerance_s(part) for part in parts(shape, kind)), default=0.0)
                     for kind in ("edge", "vertex")}
        self.record = {"depth_mm": self.d, "solids": len(self.solids), "valid": valid, "volume_mm3": volume,
                       "largest_tolerance_mm": tolerance, "faces": len(faces),
                       "planned_faces": planned.faces, "flat_faces": len(flat), "root_faces": len(roots)}
        if len(self.solids) != 1:
            self.failures.append(f"{len(self.solids)} solids, not 1")
        if not valid:
            self.failures.append("OpenCascade finds the shape invalid")
        for kind, value in tolerance.items():
            if value > TOLERANCE_MM:
                self.failures.append(f"an {kind} has a tolerance of {value:.2g} mm, over {TOLERANCE_MM:g}")
        if volume <= 0:
            self.failures.append(f"the solid is inside out (volume {volume:.0f} mm3)")
        if len(faces) != planned.faces:
            self.failures.append(f"{len(faces)} faces, not the planned {planned.faces}")
        if len(roots) != 1 or len(flat) != 1:
            self.failures.append(f"{len(flat)} flat faces, {len(roots)} of them the root at x = 0; only the root may be flat")
        self.edges = cKDTree(planned.edges)

        def cell(points):
            h = outer.height(points) - planned.start
            size = outer.cell(points)
            size = np.where(self.edges.query(points)[0] <= EDGE_BAND_MM, CELLS_MM["edge"], size)
            size = np.where(h > 0, CELLS_MM["cap"], size)
            return np.where(h > planned.reach - CREST_MM, CELLS_MM["crest"], size)

        # everything but one root face is skin and is measured, flat or not
        self.faces = [Face(f, cell) for f in faces if not roots or not f.IsSame(roots[0])]
        kept, spacing = [], {}
        for face in self.faces:
            size = cell(face.near)
            rows = [here[np.unique(np.floor(face.near[here] / s), axis=0, return_index=True)[1]]
                    for s in np.unique(size) for here in [np.flatnonzero(size == s)]]
            rows = np.sort(np.concatenate(rows))
            kept.append(face.at(rows))
            away = cKDTree(face.near[rows]).query(face.near)[0]
            for s in np.unique(size):
                spacing[f"{s:g}"] = max(spacing.get(f"{s:g}", 0.0), float(away[size == s].max()))
        self.points, self.near = np.vstack(kept), np.vstack([face.near for face in self.faces])
        self.owner = np.concatenate([np.full(len(points), n) for n, points in enumerate(kept)])     # each point's face
        self.record["sampling"] = {"points": len(self.points), "furthest_skin_from_a_point_mm_by_cell": spacing}

    def in_cap(self, outer, points):
        return outer.height(points) > self.planned.start

    def regions(self, outer, points, region):
        h = outer.height(points) - self.planned.start
        region = np.where(h > 0, "cap", np.asarray(region, dtype=object))
        return np.where(h > self.planned.reach - CREST_MM, "crest", region)

    def nearest(self, points, faces):
        """Each point's nearest point on the faces numbered: its distance, whether the point is inside the body by that
        face (None where the normal cannot say), and whether it was cut away from the face."""
        points = np.asarray(points, float)
        out, inside, cut = np.full(len(points), np.inf), np.full(len(points), None, dtype=object), np.zeros(len(points), bool)
        for lo in range(0, len(points), 2000):                                   # a few at a time, for memory
            here = points[lo:lo + 2000]
            found = [(n, *self.faces[n].starts(here)) for n in faces]
            mesh = np.min([f[1] for f in found], axis=0)
            for n, near, rows, uv in found:
                use = near[rows] <= mesh[rows] + START_MM
                for i, (u, v) in zip((rows[use] + lo).tolist(), uv[use]):
                    dist, side, gone = self.faces[n].foot(points[i], u, v)
                    if dist < out[i]:
                        out[i], inside[i], cut[i] = dist, side, gone
        return out, inside, cut

    def gap(self, points):
        """Each point's distance to this body's skin, positive when the point is inside the body."""
        from OCP.BRepClass3d import BRepClass3d_SolidClassifier
        from OCP.TopAbs import TopAbs_OUT
        from OCP.gp import gp_Pnt

        points = np.asarray(points, float)
        out, inside, cut = self.nearest(points, range(len(self.faces)))
        if cut.any():
            # the surface goes on where the face does not: only the face counts
            out[cut], inside[cut] = self.distance_by_opencascade(points[cut], self.faces), None
        classifier = BRepClass3d_SolidClassifier(self.solids[0])
        for i in [i for i, side in enumerate(inside) if side is None]:
            classifier.Perform(gp_Pnt(*map(float, points[i])), 1e-7)
            inside[i] = classifier.State() != TopAbs_OUT          # on the root face is inside the skin
        return np.where(inside.astype(bool), out, -out)

    def apart(self, points, owner, skin):
        """Each point's distance to the faces of the other skin than its own face's, negative where it lies outside the
        body by them: there the two skins have crossed. owner is each point's face, skin each face's skin (-1 none)."""
        out = np.full(len(points), np.inf)
        for k in np.unique(skin[owner][skin[owner] >= 0]):
            rows = np.flatnonzero(skin[owner] == k)
            others = [n for n in range(len(self.faces)) if skin[n] >= 0 and skin[n] != k]
            if not others:
                continue
            dist, inside, cut = self.nearest(points[rows], others)
            if cut.any():
                # nearest on the surface where it was cut away from the face: only the faces count
                dist[cut] = self.distance_by_opencascade(points[rows][cut], [self.faces[n] for n in others])
            out[rows] = np.where(inside == False, -dist, dist)  # noqa: E712
        return out

    def distance_by_opencascade(self, points, faces):
        from OCP.BRep import BRep_Builder
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
        from OCP.BRepExtrema import BRepExtrema_DistShapeShape
        from OCP.TopoDS import TopoDS_Compound
        from OCP.gp import gp_Pnt

        builder, skin = BRep_Builder(), TopoDS_Compound()
        builder.MakeCompound(skin)
        for face in faces:
            builder.Add(skin, face.shape)
        return np.array([BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*map(float, p))).Vertex(), skin).Value()
                         for p in points])


# ---------------------------------------------------------------- the readings
def spread(values, names, points):
    out = {}
    for name in dict.fromkeys(names.tolist()):
        rows = np.flatnonzero(names == name)
        lo, hi = rows[values[rows].argmin()], rows[values[rows].argmax()]
        out[name] = {"points": len(rows), "min_mm": float(values[lo]), "min_at": points[lo].round(3).tolist(),
                     "max_mm": float(values[hi]), "max_at": points[hi].round(3).tolist()}
    return out


def worst_of(values, wrong, points, text):
    rows = np.flatnonzero(wrong)
    worst = rows[np.abs(values[rows]).argmax()]
    return f"{text}: {values[worst]:+.4f} mm at {points[worst].round(2).tolist()} ({len(rows)} points)"


def check_body(shape, planned, outer):
    """Read one body and judge it; returns it with its record, failures and samples."""
    body = Body(shape, planned, outer)
    points = body.points
    wall, region = outer.wall(points)
    wall = wall - body.d
    body.region, capped = body.regions(outer, points, region), body.in_cap(outer, points)
    body.record["wall_minus_depth"] = spread(wall, body.region, points)
    limit = WALL_MM + FOLLOW_MM
    for wrong, text in ((wall < -limit, "wall under the depth"), ((wall > limit) & ~capped, "wall over the depth below the cap")):
        if wrong.any():
            body.failures.append(worst_of(wall, wrong, points, text))
    tip = float(outer.height(planned.tip[None])[0])
    top, root = float(outer.height(body.near).max()) - tip, float(body.near[:, 0].max())
    body.record["ends"] = {"top_past_planned_tip_mm": top, "root_x_mm": root}
    if abs(top) > END_MM or abs(root) > END_MM:
        body.failures.append(f"the ends miss their plan: top {top:+.3f} mm, root x {root:+.3f} mm")

    def heights(points):
        crest = outer.height(points) > tip - CREST_HEIGHT_MM
        return crest, np.where(crest, f"last {CREST_HEIGHT_MM:g} mm", np.where(body.in_cap(outer, points), "cap",
                                                                                "below the cap"))

    def shape(points, off, record, text):
        """Judge how far points lie from where they should, by the limit of their height."""
        crest, names = heights(points)
        body.record[record] = spread(off, names, points)
        wrong = np.abs(off) > np.where(crest, CREST_SHAPE_MM, SHAPE_MM)
        if wrong.any():
            body.failures.append(worst_of(off, wrong, points, text))

    if capped.any():
        cap, owner = points[capped], body.owner[capped]
        off, thick = planned.off_cap(cap)
        skin = cap_skins(off, owner, len(body.faces))
        rows = np.arange(len(cap))
        body.record["cap_skin_of_each_face"] = skin.tolist()
        shape(cap, off[skin[owner], rows], "cap_samples_off_the_intended_cap", "the cap is off its shape")
        if len(off) == 2:
            missing = [name for k, name in enumerate(("upper", "lower")) if k not in skin]
            if missing:
                body.failures.append(f"no face is the cap's {missing[0]} skin")
            else:
                thin_skins(body, cap, body.apart(cap, owner, skin), thick[skin[owner], rows], heights(cap)[1])
    else:
        body.failures.append("the body has no cap")
    if len(planned.checks):
        shape(planned.checks, np.abs(body.gap(planned.checks)), "check_points_off_the_body", "check points off the body")
    else:
        body.failures.append("no check points to read the body's shape at")
    return body


def cap_skins(off, owner, faces):
    """Which skin of the intended cap each face is: the one its cap samples lie nearest, by their median distance. off is
    each sample's distance to each skin; -1 for a face without samples in the cap."""
    skin = np.full(faces, -1)
    for n in np.unique(owner):
        skin[n] = int(np.argmin(np.median(np.abs(off[:, owner == n]), axis=1)))
    return skin


def thin_skins(body, points, apart, intended, names):
    """Judge how far apart the cap's two skins are against the intended thickness there. Where that is under
    THIN_FROM_MM, close to the shared edges and the tip, a share of it means little, so only a crossing is judged."""
    held = intended >= THIN_FROM_MM
    share = np.where(held, apart / np.maximum(intended, 1e-12), np.inf)
    record = {}
    for name in dict.fromkeys(names.tolist()):
        here = names == name
        worst = np.flatnonzero(here)[share[here].argmin()]
        least = np.flatnonzero(here)[apart[here].argmin()]
        record[name] = {"points": int(here.sum()), "least_apart_mm": float(apart[least]),
                        "least_apart_at": points[least].round(3).tolist(),
                        "least_share_of_intended": float(share[worst]) if held[here].any() else None,
                        "least_share_at": points[worst].round(3).tolist(), "intended_there_mm": float(intended[worst]),
                        "apart_there_mm": float(apart[worst])}
    body.record["cap_skins_apart"] = record
    thin = held & (apart >= 0) & (share < THIN_FRACTION)
    for wrong, text in ((apart < 0, "the cap's skins cross"),
                        (thin, f"the cap's skins are under {THIN_FRACTION:g} of the intended thickness apart")):
        if wrong.any():
            body.failures.append(worst_of(apart, wrong, points, text))


def check_pair(first, second, outer):
    shallow, deep = sorted((first, second), key=lambda b: b.d)
    clearance = deep.d - shallow.d
    points = deep.points
    capped = outer.height(points) > min(shallow.planned.start, deep.planned.start)
    names = np.where(capped & ~np.isin(deep.region, ("cap", "crest")), "cap", deep.region)
    gap = shallow.gap(points)
    order = np.argsort(gap)
    again = np.unique(np.concatenate([order[:100], order[-100:],
                                      np.random.default_rng(0).choice(len(points), min(300, len(points)), replace=False)]))
    differ = np.abs(np.abs(gap[again]) - shallow.distance_by_opencascade(points[again], shallow.faces))
    record = {"shallow": shallow.name, "deep": deep.name, "clearance_mm": clearance, "points": len(points),
              "gap": spread(gap, names, points),
              "search_against_opencascade": {"points": len(again), "most_apart_mm": float(differ.max())}}
    off, failures = gap - clearance, []
    for wrong, text in ((~capped & (np.abs(off) > GAP_MM), f"gap off {clearance:.2f} mm below the caps"),
                        (capped & (off < -CAP_GAP_MM), f"gap under {clearance:.2f} mm in the caps")):
        if wrong.any():
            failures.append(worst_of(off, wrong, points, text))
    if (gap <= 0).any():
        failures.append(f"the deeper body touches or leaves the shallower: {gap.min():.4f} mm at "
                        f"{points[gap.argmin()].round(2).tolist()} ({int((gap <= 0).sum())} points)")
    if differ.max() > SEARCH_MM:
        worst = again[differ.argmax()]
        failures.append(f"the gap search and OpenCascade differ by {differ.max():.4f} mm at {points[worst].round(2).tolist()} "
                        f"({int((differ > SEARCH_MM).sum())} of {len(again)} points read by both)")
    return {**record, "failures": failures, "passes": not failures}


# ---------------------------------------------------------------- S3F and its bundles
class S3F:
    """The surroundings of S3F's inner bodies: its outer skin, and heights square to the straight winglet's planes."""

    def __init__(self, wing):
        self.wing = wing

    def height(self, points):
        points = np.asarray(points, float)
        return np.where(-points[:, 0] > 600.0, (points - self.wing.origin) @ self.wing.up, -np.inf)

    def cell(self, points):
        return np.where(-points[:, 0] > 476.0, CELLS_MM["winglet"], CELLS_MM["wing"])

    def wall(self, points):
        found = [self.wing.skin.distance(points[i:i + 20000]) for i in range(0, len(points), 20000)]
        sigma, names = np.concatenate([f["params"] for f in found])[:, 1], self.wing.names
        region = np.full(len(points), "winglet", dtype=object)
        for last, name in ((self.wing.last, "bend"), (names.index("fin_s020"), "wing to fin"),
                           (names.index("wing_s101"), "panel")):
            region[sigma <= last] = name
        region[-points[:, 0] <= 75.0] = "centre"
        return np.concatenate([f["distance"] for f in found]), region


class IntendedCap:
    """The cap a bundle was made for, as two skins of its own, upper and lower: true offset sections at CAP_ROWS heights
    between the start plane and the tip, shrunk by the closing rule, and two a little below the start so that points at
    the seam have their nearest point on it. It owes nothing to the written curves. Against fresh points of the rule it is
    right to 0.00001 mm, and to 0.003 mm at the very tip, where it ends."""

    CAP_ROWS, ALONG, TIP = 50, 64, 0.005          # rows in s = sqrt(1 - h / R) from 1 to TIP; points along each skin
    FRACTIONS = tuple((0.5 * (1 - np.cos(np.pi * np.linspace(0, 1, ALONG + 1)[1:-1]))).tolist())

    def __init__(self, rows):
        """rows: one dict per height, root first, holding the points "le", "te" and (side, f) for each side and each of
        FRACTIONS."""
        from scipy.spatial import cKDTree

        self.skins = []
        for side in ("upper", "lower"):
            grid = np.array([[row[key] for key in ("le", *((side, f) for f in self.FRACTIONS), "te")] for row in rows])
            surface = offset.RowSurface(grid)
            sigma, t = np.meshgrid(np.arange(0, surface.K - 0.75, 0.25), np.arange(surface.M, dtype=float), indexing="ij")
            cloud = np.vstack([surface.sample(s, t[0]) for s in sigma[:, 0]])
            self.skins.append((surface, cKDTree(cloud), t.ravel(), sigma.ravel()))
        # each skin's normal turned outward: away from the other skin halfway along and up
        middle = [self._jets(n, [(s.M - 1) / 2], [(s.K - 1) / 2]) for n, (s, *_) in enumerate(self.skins)]
        self.outward = [-1.0 if np.cross(a, b)[0] @ (middle[1 - n][0] - x)[0] > 0 else 1.0
                        for n, (x, a, b, *_) in enumerate(middle)]

    @classmethod
    def from_wing(cls, wing, made):
        """From the wing and the body's build_spike.Cap."""
        keys = [(side, f) for side in ("upper", "lower") for f in cls.FRACTIONS]
        rows = []
        for below in (1.0, 0.5):
            section = wing.at_height(made.start - below, made.d)
            found, frame = inner._lens_points(section, {key: key for key in keys})
            rows.append({**found, "le": frame["nose"], "te": frame["P"][0]})
        rows += [made.guide_rows(float(s), [*keys, "le", "te"]) for s in np.linspace(1.0, cls.TIP, cls.CAP_ROWS)]
        return cls(rows)

    def _jets(self, n, t, sigma):
        e = self.skins[n][0].evaluate(t, sigma)
        return e["X"], e["Xt"], e["Xs"], e["Xtt"], e["Xts"], e["Xss"]

    def _foot(self, n, points):
        """The nearest point of skin n to each point: t, sigma, distance, foot."""
        surface, tree, t, sigma = self.skins[n]
        bounds = ((0.0, surface.M - 1.0), (0.0, surface.K - 1.0))
        near, best = tree.query(points, k=9)[1], None
        for seed in (0, 3, 8):
            at = near[:, seed]
            found = offset._station_foot(lambda a, b: self._jets(n, a, b), points, t[at], sigma[at], bounds)
            if best is None:
                best = [np.array(v, float) for v in found]
            else:
                better = found[2] < best[2]
                for mine, theirs in zip(best, found):
                    mine[better] = np.asarray(theirs)[better]
        return best

    def off(self, points):
        """Each point's distance to each skin (rows upper, lower), positive outside the cap, and the intended thickness
        there: from the point's foot on that skin to the other skin."""
        points = np.asarray(points, float)
        off, thick = np.zeros((2, len(points))), np.zeros((2, len(points)))
        for n in (0, 1):
            t, sigma, dist, foot = self._foot(n, points)
            _, a, b, *_ = self._jets(n, t, sigma)
            outside = ((points - foot) * np.cross(a, b)).sum(1) * self.outward[n] >= 0
            off[n] = np.where(outside, dist, -dist)
            thick[n] = self._foot(1 - n, foot)[2]
        return off, thick


def read_checks(path, count, pinned):
    """A bundle's check points, refused (ValueError) unless they are the pinned file and make sense."""
    data = path.read_bytes()
    found = sha256(data).hexdigest()
    if pinned is None:
        raise ValueError(f"{path.name} is pinned neither in its bundle's report nor in spike.json (its SHA-256 is {found})")
    if found != pinned:
        raise ValueError(f"{path.name} is not the pinned file (SHA-256 {found}, pinned {pinned})")
    checks = np.array(json.loads(data), float)
    if checks.ndim != 2 or checks.shape[1] != 3 or len(checks) != count or not len(checks):
        raise ValueError(f"{path.name} holds no list of the {count} points its bundle wrote")
    if not np.isfinite(checks).all() or len(np.unique(checks, axis=0)) != len(checks):
        raise ValueError(f"{path.name} repeats points or holds some that are not numbers")
    return checks


def read_bundle(bundles, name, wing, settings):
    """What a bundle planned. Refused (ValueError) unless swboundary accepts it, which checks every hash, the inventory
    and that its report passes; unless it was made from the same FW-v1 files as the outer skin here; unless its depth,
    cap settings, start height and tip are those spike.json's settings give the body; and unless its check points are
    the file pinned in spike.json and in its report, where either pins one."""
    folder = bundles / name
    (plan, digest, curves), _ = swboundary.load_pair(folder.resolve(), None)
    report = json.loads((folder / "tip-report.json").read_bytes())
    sources = report["source"].get("fw_v1_sha256", {})
    if any(sources.get(path) != wanted for path, wanted in wing.sources.items()):
        raise ValueError(f"{name} was generated from other FW-v1 files than these")
    if name not in settings["bodies"]:
        raise ValueError(f"{name} is not a body of spike.json")
    body = settings["bodies"][name]
    d = float(body["depth"])
    planned = {"depth_mm": d, "start_y_mm": body["start_y"], "reach_mm": body["reach"],
               "closes_at_chord": settings["close_at_chord"],
               "sections_up_to": body.get("cap_sections_up_to", settings["cap_sections_up_to"]),
               "guide_row_ratio": body.get("guide_row_ratio", settings["guide_row_ratio"])}
    cap = report["cap"]
    found = {"depth_mm": report["depth_mm"], **{key: cap.get(key) for key in planned if key != "depth_mm"}}
    differ = [f"{key} {found[key]} against {planned[key]}" for key in planned if found[key] != planned[key]]
    made = build_spike.Cap(wing, d, body["start_y"], body["reach"], settings["close_at_chord"])
    if abs(cap["start_height_mm"] - made.start) > 1e-9:
        differ.append(f"start_height_mm {cap['start_height_mm']} against {made.start}")
    tip = np.array(made.tip, float)
    if np.linalg.norm(np.array(cap["tip_mm"], float) - tip) > 1e-5:           # the tip is written to six decimals
        differ.append(f"tip_mm {cap['tip_mm']} against {tip.round(6).tolist()}")
    if differ:
        raise ValueError(f"{name} does not match spike.json: " + ", ".join(differ))
    pins = {pin for pin in (settings.get("checks_sha256", {}).get(name), report["check_points"].get("sha256")) if pin}
    if len(pins) > 1:
        raise ValueError(f"{name}'s check points are pinned to two files: {sorted(pins)}")
    checks_path = bundles / f"{name}-checks.json"
    checks = read_checks(checks_path, report["check_points"]["count"], next(iter(pins), None))
    edges = [inner._dense(inner._rows(curves[plan["files"][f"{report['name']}_{end}"]]), 64) for end in ("le", "te")]
    return SimpleNamespace(name=name, d=d, start=made.start, reach=float(body["reach"]), tip=tip,
                           faces=plan["expected_body"]["faces"], edges=np.vstack(edges), checks=checks,
                           off_cap=IntendedCap.from_wing(wing, made).off,
                           bundle={"manifest_sha256": digest,
                                   "checks_sha256": sha256(checks_path.read_bytes()).hexdigest()})


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("repo", type=Path, help="the FW-v1 repo (read only)")
    parser.add_argument("bodies", nargs="+", metavar="NAME=STEP")
    parser.add_argument("--bundles", type=Path, required=True, help="folder holding <name>/ and <name>-checks.json")
    parser.add_argument("--pair", nargs=2, action="append", default=[], metavar="NAME")
    parser.add_argument("--out", type=Path, help="write the full report here as JSON")
    args = parser.parse_args()
    named = dict(item.split("=", 1) for item in args.bodies if "=" in item)
    if len(named) != len(args.bodies) or any(n not in named for pair in args.pair for n in pair):
        parser.error("bodies are NAME=STEP, each name once, and a pair names two of them")
    settings = json.loads((HERE / "spike.json").read_bytes())
    wing = build_spike.Wing(args.repo.resolve(), settings)
    outer, planned = S3F(wing), {name: read_bundle(args.bundles, name, wing, settings) for name in named}
    bodies = {}
    for name, step in named.items():
        body = bodies[name] = check_body(read_step(step), planned[name], outer)
        body.record = {"step": Path(step).name, "step_sha256": sha256(Path(step).read_bytes()).hexdigest(),
                       "bundle": planned[name].bundle, **body.record,
                       "failures": body.failures, "passes": not body.failures}
        print(json.dumps({name: body.record}, indent=1), flush=True)
    pairs = [check_pair(*(bodies[name] for name in pair), outer) for pair in args.pair]
    for pair in pairs:
        print(json.dumps(pair, indent=1), flush=True)
    limits = {"wall_mm": WALL_MM + FOLLOW_MM, "gap_mm": GAP_MM, "cap_gap_mm": CAP_GAP_MM, "shape_mm": SHAPE_MM,
              f"shape_in_the_last_{CREST_HEIGHT_MM:g}_mm_mm": CREST_SHAPE_MM, "skins_apart_share": THIN_FRACTION,
              "skins_apart_from_intended_mm": THIN_FROM_MM, "tolerance_mm": TOLERANCE_MM}
    sources = {path: sha256((ROOT / path).read_bytes().replace(b"\r\n", b"\n")).hexdigest() for path in SOURCES}
    report = {"sources_sha256": {"of": "each file with CRLF read as LF, the bytes git stores", **sources},
              "limits": limits, "cells_mm": CELLS_MM,
              "bodies": {name: b.record for name, b in bodies.items()}, "pairs": pairs}
    if args.out:
        args.out.write_text(json.dumps(report, indent=1) + "\n")
    passes = all(b.record["passes"] for b in bodies.values()) and all(p["passes"] for p in pairs)
    print("PASS" if passes else "FAIL")
    return 0 if passes else 1


if __name__ == "__main__":
    raise SystemExit(main())
