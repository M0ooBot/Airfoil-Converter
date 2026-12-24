"""Check inner bodies built in SolidWorks, from their STEP files: the shape, the wall to the outer skin, and the joint gap
between two bodies of a pair. Never talks to SolidWorks.

    python -m airfoil_converter.tip.step_check <set folder> in150=<STEP> in165=<STEP> [--pair in150 in165] \\
        [--out <report.json>]

The set folder is what inner_bundle wrote. Each body is named after its bundle, which is refused unless its hashes match
the set's manifest, its report says it passes, and its cap made afresh has the start and tip the report gives. Without
--pair every pair of the set with both bodies given is checked. The planned faces and edges come from the bundle. The outer
skin is the surface the bundle was made from (row_skin.OuterWing on the set's own copy of the outer file), not a second
STEP. Needs numpy, scipy and cadquery-ocp. Run it with a memory limit.

A body passes when
- it is one valid solid, right side out, with the planned number of faces, exactly one of them flat: the root,
  in the plane of the outer wing's first section, the centre plane but for a wing that starts outboard of it. SolidWorks
  may also return the same skin cut across at every section. That passes too, if it has exactly the faces, edges and
  vertices the cuts make, one seam along each half of each section, and no seam where the faces' normals turn by more than
  SEAM_DEG. The report's "topology" says which of the two it is, and the worst seam;
- its top is at the planned tip within END_MM;
- the wall is nowhere under the depth by more than WALL_MM + FOLLOW_MM, nor over it by more below the cap, not counting
  what rounding a nose took off there. WALL_MM is what the written curves are held to, FOLLOW_MM what SolidWorks may add
  in following them;
- no edge or vertex has a tolerance over TOLERANCE_MM, which could hide a slit that OpenCascade then calls valid;
- in the cap, where the wall has no upper limit, every sample lies on the intended cap within SHAPE_MM, or CREST_SHAPE_MM
  in the last CREST_HEIGHT_MM under the tip, where no section holds the skin. Each face is one skin of the intended cap,
  the one its samples lie nearest, and its samples are measured to that skin only, signed. The intended cap is made here
  afresh: true offset sections shrunk by the closing rule, with the start, reach and nose radius of the bundle's report;
- in the cap the two skins never cross. SolidWorks can leave a tiny ridge on each skin beside the tip with an open groove
  between them, and from one ridge the nearest point of the other skin lies across the groove, which reads like a crossing.
  So where a reading is negative, the PLACES along the line to the other skin are looked at: rays are cut with the exact
  faces, by a method that skips no cut (line_cuts), and each cut counted by the way the face looks. That gives 0 in air, 1
  in material and -1 or 2 where the skins have passed each other. It is a pair of ridges only where every place is in air;
  they are reported ("facing_ridges"), not failed. Anything else fails, a count that is not settled too. And where the
  intended cap is at least THIN_FROM_MM thick the skins stay at least THIN_FRACTION of that apart;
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
import itertools
import json
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from .. import swboundary
from . import bodies, closing, inner, offset
from .inner_bundle import CHECK_POINTS, OUTER_COPY, PARENT, PARENT_FORMAT, cap_of
from .line_cuts import Cuts
from .outer_file import parse_outer_sections
from .row_skin import OuterWing

HERE = Path(__file__).resolve().parent
SOURCES = ("step_check.py", "line_cuts.py", "inner_bundle.py", "closing.py", "rounding.py", "row_skin.py", "inner.py",
           "offset.py")                                 # what the checks and the intended cap are made from

WALL_MM, FOLLOW_MM = 0.005, 0.001
GAP_MM = 0.010                # the two bodies' own WALL_MM each
CAP_GAP_MM = 0.001
# The last CREST_HEIGHT_MM under the tip, where no section holds the skin, needs up to 0.0094 on the real bodies
# (in150b); CREST_SHAPE_MM is about three times that.
SHAPE_MM, CREST_SHAPE_MM, CREST_HEIGHT_MM = 0.020, 0.030, 2.0
# The real bodies keep 0.89 (in140) or more of the intended thickness where it is 0.02 or more. Under that the skins meet at their
# shared edges, and samples there read 0 apart.
THIN_FRACTION, THIN_FROM_MM = 0.5, 0.02
TOLERANCE_MM = 1e-5           # the real STEPs read at most 5.75e-6 (flared in120), the others 5.2e-7
END_MM = 0.05
ROOT_MM = 1e-3                # the root face lies in the centre plane within this
TIP_MM = 1e-5                 # a cap made afresh starts and closes where the report says within this
SEARCH_MM = 0.001
CREST_MM = 1.0                # the crest region: the cap's last millimetre of height
EDGE_BAND_MM = 1.0            # this close to the nose or tail line the "edge" cells apply
CELLS_MM = {"wing": 2.5, "winglet": 1.5, "edge": 0.5, "cap": 0.2, "crest": 0.1}
MESH_MM, MESH_RAD = 0.02, 0.1
PARTS_AT_ONCE = 300_000        # mesh parts measured at once, for memory
# A seam along a section lies within SEAM_OFF_MM of its written curve. It is read at SEAM_SAMPLES places, closer together
# toward its ends, and at SEAM_PLACES in each stretch between two knots of either face or of the seam's own curves. Within a
# stretch the turn of two cubic faces is a polynomial of degree 10 at most, so it cannot be nothing at all those places and
# more between them. The real one (flared in120, 31 sections) turns by at most 0.0003 deg.
SEAM_DEG, SEAM_OFF_MM, SEAM_SAMPLES, SEAM_PLACES = 0.05, 0.05, 64, 12
# How a crossing of the cap's skins is told from two ridges with air between: the places looked at along the line to the
# other skin, close together at its two ends, where a thin crossed sliver may lie beside a sample; the directions of the
# rays, how many must settle the count (all alike), and the most negative readings looked into, deepest first.
PLACES = (0.01, 0.02, 0.1, 0.3, 0.5, 0.7, 0.9, 0.98, 0.99)
RAYS = ((0.13, 0.41, 0.9), (-0.37, 0.22, 0.9), (0.05, -0.6, 0.8), (0.7, 0.1, 0.7), (-0.2, -0.3, -0.93), (0.6, -0.3, -0.7),
        (-0.8, 0.2, 0.5))
RAYS_AGREE, MOST_CROSSINGS = 3, 300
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


def is_root(face, axis=(-1.0, 0.0, 0.0), origin=(0.0, 0.0, 0.0)):
    """Whether a face is the flat root: square to axis, through origin (the centre plane, unless the wing starts
    outboard of it)."""
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    from OCP.GeomAbs import GeomAbs_Plane

    surface = BRepAdaptor_Surface(face)
    if surface.GetType() != GeomAbs_Plane:
        return False
    plane = surface.Plane()
    normal, place = (np.array([v.X(), v.Y(), v.Z()]) for v in (plane.Axis().Direction(), plane.Location()))
    return abs(normal @ axis) > 1 - 1e-9 and abs((place - origin) @ axis) <= ROOT_MM


def is_flat(face):
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    from OCP.GeomAbs import GeomAbs_Plane

    return BRepAdaptor_Surface(face).GetType() == GeomAbs_Plane


def topology_of(shape, planned):
    """Whether a solid has its planned faces or is the same solid cut at every section, for the report, and what is wrong
    with it. planned.sections holds the written halves of each section, root first, as dense points from end to end."""
    from OCP.BRep import BRep_Tool
    from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_VERTEX
    from OCP.TopExp import TopExp
    from OCP.TopTools import TopTools_IndexedDataMapOfShapeListOfShape, TopTools_IndexedMapOfShape
    from OCP.TopoDS import TopoDS

    faces, vertices = TopTools_IndexedMapOfShape(), TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shape, TopAbs_FACE, faces)
    TopExp.MapShapes_s(shape, TopAbs_VERTEX, vertices)
    around = TopTools_IndexedDataMapOfShapeListOfShape()
    TopExp.MapShapesAndAncestors_s(shape, TopAbs_EDGE, TopAbs_FACE, around)
    edges = [(TopoDS.Edge_s(around.FindKey(i)), [TopoDS.Face_s(face) for face in around.FindFromIndex(i)])
             for i in range(1, around.Extent() + 1)]
    edges = [(edge, sides) for edge, sides in edges if not BRep_Tool.Degenerated_s(edge)]
    count = {"faces": faces.Extent(), "edges": len(edges), "vertices": vertices.Extent()}
    if count["faces"] == planned.faces:
        return {"is": "as planned", **count}, []
    sections = getattr(planned, "sections", None)
    cut = sections and swboundary.cut_body(planned.body, len(sections))
    if count != cut:
        wrong = f"{count['faces']} faces, not the planned {planned.faces}"
        if cut and count["faces"] == cut["faces"]:
            wrong += f", and not cut at its sections: {count}, not {cut}"
        elif cut:
            wrong += f" nor the {cut['faces']} of a body cut at every section"
        return {"is": "neither as planned nor cut at every section", **count}, [wrong]
    return seams_of(edges, sections, count)


def seams_of(edges, sections, count):
    """The report and faults of a solid with the counts of one cut at every section: each half of each section past the
    root has one seam along it, from end to end, and no seam is creased."""
    from scipy.spatial import cKDTree

    halves = {(n, half): (points, cKDTree(points)) for n, section in enumerate(sections) if n
              for half, points in section.items()}
    turns, worst = {}, (-1.0, None)
    for edge, sides in edges:
        if len(sides) != 2 or any(is_flat(face) for face in sides):
            continue
        points, normals = along_seam(edge, sides)
        for key, (written, tree) in halves.items():
            ends = [written[[0, -1]], written[[-1, 0]]]
            if tree.query(points)[0].max() <= SEAM_OFF_MM and min(
                    np.linalg.norm(points[[0, -1]] - end, axis=1).max() for end in ends) <= SEAM_OFF_MM:
                across, along = np.linalg.norm(np.cross(*normals), axis=1), (normals[0] * normals[1]).sum(axis=1)
                angle = np.degrees(np.arctan2(across, along))
                angle[~np.isfinite(angle)] = 180.0                     # a place without a normal is not smooth
                turns.setdefault(key, []).append(float(angle.max()))
                worst = max(worst, (float(angle.max()), points[angle.argmax()].round(3).tolist()), key=lambda w: w[0])
                break
    record = {"is": "cut at every section", **count, "seams": sum(map(len, turns.values())),
              "worst_seam_deg": worst[0] if worst[1] else None, "worst_seam_at": worst[1]}
    failures = []
    odd = [f"{half} half of section {n + 1}" for n, half in halves if len(turns.get((n, half), ())) != 1]
    if odd:
        failures.append(f"{count['faces']} faces, but not cut at its sections: not one seam along the {', '.join(odd[:4])}"
                        + (f" and {len(odd) - 4} more" if len(odd) > 4 else ""))
    if worst[0] > SEAM_DEG:
        creased = sum(angle > SEAM_DEG for found in turns.values() for angle in found)
        failures.append(f"a seam between two faces is creased: {worst[0]:.3f} deg at {worst[1]} ({creased} seams)")
    return record, failures


def along_seam(edge, sides):
    """Points along an edge, its two ends first and last, and the outward unit normals (2, n, 3) of the faces it joins."""
    from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Curve2d, BRepAdaptor_Surface
    from OCP.TopAbs import TopAbs_REVERSED
    from OCP.gp import gp_Pnt, gp_Vec

    curve = BRepAdaptor_Curve(edge)
    first, last = curve.FirstParameter(), curve.LastParameter()
    at = first + (last - first) * 0.5 * (1 - np.cos(np.linspace(0, np.pi, SEAM_SAMPLES)))
    knots = np.unique(np.concatenate([[first, last], *(knots_along(edge, face, first, last) for face in sides)]))
    within = knots[:-1, None] + np.diff(knots)[:, None] * np.arange(SEAM_PLACES) / SEAM_PLACES
    at = np.unique(np.concatenate([at, within.ravel(), [last]]))
    points = np.array([(p.X(), p.Y(), p.Z()) for p in (curve.Value(float(t)) for t in at)])
    normals = []
    for face in sides:
        surface, on = BRepAdaptor_Surface(face), BRepAdaptor_Curve2d(edge, face)
        out = -1.0 if face.Orientation() == TopAbs_REVERSED else 1.0
        rows = []
        for t in at:
            uv, p, a, b = on.Value(float(t)), gp_Pnt(), gp_Vec(), gp_Vec()
            surface.D1(uv.X(), uv.Y(), p, a, b)
            rows.append(np.cross([a.X(), a.Y(), a.Z()], [b.X(), b.Y(), b.Z()]))
        size = np.linalg.norm(rows, axis=1)
        normals.append(out * np.array(rows) / np.where(size > 1e-12, size, np.nan)[:, None])
    return points, np.array(normals)


def knots_along(edge, face, first, last):
    """Where along an edge a face's surface, or the edge's own curves, pass from one polynomial piece to the next."""
    from OCP.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Curve2d, BRepAdaptor_Surface
    from OCP.GeomAbs import GeomAbs_CN
    from OCP.TColStd import TColStd_Array1OfReal

    def breaks(count, fill):
        found = TColStd_Array1OfReal(1, count(GeomAbs_CN) + 1)
        fill(found, GeomAbs_CN)
        return np.array([found.Value(i) for i in range(1, found.Length() + 1)])

    surface, on, curve = BRepAdaptor_Surface(face), BRepAdaptor_Curve2d(edge, face), BRepAdaptor_Curve(edge)
    out = [breaks(own.NbIntervals, own.Intervals) for own in (on, curve)]
    dense = np.unique(np.concatenate([np.linspace(first, last, 2001), *out]))
    path = np.array([(uv.X(), uv.Y()) for uv in (on.Value(float(t)) for t in dense)])
    for side, knots in enumerate((breaks(surface.NbUIntervals, surface.UIntervals),
                                  breaks(surface.NbVIntervals, surface.VIntervals))):
        # where the seam's path passes each knot, straight between two dense places: a few parts in a stretch would do
        past = path[:, side, None] - knots
        row, knot = np.nonzero((past[:-1] < 0) != (past[1:] < 0))
        share = past[row, knot] / (past[row, knot] - past[row + 1, knot])
        out.append(dense[row] + share * (dense[row + 1] - dense[row]))
    found = np.concatenate(out)
    return found[(found >= first) & (found <= last)]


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
        self.size = float(np.linalg.norm(self.mesh[:, :, :3] - centres[:, None], axis=2).max()) + 1e-3

    def within(self, points):
        """A distance from each point that the face's mesh is within: to the nearest of the eight parts centred nearest."""
        near = self.centres.query(points, k=min(8, len(self.mesh)))[1].reshape(len(points), -1)
        rows = np.repeat(np.arange(len(points)), near.shape[1])
        foot = closest_on_triangles(points[rows], self.mesh[near.ravel(), :, :3])[0]
        return np.linalg.norm(points[rows] - foot, axis=1).reshape(near.shape).min(axis=1)

    def starts(self, points, reach):
        """Where to start the search for each point's nearest point on the face: the nearest point of each part of the
        mesh within reach of it, one to a MESH_MM cube, as point rows and uv."""
        # a part within reach of a point has its centre within reach + size of it; at the tip that is 50,000 parts a point
        counts = self.centres.query_ball_point(points, reach + self.size, return_length=True)
        block, out = np.cumsum(counts) // PARTS_AT_ONCE, [(np.empty(0, int), np.empty((0, 2)))]
        for b in np.unique(block[counts > 0]):
            here = np.flatnonzero((block == b) & (counts > 0))
            rows = np.repeat(here, counts[here])
            parts = np.concatenate(self.centres.query_ball_point(points[here], reach[here] + self.size)).astype(int)
            foot, weights = closest_on_triangles(points[rows], self.mesh[parts, :, :3])
            keep = np.linalg.norm(points[rows] - foot, axis=1) <= reach[rows]
            rows, foot = rows[keep], foot[keep]
            uv = (weights[keep][:, :, None] * self.mesh[parts[keep], :, 3:].astype(float)).sum(axis=1)
            first = np.unique(np.column_stack([rows, np.floor(foot / MESH_MM)]), axis=0, return_index=True)[1]
            out.append((rows[first], uv[first]))
        return tuple(np.concatenate(part) for part in zip(*out))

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

    outer knows the surroundings: outboard, the wing's own axis; height(points) above the plane heights run from, -inf
    where they mean nothing; wall(points), the distance to the outer skin and the region below the cap; cell(points) for
    the sampling."""

    def __init__(self, shape, planned, outer):
        from OCP.BRep import BRep_Tool
        from OCP.BRepCheck import BRepCheck_Analyzer
        from scipy.spatial import cKDTree

        self.planned, self.name, self.d = planned, planned.name, planned.d
        self.solids, faces = parts(shape, "solid"), parts(shape, "face")
        self.shape, self.failures = shape, []
        roots, flat = [f for f in faces if is_root(f, *root_of(outer))], [f for f in faces if is_flat(f)]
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
        self.record["topology"], wrong = topology_of(shape, planned)
        self.failures += wrong
        if len(roots) != 1 or len(flat) != 1:
            self.failures.append(f"{len(flat)} flat faces, {len(roots)} of them the root in its plane; only "
                                 "the root may be flat")
        self.edges, self.cuts = cKDTree(planned.edges), None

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

    def rounded(self, points):
        """How much thicker than the depth the wall may be at each point because the nose was rounded there."""
        band, extra = getattr(self.planned, "rounded", (0.0, 0.0))
        return np.where(self.edges.query(points)[0] <= band, extra, 0.0)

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
        if not len(points):
            return out, inside, cut
        reach = np.min([self.faces[n].within(points) for n in faces], axis=0) + START_MM
        for n in faces:
            rows, uv = self.faces[n].starts(points, reach)
            for i, (u, v) in zip(rows.tolist(), uv):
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

    def layers(self, points):
        """How many times over the solid holds each point: 0 in air, 1 in material, anything else where its skins have
        passed through each other. NaN unless RAYS_AGREE of the RAYS settle it (line_cuts) and all of those agree."""
        if self.cuts is None:
            self.cuts = Cuts(parts(self.shape, "face"), parts(self.shape, "edge"))
        out = np.full(len(points), np.nan)
        for i, point in enumerate(points):
            settled = (count for count in (self.cuts.layers(point, ray) for ray in RAYS) if count is not None)
            counts = list(itertools.islice(settled, RAYS_AGREE))
            if len(counts) == RAYS_AGREE and len(set(counts)) == 1:
                out[i] = counts[0]
        return out

    def toward_other_skin(self, points, owner, skin):
        """layers() at the PLACES along the line from each point to the nearest point of the other skin, (n, places)."""
        out = []
        for point, own in zip(points, owner):
            others = [n for n in range(len(self.faces)) if skin[n] >= 0 and skin[n] != skin[own]]
            foot = self.nearest_by_opencascade(point, [self.faces[n] for n in others])
            out.append(self.layers(point + np.array(PLACES)[:, None] * (foot - point)))
        return np.array(out).reshape(-1, len(PLACES))

    def nearest_by_opencascade(self, point, faces):
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
        from OCP.BRepExtrema import BRepExtrema_DistShapeShape
        from OCP.gp import gp_Pnt

        found = min((BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(gp_Pnt(*map(float, point))).Vertex(), face.shape)
                     for face in faces), key=lambda found: found.Value()).PointOnShape2(1)
        return np.array([found.X(), found.Y(), found.Z()])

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


def root_of(outer):
    """The root plane's axis, pointing outboard, and a point on it: the outer wing's first section where outer knows it,
    else the centre plane."""
    return getattr(outer, "root", (np.asarray(outer.outboard, float), np.zeros(3)))


def check_body(shape, planned, outer):
    """Read one body and judge it; returns it with its record, failures and samples."""
    body = Body(shape, planned, outer)
    points = body.points
    wall, region = outer.wall(points)
    wall = wall - body.d
    body.region, capped = body.regions(outer, points, region), body.in_cap(outer, points)
    body.record["wall_minus_depth"] = spread(wall, body.region, points)
    limit = WALL_MM + FOLLOW_MM
    over = ~capped & (wall > limit + body.rounded(points))
    for wrong, text in ((wall < -limit, "wall under the depth"), (over, "wall over the depth below the cap")):
        if wrong.any():
            body.failures.append(worst_of(wall, wrong, points, text))
    tip = float(outer.height(planned.tip[None])[0])
    axis, origin = root_of(outer)
    top, root = float(outer.height(body.near).max()) - tip, -float(((body.near - origin) @ axis).min())
    body.record["ends"] = {"top_past_planned_tip_mm": top, "root_past_its_plane_mm": root}
    if abs(top) > END_MM or abs(root) > END_MM:
        body.failures.append(f"the ends miss their plan: top {top:+.3f} mm, root {root:+.3f} mm")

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
                apart = body.apart(cap, owner, skin)
                crossed = crossed_skins(body, cap, owner, skin, apart)
                thin_skins(body, cap, apart, crossed, thick[skin[owner], rows], heights(cap)[1])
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


def crossed_skins(body, points, owner, skin, apart):
    """Which points lie where the cap's skins have crossed. A negative reading alone does not say: across a groove between
    two ridges it is negative too, but there every place on the way is in air. Any other counts as crossed, one that is not
    settled too. The ridges go in the report."""
    crossed, negative = apart < 0, np.flatnonzero(apart < 0)
    looked = negative[np.argsort(apart[negative], kind="stable")][:MOST_CROSSINGS]
    layers = body.toward_other_skin(points[looked], owner[looked], skin)
    ridge = (layers == 0).all(axis=1)
    crossed[looked[ridge]] = False
    ridges, found = looked[ridge], {}
    for row in layers[ridge].astype(int).tolist():
        found[str(row)] = found.get(str(row), 0) + 1
    body.record["facing_ridges"] = {
        "points": len(ridges), "largest_reading_mm": float(-apart[ridges[0]]) if len(ridges) else None,
        "largest_at": points[ridges[0]].round(3).tolist() if len(ridges) else None,
        "in_material_at_places": found, "negative_readings": len(negative), "looked_into": len(looked),
        "not_settled": int(np.isnan(layers).any(axis=1).sum())}
    return crossed


def thin_skins(body, points, apart, crossed, intended, names):
    """Judge how far apart the cap's two skins are against the intended thickness there. Where that is under
    THIN_FROM_MM, close to the shared edges and the tip, a share of it means little, so only a crossing is judged. A
    reading across a groove (crossed_skins) is no thickness: how deep a groove may be is for the cap's shape to limit."""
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
    for wrong, text in ((crossed, "the cap's skins cross"),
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


# ---------------------------------------------------------------- the wing and its bundles
class Surroundings:
    """What lies round an inner body: the outer wing (row_skin.OuterWing), and heights square to its cap's start plane."""

    def __init__(self, wing, base):
        from scipy.spatial import cKDTree

        self.wing, self.base, self.outboard = wing, base, wing.outer.outboard
        first = wing.planes[0]
        self.root = (-first.n if first.n @ self.outboard < 0 else first.n, first.origin)
        points = wing.outer.points[:, ::4]
        self.stations, self.near = np.repeat(np.arange(len(points)), points.shape[1]), cKDTree(points.reshape(-1, 3))
        self.first = int(wing.position_of(base)) - 1                 # heights mean nothing inboard of this station
        self.kinds = np.array(["outer cap" if kind == "cap" else kind for kind in wing.outer.kinds], dtype=object)

    def station(self, points):
        return self.stations[self.near.query(np.asarray(points, float))[1]]

    def height(self, points):
        points = np.asarray(points, float)
        return np.where(self.station(points) >= self.first, (points - self.base.origin) @ -self.base.n, -np.inf)

    def cell(self, points):
        return np.where(self.kinds[self.station(points)] == "wing", CELLS_MM["wing"], CELLS_MM["winglet"])

    def wall(self, points):
        found = [self.wing.skin.distance(points[i:i + 20000]) for i in range(0, len(points), 20000)]
        sigma = np.concatenate([f["params"] for f in found])[:, 1]
        return np.concatenate([f["distance"] for f in found]), \
            self.kinds[np.clip(np.ceil(sigma - 1e-9).astype(int), 0, len(self.kinds) - 1)]


class IntendedCap:
    """The cap a bundle was made for, as two skins of its own, upper and lower: true offset sections at CAP_ROWS heights
    between the start plane and the tip, shrunk by the closing rule, and two a little below the start so that points at
    the seam have their nearest point on it. It owes nothing to the written curves. Against fresh points of the rule it is
    right to 0.00001 mm, and at the very tip, where it ends, to half its thickness there, 0.0003 mm on S3F."""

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
    def from_cap(cls, made):
        """From the body's closing.Cap."""
        keys = [(side, f) for side in ("upper", "lower") for f in cls.FRACTIONS]
        rows = []
        for below in (1.0, 0.5):
            found, frame = inner._lens_points(made.depth.section(*made.plane(-below)), {key: key for key in keys})
            rows.append({**found, "le": frame["nose"], "te": frame["P"][0]})
        # one more row a tenth as far from the tip: a cap as thick as the flared wing's is still 0.07 mm thick at TIP
        levels = np.r_[np.linspace(1.0, cls.TIP, cls.CAP_ROWS), 0.1 * cls.TIP]
        rows += [made.guide_rows(float(s), [*keys, "le", "te"]) for s in levels]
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


def read_checks(document, count):
    """A bundle's check points, refused (ValueError) unless they make sense and are as many as its report says."""
    checks = np.array(document["points"], float)
    if checks.ndim != 2 or checks.shape[1] != 3 or len(checks) != count or not len(checks):
        raise ValueError(f"{CHECK_POINTS} holds no list of the {count} points its bundle wrote")
    if not np.isfinite(checks).all() or len(np.unique(checks, axis=0)) != len(checks):
        raise ValueError(f"{CHECK_POINTS} repeats points or holds some that are not numbers")
    return checks


def read_set(folder):
    """A set's manifest and its outer wing, refused (ValueError) unless the outer file is the one the set was made from."""
    manifest = json.loads((folder / PARENT).read_bytes())
    if manifest.get("format") != PARENT_FORMAT or manifest.get("version") != 1 or manifest.get("units") != "mm":
        raise ValueError(f"{folder / PARENT} is not a version 1 set of inner bodies")
    outer = parse_outer_sections((folder / OUTER_COPY).read_bytes(), root_anywhere=True)
    if outer.sha256 != manifest["outer"]["sha256"]:
        raise ValueError(f"{OUTER_COPY} is not the file the set was made from")
    return manifest, OuterWing(outer)


def read_bundle(folder, name, manifest, wing):
    """What a bundle of the set planned. Refused (ValueError) unless swboundary accepts it, which checks every hash, the
    inventory and that its report passes; unless it is the one the set's manifest names; and unless its cap, made afresh on
    the wing, starts and closes where its report says."""
    entry = next((body for body in manifest["bodies"] if body["folder"] == name), None)
    if entry is None:
        raise ValueError(f"{name} is not a body of the set: {[body['folder'] for body in manifest['bodies']]}")
    plan, digest, curves, documents = swboundary._load_bundle((folder / name).resolve(), with_documents=True)
    if digest != entry["manifest_sha256"]:
        raise ValueError(f"{name} is not the bundle its set was made with")
    report = documents[swboundary.OFFSET_REPORT]
    d, cap, rounding = float(report["inward_offset_mm"]), report["cap"], report["nose_rounding"]
    differ = [text for text, wrong in (
        (f"depth {d:g} against {entry['depth_mm']:g} mm", d != entry["depth_mm"]),
        (f"made from another outer file ({report.get('outer_sections_sha256')})",
         report.get("outer_sections_sha256") != wing.outer.sha256),
        (f"named {report['name']}, not {bodies.stem_of(d)}", report["name"] != bodies.stem_of(d)),
        (f"its cap closes at {cap['closes_at_chord']:g} of the chord", cap["closes_at_chord"] != closing.CLOSE_AT),
    ) if wrong]
    made = cap_of(wing, d, cap, rounding and rounding["radius_mm"])
    for text, told, found in (("starts", cap["start_mm"], made.base.origin), ("closes", cap["tip_mm"], made.tip),
                              ("ends", plan["tip"], made.tip)):
        if not np.linalg.norm(np.array(told, float) - found) <= TIP_MM:
            differ.append(f"its cap {text} at {told}, made afresh at {found.round(6).tolist()}")
    if differ:
        raise ValueError(f"{name} does not match its set: " + "; ".join(differ))
    checks = read_checks(documents[CHECK_POINTS], report["check_points"])
    written = lambda name: inner._dense(inner._rows(curves[plan["files"][name]]), 64)  # noqa: E731
    edges = [written(f"{report['name']}_{end}") for end in ("le", "te")]
    sections = [dict(zip(("upper", "lower"), map(written, join["curves"]))) for join in plan["joins"]]
    planned = SimpleNamespace(name=name, d=d, start=0.0, reach=made.reach, tip=made.tip, base=made.base,
                              faces=plan["expected_body"]["faces"], body=plan["expected_body"], sections=sections,
                              edges=np.vstack(edges), checks=checks,
                              off_cap=IntendedCap.from_cap(made).off, bundle={"manifest_sha256": digest})
    if rounding:
        extra = [found["extra_wall_mm"] for region, found in rounding["by_region"].items() if region != "closing cap"]
        planned.rounded = (3 * rounding["radius_mm"], max(extra, default=0.0))
    return planned


class PairSurroundings:
    """Heights for a pair: above the lower of the two bodies' start planes, which a pair shares."""

    def __init__(self, first, second):
        self.both = first, second

    def height(self, points):
        return np.maximum(*(outer.height(points) for outer in self.both))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("set", type=Path, help="the folder inner_bundle wrote")
    parser.add_argument("bodies", nargs="+", metavar="NAME=STEP")
    parser.add_argument("--pair", nargs=2, action="append", metavar="NAME", help="default: the set's own pairs")
    parser.add_argument("--out", type=Path, help="write the full report here as JSON")
    args = parser.parse_args(argv)
    named = dict(item.split("=", 1) for item in args.bodies if "=" in item)
    if len(named) != len(args.bodies) or any(n not in named for pair in args.pair or () for n in pair):
        parser.error("bodies are NAME=STEP, each name once, and a pair names two of them")
    manifest, wing = read_set(args.set)
    planned = {name: read_bundle(args.set, name, manifest, wing) for name in named}
    asked = args.pair
    if asked is None:
        asked = [[bodies.stem_of(d) for d in pair["depths_mm"]] for pair in manifest["pairs"]]
        asked = [pair for pair in asked if set(pair) <= set(named)]
    found, outers = {}, {name: Surroundings(wing, plan.base) for name, plan in planned.items()}
    for name, step in named.items():
        body = found[name] = check_body(read_step(step), planned[name], outers[name])
        body.record = {"step": Path(step).name, "step_sha256": sha256(Path(step).read_bytes()).hexdigest(),
                       "bundle": planned[name].bundle, **body.record,
                       "failures": body.failures, "passes": not body.failures}
        print(json.dumps({name: body.record}, indent=1), flush=True)
    pairs = [check_pair(found[a], found[b], PairSurroundings(outers[a], outers[b])) for a, b in asked]
    for pair in pairs:
        print(json.dumps(pair, indent=1), flush=True)
    limits = {"wall_mm": WALL_MM + FOLLOW_MM, "gap_mm": GAP_MM, "cap_gap_mm": CAP_GAP_MM, "shape_mm": SHAPE_MM,
              f"shape_in_the_last_{CREST_HEIGHT_MM:g}_mm_mm": CREST_SHAPE_MM, "skins_apart_share": THIN_FRACTION,
              "skins_apart_from_intended_mm": THIN_FROM_MM, "tolerance_mm": TOLERANCE_MM, "seam_deg": SEAM_DEG}
    sources = {leaf: sha256((HERE / leaf).read_bytes().replace(b"\r\n", b"\n")).hexdigest() for leaf in SOURCES}
    report = {"sources_sha256": {"of": "each file with CRLF read as LF, the bytes git stores", **sources},
              "outer_sections_sha256": wing.outer.sha256, "limits": limits, "cells_mm": CELLS_MM,
              "bodies": {name: body.record for name, body in found.items()}, "pairs": pairs}
    if args.out:
        args.out.write_text(json.dumps(report, indent=1) + "\n")
    passes = all(body.record["passes"] for body in found.values()) and all(pair["passes"] for pair in pairs)
    print("PASS" if passes else "FAIL")
    return 0 if passes else 1


if __name__ == "__main__":
    raise SystemExit(main())
