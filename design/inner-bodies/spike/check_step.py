"""Check inner bodies built in SolidWorks, from their STEP files: the shape, the wall to S3F's outer skin, and the joint gap
between two bodies of a pair. Runs in WSL and never talks to SolidWorks.

    python design/inner-bodies/spike/check_step.py <FW-v1 repo> --bundles <folder of bundles> \\
        in250c=<STEP> in265c=<STEP> [--pair in250c in265c] [--out <report.json>]

Each body is named after its bundle, which is refused unless its hashes match and its report says it passes. Depth, cap,
tip and the planned faces come from it. The outer skin is the surface the bundle was generated from (build_spike.Wing,
through the stations of the S3F SolidWorks master), not a second STEP. Needs numpy, scipy and cadquery-ocp. Run it with a
memory limit, as for build_spike.py.

A body passes when
- it is one valid solid with the planned number of faces, exactly one of them flat: the root, at x = 0;
- its top is at the planned tip within END_MM;
- the wall is nowhere under the depth by more than WALL_MM + FOLLOW_MM, nor over it by more below the cap. WALL_MM is what
  the written curves are held to, FOLLOW_MM what SolidWorks may add in following them;
- every check point of the bundle lies on it within CHECK_MM, or CREST_CHECK_MM in the last CREST_CHECK_HEIGHT_MM under
  the tip, where no section holds the skin. In the cap the wall has no upper limit, so this is what bounds its shape.
A pair passes when the deeper body's skin lies inside the shallower's, the gap within GAP_MM of the depths' difference
below the caps, and in the caps at least that difference less CAP_GAP_MM.

How it samples: every face but the root is triangulated and the triangles split until none is longer than 0.7 of a cell;
one point is then kept in each cell of CELLS_MM and put on the face itself. The report gives the furthest any of the skin
lies from a kept point. A defect smaller than that can go unseen unless it changes the faces. The pair check uses every
kept point.

How it reads the gap: from each point a search on every face of the other body, started at its nearest samples. A search
that stops short reads the gap too LARGE, which could hide a contact, so the lowest readings and a random hundred are
read again by OpenCascade and the pair fails if the search is more than SEARCH_MM above it. Inside or outside is told by
the face's normal where the nearest point is inside a face, and by a solid classifier where it is on an edge. Where
the search lands on a part of the surface that was cut away from the face, OpenCascade's distance is used instead.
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
sys.path.insert(0, str(HERE))

import build_spike  # noqa: E402
from build_spike import inner, swboundary  # noqa: E402

WALL_MM, FOLLOW_MM = 0.005, 0.001
GAP_MM = 0.010                # the two bodies' own WALL_MM each
CAP_GAP_MM = 0.001
CHECK_MM, CREST_CHECK_MM, CREST_CHECK_HEIGHT_MM = 0.020, 0.150, 2.0
END_MM = 0.05
ROOT_MM = 1e-3                # the root face lies at x = 0 within this
SEARCH_MM = 0.001
CREST_MM = 1.0                # the crest region: the cap's last millimetre of height
EDGE_BAND_MM = 1.0            # this close to the nose or tail line the "edge" cells apply
CELLS_MM = {"wing": 2.5, "winglet": 1.5, "edge": 0.5, "cap": 0.2, "crest": 0.1}
MESH_MM, MESH_RAD = 0.02, 0.1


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
    from OCP.TopAbs import TopAbs_FACE, TopAbs_SOLID
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS

    wanted, cast = {"solid": (TopAbs_SOLID, TopoDS.Solid_s), "face": (TopAbs_FACE, TopoDS.Face_s)}[kind]
    found, walk = [], TopExp_Explorer(shape, wanted)
    while walk.More():
        found.append(cast(walk.Current()))
        walk.Next()
    return found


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
        mesh = BRep_Tool.Triangulation_s(face, TopLoc_Location())
        if mesh is None or not mesh.HasUVNodes():
            raise ValueError("A face could not be triangulated")
        count = range(1, mesh.NbNodes() + 1)
        nodes = np.array([(q.X(), q.Y(), q.Z(), p.X(), p.Y()) for q, p in ((mesh.Node(i), mesh.UVNode(i)) for i in count)])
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
    """A solid, what its bundle planned for it (name, d, start, reach, tip, faces, edges, checks) and its readings.

    outer knows the surroundings: height(points) above the plane heights run from, -inf where they mean nothing;
    region(points) below the cap and the distance to the outer skin; cell(points) for the sampling."""

    def __init__(self, shape, planned, outer):
        from OCP.BRepCheck import BRepCheck_Analyzer
        from scipy.spatial import cKDTree

        self.planned, self.name, self.d = planned, planned.name, planned.d
        self.solids, faces = parts(shape, "solid"), parts(shape, "face")
        self.shape, self.failures = shape, []
        roots, flat = [f for f in faces if is_root(f)], [f for f in faces if is_flat(f)]
        valid = bool(BRepCheck_Analyzer(shape).IsValid())
        self.record = {"depth_mm": self.d, "solids": len(self.solids), "valid": valid, "faces": len(faces),
                       "planned_faces": planned.faces, "flat_faces": len(flat), "root_faces": len(roots)}
        if len(self.solids) != 1:
            self.failures.append(f"{len(self.solids)} solids, not 1")
        if not valid:
            self.failures.append("OpenCascade finds the shape invalid")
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
        self.record["sampling"] = {"points": len(self.points), "furthest_skin_from_a_point_mm_by_cell": spacing}

    def in_cap(self, outer, points):
        return outer.height(points) > self.planned.start

    def regions(self, outer, points, region):
        h = outer.height(points) - self.planned.start
        region = np.where(h > 0, "cap", np.asarray(region, dtype=object))
        return np.where(h > self.planned.reach - CREST_MM, "crest", region)

    def gap(self, points):
        """Each point's distance to this body's skin, positive when the point is inside the body."""
        from OCP.BRepClass3d import BRepClass3d_SolidClassifier
        from OCP.TopAbs import TopAbs_OUT
        from OCP.gp import gp_Pnt

        out, inside = np.full(len(points), np.inf), np.zeros(len(points), dtype=object)
        cut = np.zeros(len(points), bool)
        near = [face.tree.query(points, k=min(4, len(face.near))) for face in self.faces]
        for i, point in enumerate(points):
            order = sorted(range(len(self.faces)), key=lambda n: near[n][0][i, 0])
            for n in order:
                # a sample stands within a cell of every place on its face
                if near[n][0][i, 0] > out[i] + 2 * max(CELLS_MM.values()):
                    continue
                for seed in dict.fromkeys(near[n][1][i, [0, 1, -1]].tolist()):
                    dist, side, gone = self.faces[n].foot(point, *self.faces[n].uv[seed])
                    if dist < out[i]:
                        out[i], inside[i], cut[i] = dist, side, gone
        if cut.any():
            # the surface goes on where the face does not: only the face counts
            out[cut], inside[cut] = self.distance_by_opencascade(np.asarray(points)[cut]), None
        classifier = BRepClass3d_SolidClassifier(self.solids[0])
        for i in [i for i, side in enumerate(inside) if side is None]:
            classifier.Perform(gp_Pnt(*map(float, points[i])), 1e-7)
            inside[i] = classifier.State() != TopAbs_OUT          # on the root face is inside the skin
        return np.where(inside.astype(bool), out, -out)

    def distance_by_opencascade(self, points):
        from OCP.BRep import BRep_Builder
        from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
        from OCP.BRepExtrema import BRepExtrema_DistShapeShape
        from OCP.TopoDS import TopoDS_Compound
        from OCP.gp import gp_Pnt

        builder, skin = BRep_Builder(), TopoDS_Compound()
        builder.MakeCompound(skin)
        for face in self.faces:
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
    if not len(planned.checks):
        body.failures.append("no check points to read the body's shape at")
        return body
    off = np.abs(body.gap(planned.checks))
    crest = outer.height(planned.checks) > tip - CREST_CHECK_HEIGHT_MM
    names = np.where(crest, f"last {CREST_CHECK_HEIGHT_MM:g} mm", np.where(body.in_cap(outer, planned.checks), "cap", "below the cap"))
    body.record["check_points_off_the_body"] = {k: {"points": v["points"], "max_mm": v["max_mm"], "max_at": v["max_at"]}
                                                for k, v in spread(off, names, planned.checks).items()}
    wrong = off > np.where(crest, CREST_CHECK_MM, CHECK_MM)
    if wrong.any():
        body.failures.append(worst_of(off, wrong, planned.checks, "check points off the body"))
    return body


def check_pair(first, second, outer):
    shallow, deep = sorted((first, second), key=lambda b: b.d)
    clearance = deep.d - shallow.d
    points = deep.points
    capped = outer.height(points) > min(shallow.planned.start, deep.planned.start)
    names = np.where(capped & ~np.isin(deep.region, ("cap", "crest")), "cap", deep.region)
    gap = shallow.gap(points)
    lowest = np.argsort(gap)[:100]
    again = np.union1d(lowest, np.random.default_rng(0).choice(len(points), min(100, len(points)), replace=False))
    over = np.abs(gap[again]) - shallow.distance_by_opencascade(points[again])
    record = {"shallow": shallow.name, "deep": deep.name, "clearance_mm": clearance, "points": len(points),
              "gap": spread(gap, names, points), "search_over_opencascade_mm": float(over.max())}
    off, failures = gap - clearance, []
    for wrong, text in ((~capped & (np.abs(off) > GAP_MM), f"gap off {clearance:.2f} mm below the caps"),
                        (capped & (off < -CAP_GAP_MM), f"gap under {clearance:.2f} mm in the caps")):
        if wrong.any():
            failures.append(worst_of(off, wrong, points, text))
    if (gap <= 0).any():
        failures.append(f"the deeper body touches or leaves the shallower: {gap.min():.4f} mm at "
                        f"{points[gap.argmin()].round(2).tolist()} ({int((gap <= 0).sum())} points)")
    if over.max() > SEARCH_MM:
        failures.append(f"the gap search read {over.max():.4f} mm more than OpenCascade")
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


def read_bundle(bundles, name, wing):
    """What a bundle planned. Refused (ValueError) unless swboundary accepts it, which checks every hash, the inventory
    and that its report passes, and unless it was made from the same FW-v1 files as the outer skin here."""
    folder = bundles / name
    (plan, _, curves), _ = swboundary.load_pair(folder.resolve(), None)
    report = json.loads((folder / "tip-report.json").read_bytes())
    sources = report["source"]["fw_v1_sha256"]
    if any(sources.get(path) != digest for path, digest in wing.sources.items()):
        raise ValueError(f"{name} was generated from other FW-v1 files than these")
    checks = np.array(json.loads((bundles / f"{name}-checks.json").read_bytes()), float)
    if len(checks) != report["check_points"]["count"]:
        raise ValueError(f"{name}-checks.json holds {len(checks)} points, its bundle wrote {report['check_points']['count']}")
    edges = [inner._dense(inner._rows(curves[plan["files"][f"{report['name']}_{end}"]]), 64) for end in ("le", "te")]
    cap = report["cap"]
    return SimpleNamespace(name=name, d=float(report["depth_mm"]), start=cap["start_height_mm"], reach=cap["reach_mm"],
                           tip=np.array(cap["tip_mm"]), faces=plan["expected_body"]["faces"], edges=np.vstack(edges),
                           checks=checks)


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
    wing = build_spike.Wing(args.repo.resolve(), json.loads((HERE / "spike.json").read_text()))
    outer, planned = S3F(wing), {name: read_bundle(args.bundles, name, wing) for name in named}
    bodies = {}
    for name, step in named.items():
        body = bodies[name] = check_body(read_step(step), planned[name], outer)
        body.record = {"step": Path(step).name, "step_sha256": sha256(Path(step).read_bytes()).hexdigest(), **body.record,
                       "failures": body.failures, "passes": not body.failures}
        print(json.dumps({name: body.record}, indent=1), flush=True)
    pairs = [check_pair(*(bodies[name] for name in pair), outer) for pair in args.pair]
    for pair in pairs:
        print(json.dumps(pair, indent=1), flush=True)
    limits = {"wall_mm": WALL_MM + FOLLOW_MM, "gap_mm": GAP_MM, "cap_gap_mm": CAP_GAP_MM, "check_points_mm": CHECK_MM,
              "check_points_at_the_crest_mm": CREST_CHECK_MM}
    report = {"limits": limits, "cells_mm": CELLS_MM, "bodies": {name: b.record for name, b in bodies.items()}, "pairs": pairs}
    if args.out:
        args.out.write_text(json.dumps(report, indent=1) + "\n")
    passes = all(b.record["passes"] for b in bodies.values()) and all(p["passes"] for p in pairs)
    print("PASS" if passes else "FAIL")
    return 0 if passes else 1


if __name__ == "__main__":
    raise SystemExit(main())
