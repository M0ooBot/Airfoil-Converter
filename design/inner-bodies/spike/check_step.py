"""Check inner bodies built in SolidWorks, from their STEP files: one solid each, the wall to S3F's outer skin, and the
joint gap between two bodies of a pair. Runs in WSL and never talks to SolidWorks.

    python design/inner-bodies/spike/check_step.py <FW-v1 repo> --bundles <folder of bundles> \\
        in150b=<in150b.STEP> in165b=<in165b.STEP> [--pair in150b in165b] [--out <report.json>]

Each body is named after its bundle; depth, cap and tip come from the bundle's own report. The outer skin is the surface
the bundle was generated from (build_spike.Wing), so the wall is read against S3F itself, not against a second STEP.
Needs numpy, scipy and cadquery-ocp. Run it with a memory limit, as for build_spike.py.

How it measures: every face is triangulated and points are put all over the triangles, on the face itself (evaluated from
its own surface), then thinned to about one per cell: 2 mm on the wing, 1 mm on the winglet and along the nose and tail,
0.2 mm in the cap, 0.1 mm at the crest. The wall is each point's distance to the outer skin. The gap is each point of the
deeper body against the shallower body's faces, by a search from the nearest points of every face; a search that stops
short reads a gap too large, never too small.

Limits (LIMIT_MM is 0.012, what the outer cap's STEP is held to):
- one valid solid, its root at x = 0 and its top at the planned tip;
- wall at least d - LIMIT_MM everywhere, and at most d + LIMIT_MM below the cap away from the nose and tail lines;
- gap within GAP_LIMIT_MM (0.010) of the two depths' difference below the caps (near nose and tail only the lower limit holds),
  and in the caps more than zero, with the deeper body inside.
The bundle's check points are read against the body too and reported, without a limit: past the last cap section only
the guides shape the skin.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from hashlib import sha256
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import build_spike  # noqa: E402
from build_spike import inner, offset  # noqa: E402

LIMIT_MM = 0.012
GAP_LIMIT_MM = 0.010          # the two bodies' own 0.005 mm wall limits allow this much
ZONE_MM = 0.25                # this close to the nose or tail line, or to a crease inside a skin, counts as "at" it
CREST_MM = 1.0                # the crest is the cap's last millimetre of height
END_MM = 0.05                 # how far the root and the top may miss their plan
SPACING_MM, CAP_SPACING_MM = 1.5, 0.3     # triangles are filled with points this far apart
MESH_MM, MESH_RAD = 0.02, 0.1
CELLS_MM = {"wing": 2.0, "winglet": 1.0, "cap": 0.2, "crest": 0.1}
MAX_GAP_POINTS = 20000         # of each, below the caps and in them


# ---------------------------------------------------------------- reading the STEP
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


class Face:
    """One skin face: its surface, parameter bounds, and which way its normal points out of the solid."""

    def __init__(self, face, in_cap):
        from OCP.BRep import BRep_Tool
        from OCP.BRepAdaptor import BRepAdaptor_Surface
        from OCP.BRepMesh import BRepMesh_IncrementalMesh
        from OCP.BRepTools import BRepTools
        from OCP.TopAbs import TopAbs_REVERSED
        from OCP.TopLoc import TopLoc_Location

        self.surface = BRepAdaptor_Surface(face)
        self.bounds = BRepTools.UVBounds_s(face)
        self.out = -1.0 if face.Orientation() == TopAbs_REVERSED else 1.0
        BRepMesh_IncrementalMesh(face, MESH_MM, False, MESH_RAD, True)
        mesh = BRep_Tool.Triangulation_s(face, TopLoc_Location())
        if mesh is None or not mesh.HasUVNodes():
            raise ValueError("A face could not be triangulated")
        uv = np.array([(p.X(), p.Y()) for p in (mesh.UVNode(i) for i in range(1, mesh.NbNodes() + 1))])
        nodes = np.array([(p.X(), p.Y(), p.Z()) for p in (mesh.Node(i) for i in range(1, mesh.NbNodes() + 1))])
        corners = np.array([mesh.Triangle(i).Get() for i in range(1, mesh.NbTriangles() + 1)]) - 1
        longest = np.max([np.linalg.norm(nodes[corners[:, a]] - nodes[corners[:, b]], axis=1)
                          for a, b in ((0, 1), (1, 2), (2, 0))], axis=0)
        spacing = np.where(in_cap(nodes[corners].mean(axis=1)), CAP_SPACING_MM, SPACING_MM)
        sides = np.minimum(np.ceil(longest / spacing), 80)
        spread = [uv]
        for n in range(1, 81):                  # n steps along each side of the triangle
            rows = corners[sides == n]
            if len(rows):
                i, j = np.array([(a, b) for a in range(n) for b in range(n - a)]).T
                w = np.column_stack([i + 1 / 3, j + 1 / 3]) / n
                w = np.column_stack([1 - w.sum(1), w])
                spread.append(np.einsum("pk,rkc->rpc", w, uv[rows]).reshape(-1, 2))
        self.uv = np.vstack(spread)
        self.points = np.array([self.at(u, v) for u, v in self.uv])

    def at(self, u, v):
        p = self.surface.Value(float(u), float(v))
        return p.X(), p.Y(), p.Z()

    def jet(self, u, v):
        from OCP.gp import gp_Pnt, gp_Vec

        p, vectors = gp_Pnt(), [gp_Vec() for _ in range(5)]
        self.surface.D2(u, v, p, *vectors)
        return [np.array([q.X(), q.Y(), q.Z()]) for q in (p, *vectors)]

    def foot(self, point, u, v, iterations=40):
        """The nearest point of the surface reached from (u, v): its distance, and how far point stands out of the body
        there (negative inside). Newton on half the squared distance; at a bound the search goes on along it."""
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
        return float(np.linalg.norm(r)), float(-r @ (np.cross(a, b) * self.out))


class Body:
    def __init__(self, name, step, bundles, wing):
        from OCP.BRepAdaptor import BRepAdaptor_Surface
        from OCP.BRepCheck import BRepCheck_Analyzer
        from OCP.GeomAbs import GeomAbs_Plane
        from scipy.spatial import cKDTree

        bundle = bundles / name
        self.name, self.report = name, json.loads((bundle / "tip-report.json").read_bytes())
        plan = json.loads((bundle / "boundary-plan.json").read_bytes())
        stem = self.report["name"]
        self.d, self.cap = float(self.report["depth_mm"]), self.report["cap"]
        self.lines = cKDTree(np.vstack(
            [inner._dense(inner._rows((bundle / plan["files"][f"{stem}_{end}"]).read_bytes()), 64) for end in ("le", "te")]
            + corner_line(json.loads((bundle / "stations.json").read_bytes())["stations"])))
        checks = bundles / f"{name}-checks.json"
        self.checks = np.array(json.loads(checks.read_bytes())) if checks.exists() else np.zeros((0, 3))
        shape = read_step(step)
        solids = parts(shape, "solid")
        self.record = {"step": str(step), "step_sha256": sha256(Path(step).read_bytes()).hexdigest(), "depth_mm": self.d,
                       "solids": len(solids), "valid": bool(BRepCheck_Analyzer(shape).IsValid()),
                       "faces": len(parts(shape, "face"))}
        self.failures = []
        if len(solids) != 1:
            self.failures.append(f"{len(solids)} solids, not 1")
        if not self.record["valid"]:
            self.failures.append("OpenCascade finds the shape invalid")
        # the flat root face is left out: it is the cut at the centreline, not skin
        self.faces = [Face(f, lambda p: on_winglet(wing, p) & (heights(wing, p) > self.cap["start_height_mm"]))
                      for f in parts(shape, "face") if BRepAdaptor_Surface(f).GetType() != GeomAbs_Plane]
        self.points = np.vstack([f.points for f in self.faces])
        self.trees = [cKDTree(f.points) for f in self.faces]

    def at_line(self, points):
        return self.lines.query(points)[0] <= ZONE_MM

    def gap(self, points):
        """Each point's distance to this body's skin, positive when the point is inside the body."""
        out = np.full(len(points), np.inf)
        sign = np.ones(len(points))
        near = [tree.query(points, k=4) for tree in self.trees]
        for i, point in enumerate(points):
            for face, (distance, index) in zip(self.faces, near):
                if distance[i, 0] > out[i] + 2 * SPACING_MM:
                    continue
                for seed in index[i, [0, 1, 3]]:
                    dist, outward = face.foot(point, *face.uv[seed])
                    if dist < out[i]:
                        out[i], sign[i] = dist, 1.0 if outward <= 0 else -1.0
        return out * sign


def corner_line(stations):
    """Creases that run inside one skin, beside the nose line: the corner of each section that has one, joined up."""
    found = [(s["section"], [c["xyz"] for c in s["nose_corners"]]) for s in stations]
    lines = []
    for (n, a), (m, b) in zip(found[:-1], found[1:]):
        if len(a) == len(b) == 1 and m == n + 1:
            lines.append(np.linspace(a[0], b[0], 200))
    return lines


# ---------------------------------------------------------------- the readings
def heights(wing, points):
    return (np.asarray(points) - wing.origin) @ wing.up


def on_winglet(wing, points):
    """Out where heights square to the winglet's planes mean something: the straight winglet and the cap."""
    return -np.asarray(points)[:, 0] > 600.0


def regions(wing, body, points, sigma):
    """Region of each point: by the outer station its wall is read at below the cap, by height in the cap."""
    h = heights(wing, points) - body.cap["start_height_mm"]
    names = np.full(len(points), "winglet", dtype=object)
    names[sigma <= wing.last] = "bend"
    names[sigma <= wing.names.index("fin_s020")] = "wing to fin"
    names[sigma <= wing.names.index("wing_s101")] = "panel"
    names[-points[:, 0] <= 75.0] = "centre"
    names[on_winglet(wing, points) & (h > 0)] = "cap"
    names[on_winglet(wing, points) & (h > body.cap["reach_mm"] - CREST_MM)] = "crest"
    return names


def spread(values, names, points):
    out = {}
    for name in ("centre", "panel", "wing to fin", "bend", "winglet", "cap", "crest"):
        rows = np.flatnonzero(names == name)
        if len(rows):
            lo, hi = rows[values[rows].argmin()], rows[values[rows].argmax()]
            out[name] = {"points": len(rows), "min_mm": float(values[lo]), "min_at": points[lo].round(3).tolist(),
                         "max_mm": float(values[hi]), "max_at": points[hi].round(3).tolist()}
    return out


def thin_out(wing, body, points):
    """About one point per cell, the cells finer where the shape turns faster (CELLS_MM)."""
    h = heights(wing, points) - body.cap["start_height_mm"]
    out = on_winglet(wing, points)
    cell = np.where(-points[:, 0] > 476.0, CELLS_MM["winglet"], CELLS_MM["wing"])
    cell[body.at_line(points)] = CELLS_MM["winglet"]
    cell[out & (h > 0)] = CELLS_MM["cap"]
    cell[out & (h > body.cap["reach_mm"] - CREST_MM)] = CELLS_MM["crest"]
    keep = [rows[np.unique(np.floor(points[rows] / size), axis=0, return_index=True)[1]]
            for size in np.unique(cell) for rows in [np.flatnonzero(cell == size)]]
    return points[np.sort(np.concatenate(keep))]


def check_wall(wing, body):
    points = thin_out(wing, body, body.points)
    found = [wing.skin.distance(points[i:i + 20000]) for i in range(0, len(points), 20000)]
    wall = np.concatenate([f["distance"] for f in found]) - body.d
    sigma = np.concatenate([f["params"] for f in found])[:, 1]
    names = regions(wing, body, points, sigma)
    below, line = ~np.isin(names, ("cap", "crest")), body.at_line(points)
    body.sampled, body.region = points, names
    body.record["wall_minus_depth"] = {"points": len(points), "by_region": spread(wall, names, points),
                                       "below_the_cap_away_from_nose_and_tail": spread(
                                           wall[below & ~line], names[below & ~line], points[below & ~line])}
    thin, thick = wall < -LIMIT_MM, (wall > LIMIT_MM) & below & ~line
    if thin.any():
        body.failures.append(f"wall {-wall.min():.4f} mm under the depth at {points[wall.argmin()].round(2).tolist()} "
                             f"({int(thin.sum())} points past the limit)")
    if thick.any():
        worst = np.flatnonzero(thick)[wall[thick].argmax()]
        body.failures.append(f"wall {wall[worst]:.4f} mm over the depth below the cap at {points[worst].round(2).tolist()} "
                             f"({int(thick.sum())} points past the limit)")
    # both ends, so a body that stops short cannot pass on the wall of what is there
    top = float((heights(wing, body.points) - heights(wing, np.array([body.cap["tip_mm"]])))[on_winglet(wing, body.points)].max())
    root = float(body.points[:, 0].max())
    body.record["ends"] = {"top_past_planned_tip_mm": top, "root_x_mm": root}
    if abs(top) > END_MM or abs(root) > END_MM:
        body.failures.append(f"the ends miss their plan: top {top:+.3f} mm, root x {root:+.3f} mm")
    if len(body.checks):
        off = np.abs(body.gap(body.checks))
        in_cap = heights(wing, body.checks) > body.cap["start_height_mm"]
        body.record["check_points_off_the_body"] = {
            place: {"points": int(mask.sum()), "max_mm": float(off[mask].max()),
                    "p99_mm": float(np.percentile(off[mask], 99)),
                    "at": body.checks[mask][off[mask].argmax()].round(3).tolist()}
            for place, mask in (("below the cap", ~in_cap), ("cap", in_cap)) if mask.any()}


def check_pair(wing, first, second):
    shallow, deep = sorted((first, second), key=lambda b: b.d)
    clearance = deep.d - shallow.d
    start = min(shallow.cap["start_height_mm"], deep.cap["start_height_mm"])
    capped = on_winglet(wing, deep.sampled) & (heights(wing, deep.sampled) > start)
    rows = np.concatenate([
        np.random.default_rng(1).choice(r, min(len(r), MAX_GAP_POINTS), replace=False)
        for r in (np.flatnonzero(capped), np.flatnonzero(~capped))])
    points, names, capped = deep.sampled[rows], deep.region[rows], capped[rows]
    gap = shallow.gap(points)
    line = deep.at_line(points) | shallow.at_line(points)
    record = {"shallow": shallow.name, "deep": deep.name, "clearance_mm": clearance, "gap": spread(gap, names, points),
              "gap_below_the_caps_away_from_nose_and_tail": spread(gap[~capped & ~line], names[~capped & ~line],
                                                                   points[~capped & ~line])}
    failures = []
    for label, wrong in ((f"under {clearance - GAP_LIMIT_MM:.3f} mm below the caps", ~capped & (gap < clearance - GAP_LIMIT_MM)),
                         (f"over {clearance + GAP_LIMIT_MM:.3f} mm below the caps",
                          ~capped & ~line & (gap > clearance + GAP_LIMIT_MM)),
                         ("touching or crossed in the caps", capped & (gap <= 0))):
        if wrong.any():
            worst = np.flatnonzero(wrong)[np.abs(gap[wrong] - clearance).argmax()]
            failures.append(f"{int(wrong.sum())} points {label}, worst {gap[worst]:.4f} mm at "
                            f"{points[worst].round(2).tolist()}")
    return {**record, "failures": failures, "passes": not failures}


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
    settings = json.loads((HERE / "spike.json").read_text())
    wing = build_spike.Wing(args.repo.resolve(), settings)
    bodies = {}
    for name, step in named.items():
        body = bodies[name] = Body(name, step, args.bundles, wing)
        sources = body.report["source"]["fw_v1_sha256"]
        if any(sources.get(path) != digest for path, digest in wing.sources.items()):
            body.failures.append("the bundle was generated from other FW-v1 files than these")
        check_wall(wing, body)
        body.record.update(failures=body.failures, passes=not body.failures)
        print(json.dumps({name: body.record}, indent=1), flush=True)
    pairs = [check_pair(wing, *(bodies[name] for name in pair)) for pair in args.pair]
    for pair in pairs:
        print(json.dumps(pair, indent=1), flush=True)
    report = {"limit_mm": LIMIT_MM, "gap_limit_mm": GAP_LIMIT_MM, "bodies": {name: body.record for name, body in bodies.items()}, "pairs": pairs}
    if args.out:
        args.out.write_text(json.dumps(report, indent=1) + "\n")
    passes = all(b.record["passes"] for b in bodies.values()) and all(p["passes"] for p in pairs)
    print("PASS" if passes else "FAIL")
    return 0 if passes else 1


if __name__ == "__main__":
    raise SystemExit(main())
