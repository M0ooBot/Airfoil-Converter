"""The joint gap between two bundles of a pair, before SolidWorks: the deeper body's written curves against the shallower's.

    python design/inner-bodies/spike/check_gap.py <bundle> <bundle> [--out <report.json>]

Both bodies are read as build_spike.written_sections models them: the natural cubic through every written curve, dense
guides between the sections, and on past the last section by the guides alone. The gap is each point of the deeper body
to the nearest point of the shallower, negative outside it, at the sections and a quarter, half and three quarters of the
way between them. Limits: within GAP_LIMIT_MM of the two depths' difference below the caps, which each body's own 0.005 mm
wall limit allows; in the caps the deeper body must stay inside. Needs numpy and scipy.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

from build_spike import FRACTIONS, inner, offset, swboundary, written_sections  # noqa: E402

GAP_LIMIT_MM = 0.010
SEEDS = (0, 3, 8)             # searches start at these of the nearest samples, on each half of the shallower body


class Bundle:
    def __init__(self, folder):
        (plan, self.digest, curves), _ = swboundary.load_pair(folder, None)      # hashes, inventory and recipe
        report = json.loads((folder / "tip-report.json").read_bytes())
        self.stations = json.loads((folder / "stations.json").read_bytes())["stations"]
        self.name, self.d = report["name"], float(report["depth_mm"])
        rows = {name: inner._rows(curves[leaf]) for name, leaf in plan["files"].items()}
        halves = [[rows[part] for part in join["curves"]] for join in plan["joins"]]
        names = inner._guide_layout(self.name, FRACTIONS, (None, None), False)[2]
        flat = np.vstack(halves[-1])                                             # the last section's plane
        up = np.linalg.svd(flat - flat.mean(axis=0), full_matrices=False)[2][2]
        self.up = up if (np.array(plan["tip"]) - flat[0]) @ up > 0 else -up
        self.model = inner.InnerModel(written_sections(halves, rows, names, self.up))
        self.cap_start = max(np.array(s["plane_origin_mm"]) @ self.up for s in self.stations if s["region"] == "winglet")

    def samples(self):
        """Points all over the body, each with its region."""
        points, names = [], []
        for surface in self.model.halves:
            rows = np.arange(0.0, surface.M, 2.0)
            for k in range(surface.K - 1):
                inside_cap = k + 1 >= len(self.stations) or self.stations[k + 1]["region"] == "cap"
                for f in (0.0, 0.25, 0.5, 0.75):
                    points.append(surface.sample(k + f, rows))
                    here = "cap" if inside_cap and (f > 0 or self.stations[min(k, len(self.stations) - 1)]["region"] == "cap") \
                        else self.stations[k]["region"]
                    names.append(np.full(len(rows), here, dtype=object))
        return np.vstack(points), np.concatenate(names)

    def gap(self, points, chunk=4000):
        """Distance of each point to this body, negative for a point outside it."""
        from scipy.spatial import cKDTree

        best, sign = np.full(len(points), np.inf), np.ones(len(points))
        for h, surface in enumerate(self.model.halves):
            mine = self.model.labels[:, 0] == h
            labels, tree = self.model.labels[mine], cKDTree(self.model.cloud[mine])
            middle = [s.sample(1.0, [s.M / 2])[0] for s in self.model.halves]
            e = surface.evaluate([surface.M / 2], [1.0])
            inward = 1.0 if np.cross(e["Xt"], e["Xs"])[0] @ (middle[1 - h] - middle[h]) > 0 else -1.0

            def jets(t, s, surface=surface):
                e = surface.evaluate(t, s)
                return e["X"], e["Xt"], e["Xs"], e["Xtt"], e["Xts"], e["Xss"]

            bounds = ((0.0, surface.M - 1.0), (0.0, surface.K - 1.0))
            near = tree.query(points, k=max(SEEDS) + 1)[1]
            for seed in SEEDS:
                for lo in range(0, len(points), chunk):
                    p, at = points[lo:lo + chunk], labels[near[lo:lo + chunk, seed]]
                    t, s, dist, foot = offset._station_foot(jets, p, at[:, 1], at[:, 2], bounds)
                    e = surface.evaluate(t, s)
                    side = inward * ((p - foot) * np.cross(e["Xt"], e["Xs"])).sum(1)
                    rows = lo + np.flatnonzero(dist < best[lo:lo + chunk])
                    best[rows], sign[rows] = dist[rows - lo], np.where(side[rows - lo] >= 0, 1.0, -1.0)
        return best * sign


def check(first, second):
    shallow, deep = sorted((Bundle(first), Bundle(second)), key=lambda b: b.d)
    clearance = deep.d - shallow.d
    points, names = deep.samples()
    names[(-points[:, 0] > 600.0) & (points @ deep.up > min(shallow.cap_start, deep.cap_start) + 1e-6)] = "cap"
    gap = shallow.gap(points)
    regions = {}
    for name in dict.fromkeys(names.tolist()):
        rows = np.flatnonzero(names == name)
        lo, hi = rows[gap[rows].argmin()], rows[gap[rows].argmax()]
        regions[name] = {"points": len(rows), "min_mm": float(gap[lo]), "min_at": points[lo].round(3).tolist(),
                         "max_mm": float(gap[hi]), "max_at": points[hi].round(3).tolist()}
    below = names != "cap"
    failures = []
    if np.abs(gap[below] - clearance).max() > GAP_LIMIT_MM:
        worst = np.flatnonzero(below)[np.abs(gap[below] - clearance).argmax()]
        failures.append(f"gap {gap[worst]:.4f} mm at {points[worst].round(2).tolist()}, more than {GAP_LIMIT_MM} mm off "
                        f"{clearance:.2f}")
    if gap[~below].min() <= 0:
        failures.append(f"the caps touch or cross ({gap[~below].min():.4f} mm)")
    return {"shallow": shallow.name, "deep": deep.name, "manifest_sha256": {b.name: b.digest for b in (shallow, deep)},
            "clearance_mm": clearance, "limit_mm": GAP_LIMIT_MM, "points": len(points),
            "below_the_caps_mm": [float(gap[below].min()), float(gap[below].max())],
            "in_the_caps_mm": [float(gap[~below].min()), float(gap[~below].max())],
            "gap_by_region": regions, "failures": failures, "passes": not failures}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("bundles", type=Path, nargs=2)
    parser.add_argument("--out", type=Path, help="write the report here as JSON")
    args = parser.parse_args()
    report = check(*(path.resolve() for path in args.bundles))
    print(json.dumps(report, indent=1))
    if args.out:
        args.out.write_text(json.dumps(report, indent=1) + "\n")
    print("PASS" if report["passes"] else "FAIL")
    return 0 if report["passes"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
