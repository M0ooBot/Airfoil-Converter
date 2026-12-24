"""Each limit of check_step.py and check_gap.py made ten times looser or switched off in turn, on a copy of the repo, and
whether tests/test_inner_body_checks.py then fails. The README lists the outcome.

    python design/inner-bodies/spike/mutate_checks.py --work <new folder>

Run it as the tests are run, with numpy, scipy, cadquery-ocp and pytest, under a memory limit. Each change takes up to the
whole test file, about a minute and a half.
"""

from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
STEP, GAP = "design/inner-bodies/spike/check_step.py", "design/inner-bodies/spike/check_gap.py"

# name, file, [(text, replacement), ...]; each text must be in the file once
CHANGES = [
    ("WALL_MM x10", STEP, [("WALL_MM, FOLLOW_MM = 0.005, 0.001", "WALL_MM, FOLLOW_MM = 0.05, 0.001")]),
    ("FOLLOW_MM x10", STEP, [("WALL_MM, FOLLOW_MM = 0.005, 0.001", "WALL_MM, FOLLOW_MM = 0.005, 0.01")]),
    ("GAP_MM x10", STEP, [("GAP_MM = 0.010 ", "GAP_MM = 0.100 ")]),
    ("CAP_GAP_MM x10", STEP, [("CAP_GAP_MM = 0.001", "CAP_GAP_MM = 0.01")]),
    ("SHAPE_MM x10", STEP, [("= 0.020, 0.030, 2.0", "= 0.200, 0.030, 2.0")]),
    ("CREST_SHAPE_MM x10", STEP, [("= 0.020, 0.030, 2.0", "= 0.020, 0.300, 2.0")]),
    ("CREST_HEIGHT_MM x10", STEP, [("= 0.020, 0.030, 2.0", "= 0.020, 0.030, 20.0")]),
    ("CREST_HEIGHT_MM 2 -> 4", STEP, [("= 0.020, 0.030, 2.0", "= 0.020, 0.030, 4.0")]),
    ("THIN_FRACTION / 10", STEP, [("THIN_FRACTION, THIN_FROM_MM = 0.5, 0.02", "THIN_FRACTION, THIN_FROM_MM = 0.05, 0.02")]),
    ("THIN_FROM_MM x10", STEP, [("THIN_FRACTION, THIN_FROM_MM = 0.5, 0.02", "THIN_FRACTION, THIN_FROM_MM = 0.5, 0.2")]),
    ("TOLERANCE_MM x10", STEP, [("TOLERANCE_MM = 1e-5", "TOLERANCE_MM = 1e-4")]),
    ("END_MM x10", STEP, [("END_MM = 0.05", "END_MM = 0.5")]),
    ("ROOT_MM x10", STEP, [("ROOT_MM = 1e-3", "ROOT_MM = 1e-2")]),
    ("SEARCH_MM x10", STEP, [("SEARCH_MM = 0.001", "SEARCH_MM = 0.01")]),
    ("CREST_MM 0 (no crest cells)", STEP, [("CREST_MM = 1.0 ", "CREST_MM = 0.0 ")]),
    ("EDGE_BAND_MM 0", STEP, [("EDGE_BAND_MM = 1.0 ", "EDGE_BAND_MM = 0.0 ")]),
    ("CELLS_MM x10", STEP, [('CELLS_MM = {"wing": 2.5, "winglet": 1.5, "edge": 0.5, "cap": 0.2, "crest": 0.1}',
                             'CELLS_MM = {"wing": 25, "winglet": 15, "edge": 5, "cap": 2, "crest": 1}')]),
    ("CELLS_MM x20", STEP, [('CELLS_MM = {"wing": 2.5, "winglet": 1.5, "edge": 0.5, "cap": 0.2, "crest": 0.1}',
                             'CELLS_MM = {"wing": 50, "winglet": 30, "edge": 10, "cap": 4, "crest": 2}')]),
    ("one solid: off", STEP, [("if len(self.solids) != 1:", "if False:")]),
    ("valid: off", STEP, [("if not valid:", "if False:")]),
    ("tolerances: off", STEP, [("if value > TOLERANCE_MM:", "if False:")]),
    ("edge tolerance: off", STEP, [('for kind in ("edge", "vertex")}', 'for kind in ("vertex",)}')]),
    ("vertex tolerance: off", STEP, [('for kind in ("edge", "vertex")}', 'for kind in ("edge",)}')]),
    ("right side out: off", STEP, [("if volume <= 0:", "if False:")]),
    ("planned faces: off", STEP, [("if len(faces) != planned.faces:", "if False:")]),
    ("one flat face, the root: off", STEP, [("if len(roots) != 1 or len(flat) != 1:", "if False:")]),
    ("wall under the depth: off", STEP, [('(wall < -limit, "wall under', '(wall < -np.inf, "wall under')]),
    ("wall under the depth: below the cap only", STEP, [('(wall < -limit, "wall under', '((wall < -limit) & ~capped, "wall under')]),
    ("wall over the depth below the cap: off", STEP, [("((wall > limit) & ~capped,", "((wall > np.inf) & ~capped,")]),
    ("top end: off", STEP, [("if abs(top) > END_MM or abs(root) > END_MM:", "if abs(root) > END_MM:")]),
    ("root end: off", STEP, [("if abs(top) > END_MM or abs(root) > END_MM:", "if abs(top) > END_MM:")]),
    ("cap samples off the intended cap: off", STEP, [("shape(cap, off[skin[owner], rows],", "shape(cap, 0 * off[skin[owner], rows],")]),
    ("cap samples to the nearer skin, unsigned (as before)", STEP,
     [("shape(cap, off[skin[owner], rows],", "shape(cap, np.abs(off).min(axis=0),")]),
    ("IntendedCap.off returns zeros", STEP, [("        return off, thick\n", "        return 0 * off, 0 * thick\n")]),
    ("IntendedCap.off unsigned", STEP, [("off[n] = np.where(outside, dist, -dist)", "off[n] = dist")]),
    ("check points off the body: off", STEP,
     [("shape(planned.checks, np.abs(body.gap(planned.checks)),", "shape(planned.checks, 0 * body.gap(planned.checks),")]),
    ("no cap: off", STEP, [('body.failures.append("the body has no cap")', "pass")]),
    ("no check points: off", STEP, [("body.failures.append(\"no check points to read the body's shape at\")", "pass")]),
    ("a skin with no face: off", STEP, [("body.failures.append(f\"no face is the cap's {missing[0]} skin\")", "pass")]),
    ("skins cross: off", STEP, [("((apart < 0, \"the cap's skins cross\")", "((apart < -np.inf, \"the cap's skins cross\")")]),
    ("skins too close: off", STEP, [("thin = held & (apart >= 0) & (share < THIN_FRACTION)", "thin = np.zeros(len(apart), bool)")]),
    ("skins apart unsigned", STEP, [("np.where(inside == False, -dist, dist)", "dist")]),
    ("skins apart: edge feet count as crossing", STEP, [("np.where(inside == False, -dist, dist)", "np.where(inside != True, -dist, dist)")]),
    ("cap skins by mean, not median", STEP, [("np.median(np.abs(off[:, owner == n]), axis=1)", "np.mean(np.abs(off[:, owner == n]), axis=1)")]),
    ("intended thickness halved", STEP, [("thick[n] = self._foot(1 - n, foot)[2]", "thick[n] = 0.5 * self._foot(1 - n, foot)[2]")]),
    ("search: one start a point and face", STEP, [("out.append((rows[first], uv[first]))", "first = first[np.unique(rows[first], return_index=True)[1]]; out.append((rows[first], uv[first]))")]),
    ("search: started on the first face only", STEP, [("        for n in faces:\n            rows, uv", "        for n in list(faces)[:1]:\n            rows, uv")]),
    ("START_MM 0", STEP, [("START_MM, SPLIT_MM = 3 * MESH_MM, 1.0", "START_MM, SPLIT_MM = 0.0, 1.0")]),
    ("SPLIT_MM x10", STEP, [("START_MM, SPLIT_MM = 3 * MESH_MM, 1.0", "START_MM, SPLIT_MM = 3 * MESH_MM, 10.0")]),
    ("a moved face's mesh left unmoved", STEP, [("mesh.Node(i).Transformed(move)", "mesh.Node(i)")]),
    ("pair gap below the caps: off", STEP, [("(~capped & (np.abs(off) > GAP_MM)", "(~capped & (np.abs(off) > np.inf)")]),
    ("pair gap in the caps: off", STEP, [("(capped & (off < -CAP_GAP_MM)", "(capped & (off < -np.inf)")]),
    ("pair: every point in the caps", STEP,
     [("capped = outer.height(points) > min(shallow.planned.start, deep.planned.start)", "capped = np.ones(len(points), bool)")]),
    ("pair touching: off", STEP, [("if (gap <= 0).any():", "if False:")]),
    ("pair search against OpenCascade: off", STEP, [("if differ.max() > SEARCH_MM:", "if False:")]),
    ("cross-check: not the lowest readings", STEP, [("order[:100], ", "order[:0], ")]),
    ("cross-check: not the highest readings", STEP, [("order[-100:],", "order[:0],")]),
    ("cross-check: random only (as the reviewer)", STEP, [("order[:100], order[-100:],", "order[:0], order[:0],")]),
    ("cross-check: no random readings", STEP, [("min(300, len(points))", "0")]),
    ("bundle from other FW-v1 files: off", STEP, [("if any(sources.get(path) != wanted", "if False and any(sources.get(path) != wanted")]),
    ("bundle not in spike.json: off", STEP, [("if name not in settings[\"bodies\"]:", "if False:")]),
    ("bundle against spike.json: off", STEP, [("    if differ:\n", "    if False:\n")]),
    ("bundle start height: off", STEP, [('if abs(cap["start_height_mm"] - made.start) > 1e-9:', "if False:")]),
    ("bundle tip: off", STEP, [('if np.linalg.norm(np.array(cap["tip_mm"], float) - tip) > 1e-5:', "if False:")]),
    ("check points pinned by the report first (as before)", STEP,
     [("if len(pins) > 1:", "if False:"),
      ("next(iter(pins), None)", 'report["check_points"].get("sha256") or settings.get("checks_sha256", {}).get(name)')]),
    ("check points not pinned: off", STEP, [("if pinned is None:", "if False:")]),
    ("check points not the pinned file: off", STEP, [("if found != pinned:", "if False:")]),
    ("check points count: off", STEP, [("or len(checks) != count ", "")]),
    ("check points repeated or not numbers: off", STEP,
     [("if not np.isfinite(checks).all() or len(np.unique(checks, axis=0)) != len(checks):", "if False:")]),
    ("check_step main() always 0", STEP, [("return 0 if passes else 1", "return 0")]),
    ("GAP_LIMIT_MM x10", GAP, [("GAP_LIMIT_MM = 0.010", "GAP_LIMIT_MM = 0.100")]),
    ("check_gap CAP_GAP_MM x10", GAP, [("CAP_GAP_MM = 0.001", "CAP_GAP_MM = 0.01")]),
    ("SAME_EDGE_MM x10", GAP, [("SAME_EDGE_MM = 1e-6", "SAME_EDGE_MM = 1e-5")]),
    ("SAME_EDGE_MM off", GAP, [("SAME_EDGE_MM = 1e-6", "SAME_EDGE_MM = -1.0")]),
    ("SEEDS one", GAP, [("SEEDS = (0, 3, 8)", "SEEDS = (0,)")]),
    ("gap below the caps: off", GAP, [("(below & (np.abs(gap - clearance) > GAP_LIMIT_MM)", "(below & (np.abs(gap - clearance) > np.inf)")]),
    ("gap in the caps: off", GAP, [("(~below & (gap < clearance - CAP_GAP_MM)", "(~below & (gap < -np.inf)")]),
    ("gap: every point in the caps (judge)", GAP, [('failures, below = [], names != "cap"', "failures, below = [], names != names")]),
    ("gap: every point in the caps (regions)", GAP, [("    return points, names\n", '    return points, np.full(len(names), "cap", dtype=object)\n')]),
    ("gap: every sample in the caps (samples)", GAP,
     [("names.append(np.full(len(rows), here, dtype=object))", 'names.append(np.full(len(rows), "cap", dtype=object))')]),
    ("gap sign: every point inside", GAP, [("side[better] >= 0", "side[better] >= -np.inf")]),
    ("check_gap main() always 0", GAP, [('return 0 if report["passes"] else 1', "return 0")]),
]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--work", type=Path, required=True, help="new folder for the copy of the repo")
    parser.add_argument("--only", nargs="*", help="names of the changes to run")
    args = parser.parse_args()
    shutil.copytree(ROOT, args.work, ignore=shutil.ignore_patterns(".git", "__pycache__", ".pytest_cache"))
    originals = {path: (args.work / path).read_text() for path in (STEP, GAP)}
    for name, path, edits in CHANGES:
        text = originals[path]
        for old, new in edits:
            if text.count(old) != 1:
                raise SystemExit(f"{name}: {old!r} is in {path} {text.count(old)} times")
            text = text.replace(old, new)
    caught = True
    for name, path, edits in CHANGES:
        if args.only and name not in args.only:
            continue
        text = originals[path]
        for old, new in edits:
            text = text.replace(old, new)
        (args.work / path).write_text(text)
        try:
            run = subprocess.run([sys.executable, "-m", "pytest", "-x", "-q", "-p", "no:cacheprovider",
                                  "tests/test_inner_body_checks.py"], cwd=args.work, capture_output=True, text=True)
        finally:
            (args.work / path).write_text(originals[path])
        failed = re.findall(r"^FAILED (\S+)", run.stdout, re.M)
        outcome = f"caught by {failed[0].split('::')[-1]}" if run.returncode == 1 and failed else \
            "NOT CAUGHT" if run.returncode == 0 else f"pytest exit {run.returncode}"
        caught &= outcome.startswith("caught")
        print(f"{name} | {outcome}", flush=True)
    return 0 if caught else 1


if __name__ == "__main__":
    raise SystemExit(main())
