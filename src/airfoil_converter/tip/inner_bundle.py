"""The files of a wing's inner bodies: one Boundary bundle per depth, and a parent manifest over them.

A set made from a wing-outer-sections file is a folder:

    inner-bodies.json       the parent manifest: depths, pairs, refusals, notes, flags, the outer file's hash
    outer-sections.json     the outer file, byte for byte, for the checks of the built STEP (step_check)
    in150/, in265/, ...     a bundle per depth in the tip bundles' format, every name prefixed by the depth

Each bundle is built alone in a new part, by swboundary or through SW-Agent by build-inner.cs. A bundle made for an
outer tip bundle (build.build_tip_offset) is named "inner_" instead and goes beside the outer body, in its part.

    python -m airfoil_converter.tip.inner_bundle <outer-sections.json> --depth 1.5 1.65 --pair 1.5 1.65 \\
        --top-seam fin_s036 --out <new folder>
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

from .. import export, profile, swloft, writer
from ..export import ROLE_SECTION_JOINED, ROLE_SECTION_LOWER, ROLE_SECTION_UPPER, Curve
from . import bodies, closing, inner, offset, plan
from .build import MANIFEST, _json_bytes, _record
from .inner import OFFSET_REPORT
from .outer_file import parse_outer_sections
from .row_skin import OuterWing

PARENT = "inner-bodies.json"
PARENT_FORMAT = "airfoil-converter-inner-bodies"
OUTER_COPY = "outer-sections.json"
CHECK_POINTS = "check-points.json"
FRAME = {"from": "the outer sections' own axes and origin (mm)",
         "to": "part (SolidWorks XYZ, mm; Front plane = XY, Top = XZ, Right = YZ)",
         "matrix": np.eye(3).tolist(), "origin_mm": [0.0, 0.0, 0.0]}
# Where the check points sit along each skin: between the guides, crowded round the nose.
CHECK_FRACTIONS = (0.002, 0.005, 0.015, 0.0275, 0.0425, 0.0625, 0.0875, 0.125, 0.175, 0.225, 0.275, 0.35, 0.425, 0.5,
                   0.575, 0.675, 0.825, 0.925, 0.975)
# Where the planes of two sections lean from each other by more than this, two planes between them are checked, not one.
BEND_DEG = 1.0
CREASE_MIN_DEG = 1.0


def cap_of(wing, d, cap, radius=None):
    """The closing cap a bundle's offset report describes, made afresh on the wing."""
    return closing.Cap(closing.Depth(wing, d, wing.last, radius), cap["start_position"], cap["reach_mm"],
                       cap["shrinks"] != "as a whole")


# ---------------------------------------------------------------- one bundle
def check_points(wing, body, cap):
    """Points the finished body should pass through, none of them taken from a written curve: fresh true offset sections
    on planes between the written ones, and the closing cap at heights between its rows."""
    keys = [(side, f) for side in ("upper", "lower") for f in CHECK_FRACTIONS]
    points, depth = [], cap.depth

    def between(first, second):
        plane, _, position = inner._interpolated_plane(first, second)
        section = depth.section(plane, position)
        if section is None:
            raise offset.OffsetRefusal(f"No inner section past {wing._near(first)} to check the body at")
        return section

    below = [s for s in body.sections if s["kind"] != "cap"]
    for first, second in zip(below[:-1], below[1:]):
        sections = [between(first, second)]
        if offset._angle(first["plane"].n, second["plane"].n) > BEND_DEG:
            sections = [between(first, sections[0]), between(sections[0], second)]
        for section in sections:
            found, frame = inner._lens_points(section, {key: key for key in keys})
            points += [*found.values(), frame["nose"], frame["P"][0]]
    levels = np.r_[1.0, bodies.CAP_LEVELS]
    heights = [a + f * (b - a) for a, b in zip(levels[:-1], levels[1:]) for f in (1 / 3, 2 / 3)]
    for s in [*heights, *(f * levels[-1] for f in (0.8, 0.6, 0.4, 0.2))]:
        points += list(cap.guide_rows(float(s), [*keys, "le", "te"]).values())
    return np.unique(np.round(np.array([*points, cap.tip]), 6), axis=0)


def _renamed(value, old, new):
    """A report with every feature name that starts with old given the new stem."""
    if isinstance(value, dict):
        return {_renamed(k, old, new): _renamed(v, old, new) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_renamed(v, old, new) for v in value]
    return new + value[len(old):] if isinstance(value, str) and value.startswith(old + "_") else value


def moved_note(wing, body):
    """What to tell a person of a cap whose start was moved far in, as a list of one or none."""
    cap, name = body.cap, lambda position: wing.outer.names[round(position)]
    return [f"The {body.d:g} mm body's cap starts {cap['start_moved_in_mm']:.1f} mm further in than there is room for, near "
            f"{name(cap['start_position'])} and not {name(cap['start_moved_from_position'])}, so the body ends that much "
            "sooner: no start found nearer the tip lets the guides be drawn as SolidWorks has built them."
            ] if bodies.moved_far(cap) else []


def flags_of(body):
    """What a person should look at before building the body, as short names."""
    report, corners = body.report, [c for s in body.sections for c in s["corners"]]
    return [name for name, on in (
        ("guide_row_ratio_not_built_before", not report["guide_row_ratio_built_before"]),
        ("guide_rows_dropped", bool(report["last_rows_dropped"])),
        ("cap_misses_its_conditions", bool(body.cap["misses"])),
        ("cap_start_moved_far_in", bodies.moved_far(body.cap)),
        ("creased_nose", any(c["where"] == "nose" and c["turn_deg"] >= CREASE_MIN_DEG for c in corners)),
        ("notes", bool(body.notes)),
    ) if on]


def body_files(wing, body, *, frame, source, stem=None, prefix=None, outer=None):
    """The files of a bodies.ClosedBody's bundle, leaf name to bytes.

    stem starts every curve's name (the body's own, in150, unless given) and prefix the tip point's and the Boundary's.
    outer goes into the offset report and says what the body was offset from. Raises OffsetRefusal if the written curves
    fail their checks."""
    stem = stem or body.stem
    prefix = prefix or stem + "_"
    name = lambda feature: _renamed(feature, body.stem, stem)  # noqa: E731
    curves, joins, files = [], [], {}
    for number, item in enumerate(body.drawn, start=1):
        parts = []
        for role, points in ((ROLE_SECTION_UPPER, item["upper"]), (ROLE_SECTION_LOWER, item["lower"])):
            feature = export.wing_feature_name(stem, role, 1, number)
            curves.append(Curve(role, [tuple(p) for p in points], False, feature, feature + ".sldcrv"))
            files[feature + ".sldcrv"] = writer.curve_bytes(curves[-1].points)
            parts.append(feature)
        joins.append((tuple(parts), export.wing_feature_name(stem, ROLE_SECTION_JOINED, 1, number)))
    guide_files = {}
    for feature, rows in body.guides.items():
        feature, role = name(feature), body.roles[feature]
        curves.append(Curve(role, [tuple(p) for p in rows], False, feature, feature + ".sldcrv"))
        files[feature + ".sldcrv"] = (writer.curve_bytes(curves[-1].points[:-1])
                                      + (body.tip_row + writer.LINE_ENDING).encode())
        guide_files[feature] = feature + ".sldcrv"
    checks = inner._checks(files, joins, guide_files, body.tip_row, body.sections, False)
    if not checks["passes"]:
        raise offset.OffsetRefusal("The written curves fail their checks: "
                                   + ", ".join(k for k, gate in checks["gates"].items() if not gate["passes"]))

    point = {**_record("tip-point", frame, source), "name": prefix + "tip_point", "row": body.tip_row,
             "xyz_mm": inner.xyz(body.tip_row)}
    loft = swloft.LoftPlan(name=stem + swloft.LOFT_SUFFIX, profiles=tuple(j for _, j in joins),
                           guides=tuple(guide_files))
    boundary = plan.boundary_plan(profile.LawBuild(curves=curves, joins=joins, plan=loft), dict(files), point,
                                  _renamed(body.pairs, body.stem, stem), guide_names=list(guide_files), prefix=prefix)

    radius = (body.report["nose_rounding"] or {}).get("radius_mm")
    cap = cap_of(wing, body.d, body.report["cap"], radius)
    checked = check_points(wing, body, cap)
    notes, flags = [*body.notes, *body.cap["misses"], *moved_note(wing, body)], flags_of(body)
    measured = _renamed(body.report, body.stem, stem)
    measured["cap"]["up"] = cap.up.tolist()
    files["tip-point.json"] = _json_bytes(point)
    files["boundary-plan.json"] = _json_bytes(boundary)
    files["stations.json"] = _json_bytes({
        **_record("tip-stations", frame, source), "inward_offset_mm": body.d,
        "stations": [_station(wing, n, s, item) for n, (s, item) in enumerate(zip(body.sections, body.drawn), 1)]})
    files[CHECK_POINTS] = (json.dumps({**_record("tip-check-points", frame, source), "points": checked.tolist()})
                           + "\n").encode("ascii")
    files["tip-report.json"] = _json_bytes({
        **_record("tip-report", frame, source), "name": stem, "passes": True, "outcome": "ready",
        "settings": {"inward_offset_mm": body.d}, "notes": notes, "flags": flags, "written_curves": checks,
        "offset_report": OFFSET_REPORT})
    files[OFFSET_REPORT] = _json_bytes({
        **_record("tip-offset-report", frame, source), "name": stem, "inward_offset_mm": body.d,
        "feature_prefix": prefix, **(outer or {}), "environment": inner.environment(), "refusals": [], "notes": notes,
        "flags": flags, "check_points": len(checked), **measured})
    files[MANIFEST] = _json_bytes({leaf: writer.sha256_hex(data) for leaf, data in files.items()})
    return files


def _station(wing, number, section, item):
    return {"section": number, "outer_station": section.get("name"), "position": section["start"],
            "region": bodies.region(wing, section), "added": bool(section.get("refined")),
            "cap_height_mm": section["cap_s_mm"], "closing_factor": section.get("closing_factor"),
            "plane_origin_mm": section["plane"].origin.tolist(), "chord_mm": item["chord_mm"], "cut": item["cut"],
            "nose_corners": [{k: c[k] for k in ("side", "turn_deg", "xyz")} for c in section["corners"]
                             if c["where"] == "nose"]}


# ---------------------------------------------------------------- a set of depths
def build_set(wing, data, depths, *, frame=FRAME, source=None, progress=None, **options):
    """The files of the inner bodies at depths, path within the set's folder to bytes. A refused depth is in the parent
    manifest with its reason and never costs the others.

    wing is a row_skin.OuterWing, data the bytes of its wing-outer-sections file. options are bodies.build's: pairs,
    top_seam, starts, reaches, nose_radius."""
    result = bodies.build(wing, depths, progress=progress, **options)
    digest = writer.sha256_hex(data)
    source = source or {"generator": "airfoil_converter.tip.inner_bundle", "outer_source": wing.outer.source}
    outer = {"outer_name": wing.outer.name, "outer_sections_sha256": digest}
    files, built = {OUTER_COPY: data}, []
    refused = {d: _refusal(reason, result.deepest.get(d)) for d, reason in result.refused.items()}
    for d, body in result.bodies.items():
        own = {**source, "case_id": f"{wing.outer.name}-{body.stem}", **outer}
        try:
            bundle = body_files(wing, body, frame=frame, source=own, outer=outer)
        except offset.OffsetRefusal as error:
            refused[d] = _refusal(f"{d:g} mm: {error}. Depth is not the cause: the body was made, and its written "
                                  "curves fail a check", None)
            continue
        files.update({f"{body.stem}/{leaf}": content for leaf, content in bundle.items()})
        report = json.loads(bundle[OFFSET_REPORT])
        built.append({"depth_mm": d, "folder": body.stem, "manifest_sha256": writer.sha256_hex(bundle[MANIFEST]),
                      "sections": len(body.sections), "guides": len(body.guides),
                      "cap": {**{k: report["cap"][k] for k in ("start_position", "start_mm", "reach_mm", "tip_mm")},
                              "start_moved_in_mm": report["cap"].get("start_moved_in_mm", 0.0)},
                      **{k: report[k] for k in ("guide_row_ratio", "guide_row_ratio_built_before", "nose_rounding",
                                                "notes", "flags")}})
    asked = [sorted(map(float, pair)) for pair in options.get("pairs") or ()]
    measured = {tuple(pair["depths_mm"]): pair for pair in result.pairs}
    done = {body["depth_mm"] for body in built}
    pairs = [measured[tuple(pair)] if set(pair) <= done else
             {"depths_mm": pair, "clearance_mm": pair[1] - pair[0], "passes": False,
              "reason": "not built: " + ", ".join(f"{d:g} mm was refused" for d in pair if d not in done)}
             for pair in asked]
    files[PARENT] = _json_bytes({
        "format": PARENT_FORMAT, "version": 1, "units": "mm", "name": wing.outer.name, "frame": frame, "source": source,
        "outer": {"file": OUTER_COPY, "sha256": digest},
        "request": {"depths_mm": sorted(map(float, depths)), "pairs": asked, "top_seam": options.get("top_seam"),
                    **{key: _keyed(options.get(key)) for key in ("starts", "reaches", "nose_radius")}},
        "bodies": built, "pairs": pairs,
        "refused": [{"depth_mm": d, **why} for d, why in sorted(refused.items())],
        "environment": inner.environment()})
    return files


def _refusal(reason, deepest):
    """A refused depth for the manifest: why, and the deepest depth that works, or why there is none to name (rule 6)."""
    entry = {"reason": reason, "deepest_mm": deepest}
    if deepest is None:
        entry["why_no_deepest"] = (
            "depth is not the cause, so no other depth is looked for" if "Depth is not the cause" in reason else
            "a shallower offset leaves the trailing edge blunter still; the reason names the depth it is sharp from"
            if "sharp from" in reason else
            "a shallower offset leaves the trailing edge blunter still, and a deeper one runs out before it is sharp"
            if "before that edge is sharp" in reason else
            "every offset leaves no room for a closing cap or a blunt trailing edge"
            if "sharp trailing edge either" in reason else "no shallower offset leaves room for a closing cap")
    return entry


def _keyed(value):
    return {f"{d:g}": v for d, v in value.items()} if isinstance(value, dict) else value


def write_set(files, out):
    """Write a set's files to a new folder in one move."""
    out = Path(out).resolve()
    if out.exists():
        raise ValueError(f"The output folder must not exist yet: {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f".{out.name}-", dir=out.parent) as temp:
        staged = Path(temp) / "set"
        for path, content in files.items():
            (staged / path).parent.mkdir(parents=True, exist_ok=True)
            (staged / path).write_bytes(content)
        staged.rename(out)


# ---------------------------------------------------------------- the command
def place(text):
    """A place along the wing: a station's name, up:80 or outboard:437.2."""
    key, colon, value = text.partition(":")
    return {key: float(value)} if colon and key in ("up", "outboard") else text


def _by_depth(items, read, parser):
    out = {}
    for item in items:
        depth, equals, value = item.partition("=")
        try:
            depth, value = float(depth), read(value)
        except ValueError:
            equals = ""
        if not equals:
            parser.error(f"Expected DEPTH=VALUE, not {item!r}")
        if depth in out:
            parser.error(f"{depth:g} mm is given twice, the second time as {item!r}")
        out[depth] = value
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("outer", type=Path, help="the wing-outer-sections file")
    parser.add_argument("--depth", type=float, nargs="+", required=True, metavar="MM")
    parser.add_argument("--pair", type=float, nargs=2, action="append", default=[], metavar="MM",
                        help="two depths that nest: they share a start and keep their clearance in the caps")
    parser.add_argument("--top-seam", type=place, metavar="PLACE",
                        help="no cap starts below here: a station's name, up:MM or outboard:MM")
    parser.add_argument("--start", action="append", default=[], metavar="DEPTH=PLACE", help="pin a cap's start")
    parser.add_argument("--reach", action="append", default=[], metavar="DEPTH=MM", help="pin a cap's reach")
    parser.add_argument("--nose-radius", type=float, metavar="MM", help="round every inner nose tighter than this")
    parser.add_argument("--out", type=Path, required=True, help="a new folder")
    args = parser.parse_args(argv)
    if args.out.exists():
        parser.error(f"--out must not exist yet: {args.out}")
    options = {"pairs": args.pair, "top_seam": args.top_seam, "starts": _by_depth(args.start, place, parser),
               "reaches": _by_depth(args.reach, float, parser), "nose_radius": args.nose_radius}
    began = time.time()
    try:
        data = args.outer.read_bytes()
        files = build_set(OuterWing(parse_outer_sections(data)), data, args.depth, **options,
                          progress=lambda text: print(f"[{time.time() - began:6.1f}] {text}", flush=True))
        write_set(files, args.out)
    except (ValueError, OSError) as error:
        print(f"No inner bodies: {error}", file=sys.stderr)
        return 1
    manifest = json.loads(files[PARENT])
    for body in manifest["bodies"]:
        print(f"{body['depth_mm']:g} mm: {args.out / body['folder']}, {body['sections']} sections + tip, "
              f"{body['guides']} guides, flags: {', '.join(body['flags']) or 'none'}")
        for text in body["notes"]:
            print(f"  note: {text}")
    for pair in manifest["pairs"]:
        gap = pair.get("least_gap_in_caps_mm")
        print(f"pair {pair['depths_mm']}: " + (pair.get("reason") or pair.get("why")
                                               or f"least gap in the caps {gap:.4f} mm"))
    for entry in manifest["refused"]:
        print(f"refused: {entry['reason']}", file=sys.stderr)
    return 1 if not manifest["bodies"] else 3 if manifest["refused"] or not all(
        pair["passes"] for pair in manifest["pairs"]) else 0


if __name__ == "__main__":
    raise SystemExit(main())
