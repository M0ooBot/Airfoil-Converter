"""Build one native SolidWorks Boundary from an Airfoil Converter tip bundle.

With --inner, an inner (offset) bundle built from that bundle has its Boundary built in the same part after the
outer one: two solid bodies, no merge, one STEP. Such a bundle ("inner_...") is never built on its own.

A bundle of a set of inner bodies ("in150_...", tip.inner_bundle) is built on its own, in a new part. Given the set's
folder, the one holding inner-bodies.json, every body is built in its own new part and its own folder under --out; one
that fails does not stop the others. No existing part is opened or changed.
"""

from __future__ import annotations

import argparse
import json
import math
import re
import sys
from functools import partial
from hashlib import sha256
from pathlib import Path
from tempfile import mkdtemp
from time import perf_counter
from typing import Any, Callable, Mapping, Optional, Protocol, Sequence
from uuid import uuid4

from . import swcom
from .tip.plan import PLAN_FORMAT, _mm_row, _portable_leaf, _settings

MANIFEST = "SHA256SUMS.json"
PLAN = "boundary-plan.json"
RECEIPT = "boundary.json"
SIDECARS = {
    PLAN: PLAN_FORMAT,
    "stations.json": "airfoil-converter-tip-stations",
    "tip-point.json": "airfoil-converter-tip-point",
    "tip-report.json": "airfoil-converter-tip-report",
}
# Written beside the others in an inner (offset) bundle only.
OFFSET_REPORT = "offset-report.json"
OPTIONAL_SIDECARS = {OFFSET_REPORT: "airfoil-converter-tip-offset-report",
                     "check-points.json": "airfoil-converter-tip-check-points"}
# The parent manifest of a set of inner bodies, and what every name in one of its bundles starts with.
SET = "inner-bodies.json"
SET_FORMAT = "airfoil-converter-inner-bodies"
SET_RECEIPT = "inner-bodies-receipt.json"
OWN_PREFIX = re.compile(r"in\d{3,}(p\d+)?_")
OUTPUTS = ("boundary.STEP", "boundary.SLDPRT", "boundary-rebuilt.SLDPRT")


class SolidWorks(Protocol):
    def new_part(self) -> swcom.DocInfo: ...
    def insert_curve(self, path: str, name: str) -> str: ...
    def insert_composite_curve(self, sources: Sequence[str], name: str) -> str: ...
    def insert_sketch_point(self, xyz_mm: Sequence[float], name: str) -> str: ...
    def tie_point_to_guide_end(self, sketch: str, guides: Sequence[str],
                               xyz_mm: Sequence[float]) -> dict: ...
    def guide_end_tangents(self, pairs: Sequence[Mapping[str, Any]],
                           xyz_mm: Sequence[float]) -> dict: ...
    def insert_boundary(self, direction1: Sequence[Mapping[str, Any]],
                        direction2: Sequence[Mapping[str, Any]], name: str,
                        picks: Mapping[str, Sequence[float]]) -> dict: ...
    def boundary_counts(self, name: str) -> dict: ...
    def whats_wrong(self) -> list: ...
    def body_census(self) -> dict: ...
    def export_artifact(self, path: str) -> dict: ...
    def save_copy(self, path: str) -> dict: ...
    def rebuild(self, force: bool = False) -> bool: ...
    def boundary_features(self) -> list[str]: ...


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def _read_file(path: Path) -> bytes:
    _require(path.is_file() and not path.is_symlink(), f"Expected a regular bundle file: {path}")
    return path.read_bytes()


def _load_bundle(folder: Path, with_documents: bool = False):
    """Verify the file inventory, provenance, and the supported recipe before CAD.

    Returns the plan, the manifest's SHA-256 and the curve bytes (and the parsed sidecars with_documents)."""
    manifest = _read_file(folder / MANIFEST)
    sums = json.loads(manifest)
    plan_bytes = _read_file(folder / PLAN)
    plan = json.loads(plan_bytes)
    try:
        files = plan["files"]
        _require(all(isinstance(name, str) and name and _portable_leaf(name, leaf)
                     for name, leaf in files.items()), "Invalid Boundary curve file map.")
        sidecars = {**SIDECARS, **{leaf: kind for leaf, kind in OPTIONAL_SIDECARS.items()
                                   if isinstance(sums, dict) and leaf in sums}}
        expected = set(files.values()) | set(sidecars)
        _require(isinstance(sums, dict) and set(sums) == expected
                 and {path.name for path in folder.iterdir()} == expected | {MANIFEST},
                 "Bundle files differ from the manifest inventory.")
        contents = {leaf: _read_file(folder / leaf) for leaf in expected}
        _require(contents[PLAN] == plan_bytes, "Boundary plan changed while reading the bundle.")
        for leaf, data in contents.items():
            _require(sha256(data).hexdigest() == sums[leaf], f"Bundle checksum mismatch: {leaf}")

        _require(isinstance(plan["frame"], dict) and plan["frame"]
                 and isinstance(plan["source"], dict), "Invalid Boundary provenance.")
        documents = {leaf: json.loads(contents[leaf]) for leaf in sidecars}
        for leaf, doc in documents.items():
            _require(doc["format"] == sidecars[leaf] and type(doc["version"]) is int
                     and doc["version"] == 1 and doc["units"] == "mm"
                     and doc["frame"] == plan["frame"] and doc["source"] == plan["source"],
                     f"Incompatible bundle metadata: {leaf}")
        report = documents["tip-report.json"]
        _require(report["passes"] is True and report["outcome"] == "ready",
                 "The tip report does not describe a ready bundle.")
        _validate_recipe(plan, documents["tip-point.json"], contents,
                         prefix=_feature_prefix(documents.get(OFFSET_REPORT)))
    except (AttributeError, KeyError, TypeError, IndexError) as exc:
        raise ValueError(f"Malformed Boundary bundle: {exc}") from exc
    loaded = plan, sha256(manifest).hexdigest(), {leaf: contents[leaf] for leaf in files.values()}
    return (*loaded, documents) if with_documents else loaded


INNER_PREFIX = "inner_"


def _feature_prefix(offset_report: Optional[dict]) -> str:
    """What a bundle's tip point and Boundary names start with: nothing for an outer bundle, "inner_" for one built
    beside its outer body, the depth's own ("in150_") for one built in its own part."""
    if offset_report is None:
        return ""
    beside = "outer_manifest_sha256" in offset_report
    prefix = offset_report.get("feature_prefix", INNER_PREFIX if beside else None)
    _require(isinstance(prefix, str) and (prefix == INNER_PREFIX if beside else bool(OWN_PREFIX.fullmatch(prefix))),
             "The offset report's feature prefix is not one of an inner body.")
    return prefix


def load_pair(outer: Path, inner: Optional[Path]):
    """Load the outer bundle and, with inner, the inner (offset) bundle built from it.

    An inner bundle whose offset report names an outer manifest is built only beside that outer one: the report must
    name this outer bundle's, be ready and record no refusal, and no feature name may be in both. An inner bundle that
    names none is built alone.
    """
    plan, digest, curves, documents = _load_bundle(outer, with_documents=True)
    if "outer_manifest_sha256" in documents.get(OFFSET_REPORT, ()):
        raise ValueError(f"{outer} is an inner (offset) bundle. Build it beside its outer bundle: "
                         "pass the outer bundle and --inner with this one.")
    if inner is None:
        _require(documents.get(OFFSET_REPORT, {}).get("refusals", []) == [],
                 "The inner bundle's offset report records a refusal.")
        return (plan, digest, curves), None
    _require(OFFSET_REPORT not in documents, f"{outer} is an inner body built in its own part: nothing goes beside it.")
    iplan, idigest, icurves, idocs = _load_bundle(inner, with_documents=True)
    report = idocs.get(OFFSET_REPORT)
    _require(report is not None, f"{inner} is not an inner (offset) bundle: it has no {OFFSET_REPORT}.")
    _require("outer_manifest_sha256" in report, f"{inner} is built in its own part, not beside an outer body: "
             "give it alone, without --inner.")
    try:
        _require(report["outer_manifest_sha256"] == digest,
                 "The inner bundle was built from another outer bundle (its offset report names outer manifest "
                 f"{report['outer_manifest_sha256'][:12]}..., this outer bundle's is {digest[:12]}...).")
        _require(report.get("refusals") == [] and idocs["tip-report.json"]["passes"] is True,
                 "The inner bundle's offset report records a refusal.")
        _require(isinstance(report["inward_offset_mm"], (int, float)) and report["inward_offset_mm"] > 0,
                 "The inner bundle's offset report has no inward offset.")
    except (KeyError, TypeError) as exc:
        raise ValueError(f"Malformed offset report: {exc}") from exc
    outer_names = {n.casefold() for n in [*plan["imports"], "tip_point", "tip_boundary",
                                          *(j["name"] for j in plan["joins"])]}
    inner_names = {n.casefold() for n in [*iplan["imports"], INNER_PREFIX + "tip_point",
                                          INNER_PREFIX + "tip_boundary", *(j["name"] for j in iplan["joins"])]}
    _require(not outer_names & inner_names, "The outer and inner bundles share feature names.")
    return (plan, digest, curves), (iplan, idigest, icurves, report)


def _validate_recipe(plan: dict, tip: dict, contents: Mapping[str, bytes], prefix: str = "") -> None:
    """Check the plan is the supported recipe. An inner (offset) bundle prefixes its tip point and Boundary and joins
    each profile from its two halves."""
    imports = plan["imports"]
    joins = plan["joins"]
    tangents, boundary, export, save, rebuild = plan["ops"]
    d1, d2 = boundary["d1"], boundary["d2"]
    _require(len(d1) > 1 and len(d2) > 0 and d1[-1] == {"point": True}
             and d1[-1]["point"] is True, "Expected profiles, a final tip point, and guides.")
    profiles = [item["curve"] for item in d1[:-1]]
    guides = [item["curve"] for item in d2]
    _require(plan["settings"] == _settings(len(d1), len(d2), prefix), "Unsupported Boundary settings.")
    _require(tangents == {"op": "tangents", "name": "tangents", "pairs": tangents["pairs"]}
             and boundary == {"op": "boundary", "name": prefix + "tip_boundary",
                              "d1": [{"curve": n} for n in profiles] + [{"point": True}],
                              "d2": [{"curve": n} for n in guides], "type": 1, "solid": True,
                              "merge": False, "marks": "indexed", "d1Tan": []}
             and boundary["solid"] is True and boundary["merge"] is False
             and [export, save, rebuild] == [
                 {"op": "export", "name": "export", "leaf": OUTPUTS[0]},
                 {"op": "save", "name": "save", "leaf": OUTPUTS[1]},
                 {"op": "rebuild", "name": "rebuild", "leaf": OUTPUTS[2]},
             ], "Unsupported Boundary operations.")
    pairs = tangents["pairs"]
    _require([pair["gated"] for pair in pairs] == [True, True, False]
             and all(type(pair["gated"]) is bool and pair["first"] != pair["second"]
                     and {pair["first"], pair["second"]} <= set(guides) for pair in pairs),
             "Invalid Boundary tangent pairs.")
    names = [*imports, prefix + "tip_point", prefix + "tip_boundary", *(join["name"] for join in joins)]
    _require(len({name.casefold() for name in names}) == len(names),
             "Boundary feature names must be distinct.")
    sections = profiles
    if joins:
        _require(profiles == [join["name"] for join in joins]
                 and all(len(join["curves"]) == 2 for join in joins),
                 "Invalid Boundary composite joins.")
        sections = [name for join in joins for name in join["curves"]]
    _require(imports == sections + guides and len(set(imports)) == len(imports)
             and set(imports) == set(plan["files"]), "Invalid Boundary curve inventory or order.")
    tip_row = plan["tip_row"].encode("ascii")
    _require(plan["tipCoincident"] is True and tip["name"] == prefix + "tip_point"
             and tip["row"] == plan["tip_row"] and tip["xyz_mm"] == plan["tip"]
             and _mm_row(tip_row) == plan["tip"], "Invalid coincident tip point.")
    picks = plan["picks"]
    _require(set(picks) == (set(profiles) if not joins else set()),
             "Invalid set of closed profile picks.")
    for name in imports:
        rows = contents[plan["files"][name]].splitlines()
        _require(len(rows) >= 2, f"Too few points in {name}.")
        if name in guides:
            _require(rows[-1] == tip_row, f"Guide {name} does not end at the written tip.")
        if name in picks:
            _require(rows[0] == rows[-1] and _mm_row(rows[0]) == picks[name],
                     f"Closed profile pick differs from the written curve: {name}")


def _body_signature(census: Mapping[str, Any]) -> tuple:
    return tuple(
        sorted(tuple(body[key] for key in ("faces", "edges", "vertices", "faults"))
               for body in census[kind])
        for kind in ("solid", "sheet")
    )


def _reserve_output(bundle: Path, folder: Path, inner: Optional[Path] = None) -> Path:
    target = folder.resolve()
    for source in (bundle, inner):
        _require(source is None or (target != source and source not in target.parents),
                 "The output directory must be outside the input bundle.")
    target.mkdir(parents=True, exist_ok=True)
    _require(not any(target.iterdir()), f"Output directory must be empty: {target}")
    return target


def _executor_hashes() -> dict:
    paths = (Path(__file__), Path(swcom.__file__))
    return {path.name: sha256(path.read_bytes()).hexdigest() for path in paths}


def _verify_artifact(path: Path, record: Mapping[str, Any]) -> None:
    digest = sha256()
    if Path(record["path"]) != path or path.is_symlink():
        raise swcom.SolidWorksError(f"Artifact path differs from the requested copy: {path}")
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
        size = handle.tell()
    if size <= 0 or record.get("bytes") != size or record.get("sha256") != digest.hexdigest():
        raise swcom.SolidWorksError(f"Artifact bytes differ from the recorded copy: {path}")


def _build_inner(sw: SolidWorks, plan: dict, curves: Mapping[str, bytes], folder: Path, record: dict,
                 checkpoint: Callable[[str], None]) -> dict:
    """Import the inner bundle's curves into the part holding the outer Boundary, tie its tip, insert its Boundary
    (no merge), and check the part now holds exactly two fault-free solids. Returns the census."""
    staged = Path(mkdtemp(prefix="inner-curves-", dir=folder))
    snapshot = record["curve_snapshot"] = {"path": str(staged), "sha256": {}}
    for leaf, data in curves.items():
        with (staged / leaf).open("xb") as handle:
            handle.write(data)
        snapshot["sha256"][leaf] = sha256(data).hexdigest()
    record["import_count"] = 0
    for name in plan["imports"]:
        leaf = plan["files"][name]
        _require(_read_file(staged / leaf) == curves[leaf], f"Staged inner curve changed: {leaf}")
        actual = sw.insert_curve(str(staged / leaf), name)
        _require(_read_file(staged / leaf) == curves[leaf], f"Staged inner curve changed during import: {leaf}")
        if actual != name:
            raise swcom.SolidWorksError(f"Curve name read back as {actual!r}, expected {name!r}.")
        record["import_count"] += 1
    record["join_count"] = 0
    for join in plan["joins"]:
        actual = sw.insert_composite_curve(join["curves"], join["name"])
        if actual != join["name"]:
            raise swcom.SolidWorksError(f"Composite name read back as {actual!r}, expected {join['name']!r}.")
        record["join_count"] += 1
    checkpoint(f"imported {record['import_count']} inner curves and joined {record['join_count']}")
    tangents, boundary = plan["ops"][:2]
    guides = [item["curve"] for item in boundary["d2"]]
    tip = plan["tip"]
    point_settings = plan["settings"]["tip_constraint"]
    point = sw.insert_sketch_point(tip, point_settings["name"])
    if point != point_settings["name"]:
        raise swcom.SolidWorksError("Inner tip sketch name did not match the plan.")
    constraint = record["tip_constraint"] = sw.tie_point_to_guide_end(point, guides, tip)
    if (constraint.get("method") != "relation" or constraint.get("passed") is not True
            or constraint.get("status_after") != point_settings["constrained_status"]
            or not math.dist(constraint["tip_mm"], tip) <= point_settings["tolerance_mm"]):
        raise swcom.SolidWorksError("The inner tip sketch failed the constraint or position check.")
    checkpoint("tied the inner tip with a coincident relation")
    row = {"op": "tangents", "name": INNER_PREFIX + "tangents"}
    record["ops"].append(row)
    row.update(sw.guide_end_tangents(tangents["pairs"], constraint["tip_mm"]))
    row = {"op": "boundary", "name": boundary["name"]}
    record["ops"].append(row)
    d1 = boundary["d1"][:-1] + [{"point": point}]
    try:
        row.update(sw.insert_boundary(d1, boundary["d2"], boundary["name"], plan["picks"]))
    except swcom.SolidWorksError as exc:
        if getattr(exc, "diagnostics", None) is not None:
            row.update(exc.diagnostics)
        raise
    if row.get("selection_complete") is not True:
        raise swcom.SolidWorksError("Inner Boundary selection failed or read back incomplete.")
    if row.get("features_added") == 0:
        raise swcom.SolidWorksError("SolidWorks would not build the inner Boundary")
    feature = row.get("feature", {})
    if (row.get("features_added") != 1 or feature.get("name") != boundary["name"]
            or feature.get("type") != "NetBlend" or feature.get("error") != 0):
        raise swcom.SolidWorksError("The inner Boundary feature failed its type, count, or error check.")
    readback = row["readback"] = sw.boundary_counts(boundary["name"])
    row["whats_wrong"] = sw.whats_wrong()
    census = row["bodies"] = sw.body_census()
    if (readback.get("d1_count") != len(d1) or readback.get("d2_count") != len(boundary["d2"])
            or [readback.get("d1_influence"), readback.get("d2_influence")]
            != plan["settings"]["boundary_readback"]["curve_influence"]
            or readback.get("merge_result") is not False):
        raise swcom.SolidWorksError("The inner Boundary definition did not match the plan.")
    solids, sheets = census.get("solid", []), census.get("sheet", [])
    faulty = [f"{body.get('name')} ({body.get('faults')} faults)" for body in solids if body.get("faults")]
    if len(solids) != 2 or sheets or faulty:
        raise swcom.SolidWorksError(
            "After the inner Boundary the part should hold the outer and the inner solid, both fault-free, and no "
            f"sheets; it holds {len(solids)} solids, {len(sheets)} sheets"
            + (f", and faulty bodies: {', '.join(faulty)}" if faulty else "") + ".")
    return census


def _remove_inner_features(sw: SolidWorks, outer_features: Sequence[str], record: dict,
                           checkpoint: Callable[[str], None]) -> None:
    """Delete every Boundary feature the failed inner phase added (rows of boundary_features not there before).

    Deleted rather than suppressed: a suppressed failed feature stays in the tree, keeps its error in the saved
    part and comes back with an unsuppress; deleting leaves the part as the outer build left it, plus the inner
    curves and tip sketch, which make no body. The receipt lists what was deleted."""
    before = set(outer_features)
    added = [row.split("|", 1)[0] for row in sw.boundary_features() if row not in before]
    deleted = record["deleted_features"] = []
    for name in added:
        sw.delete_feature(name)
        deleted.append(name)
    if deleted:
        checkpoint(f"deleted the failed inner feature(s) {', '.join(deleted)}")


def _run(attach: Callable[[], SolidWorks], plan: dict, bundle: Path, folder: Path,
         manifest_sha256: str, curves: Mapping[str, bytes], *,
         requested_pid: Optional[int] = None, inner: Optional[tuple] = None,
         inner_bundle: Optional[Path] = None) -> dict:
    """Build the outer Boundary and, given inner (its loaded bundle), the inner Boundary in the same part."""
    source = plan["source"]
    receipt = {
        "format": "wing-builder-single-boundary-receipt",
        "version": plan["version"],
        "units": plan["units"],
        "frame": plan["frame"],
        "source": source,
        "case_id": source.get("case_id", bundle.name),
        "manifest_sha256": manifest_sha256,
        "request_key": str(uuid4()),
        "executor": "airfoil_converter.swboundary",
        "executor_sha256": _executor_hashes(),
        "bundle_dir": str(bundle),
        "out_dir": str(folder),
        "completed": False,
        "ops": [],
        "log": [],
    }
    if requested_pid is not None:
        receipt["requested_pid"] = requested_pid
    path = folder / RECEIPT
    pending = folder / (RECEIPT + ".pending")
    # Reserve the receipt with exclusive creation before creating a SolidWorks part.
    with path.open("x", encoding="utf-8") as handle:
        json.dump(receipt, handle, indent=2, allow_nan=False)

    def checkpoint(message: str) -> None:
        receipt["log"].append(message)
        with pending.open("x", encoding="utf-8") as handle:
            json.dump(receipt, handle, indent=2, allow_nan=False)
        pending.replace(path)

    def start_op(op: dict) -> dict:
        row = {"op": op["op"], "name": op["name"]}
        receipt["ops"].append(row)
        return row

    row = None
    diagnostics_key = None
    try:
        receipt["stage"] = "attach"
        sw = attach()
        pid = getattr(sw, "pid", None)
        if pid is not None:
            receipt["solidworks_pid"] = pid
        checkpoint("attached to SolidWorks")
        receipt["stage"] = "stage_curves"
        staged = Path(mkdtemp(prefix="curves-", dir=folder))
        snapshot = receipt["curve_snapshot"] = {"path": str(staged), "sha256": {}}
        for leaf, data in curves.items():
            with (staged / leaf).open("xb") as handle:
                handle.write(data)
            snapshot["sha256"][leaf] = sha256(data).hexdigest()
        checkpoint("staged the verified curve bytes for SolidWorks")

        receipt["stage"] = "create_part"
        part = sw.new_part()
        receipt["title"] = part.title
        receipt["document_path"] = part.path
        if not part.is_part or part.path:
            raise swcom.SolidWorksError("Expected a new untitled part.")
        checkpoint("created an untitled part")

        receipt["stage"] = "build"
        timer = perf_counter()
        receipt["import_count"] = 0
        for name in plan["imports"]:
            leaf = plan["files"][name]
            staged_curve = staged / leaf
            _require(_read_file(staged_curve) == curves[leaf], f"Staged curve changed: {leaf}")
            actual = sw.insert_curve(str(staged_curve), name)
            _require(_read_file(staged_curve) == curves[leaf], f"Staged curve changed during import: {leaf}")
            if actual != name:
                raise swcom.SolidWorksError(f"Curve name read back as {actual!r}, expected {name!r}.")
            receipt["import_count"] += 1
        receipt["import_seconds"] = perf_counter() - timer
        receipt["import_seconds_per_curve"] = receipt["import_seconds"] / receipt["import_count"]
        checkpoint(f"imported {receipt['import_count']}")
        receipt["join_count"] = 0
        for join in plan["joins"]:
            name = join["name"]
            actual = sw.insert_composite_curve(join["curves"], name)
            if actual != name:
                raise swcom.SolidWorksError(f"Composite name read back as {actual!r}, expected {name!r}.")
            receipt["join_count"] += 1
        checkpoint(f"joined {receipt['join_count']}")

        tangents, boundary, export, save, rebuild = plan["ops"]
        guides = [item["curve"] for item in boundary["d2"]]
        tip = plan["tip"]
        point_settings = plan["settings"]["tip_constraint"]
        point = sw.insert_sketch_point(tip, point_settings["name"])
        if point != point_settings["name"]:
            raise swcom.SolidWorksError("Tip sketch name did not match the plan.")
        diagnostics_key = "tip_constraint"
        constraint = sw.tie_point_to_guide_end(point, guides, tip)
        receipt["tip_constraint"] = constraint
        if (constraint.get("method") != "relation" or constraint.get("passed") is not True
                or constraint.get("status_after") != point_settings["constrained_status"]
                or not math.dist(constraint["tip_mm"], tip) <= point_settings["tolerance_mm"]):
            raise swcom.SolidWorksError("The tip sketch failed the constraint or position check.")
        diagnostics_key = None
        checkpoint("tied the tip with a coincident relation")

        row = start_op(tangents)
        row.update(sw.guide_end_tangents(tangents["pairs"], constraint["tip_mm"]))
        checkpoint("read native guide tangents")

        row = start_op(boundary)
        d1 = boundary["d1"][:-1] + [{"point": point}]
        d2 = boundary["d2"]
        name = boundary["name"]
        checkpoint("starting Boundary selection and insertion")
        row.update(sw.insert_boundary(d1, d2, name, plan["picks"]))
        if row.get("selection_complete") is not True:
            raise swcom.SolidWorksError("Boundary selection failed or read back incomplete.")
        if row.get("features_added") == 0:
            raise swcom.SolidWorksError("SolidWorks would not build the Boundary")
        feature = row.get("feature", {})
        if (row.get("features_added") != 1 or feature.get("name") != name
                or feature.get("type") != "NetBlend" or feature.get("error") != 0):
            raise swcom.SolidWorksError("The Boundary feature failed its type, count, or error check.")
        readback = row["readback"] = sw.boundary_counts(name)
        row["whats_wrong"] = sw.whats_wrong()
        as_built = row["bodies"] = sw.body_census()
        if (readback.get("d1_count") != len(d1) or readback.get("d2_count") != len(d2)
                or [readback.get("d1_influence"), readback.get("d2_influence")]
                != plan["settings"]["boundary_readback"]["curve_influence"]
                or readback.get("merge_result") is not False):
            raise swcom.SolidWorksError("The Boundary definition did not match the plan.")
        if not any(as_built[kind] for kind in ("solid", "sheet")):
            raise swcom.SolidWorksError("The Boundary has no body to export.")
        if OWN_PREFIX.match(name):
            row["shape"] = _require_one_solid(as_built, plan["expected_body"], len(plan["joins"]))
        receipt["netblend_features"] = sw.boundary_features()
        checkpoint("read the Boundary feature and its as-built bodies")

        if inner is not None:
            iplan, idigest, icurves, ireport = inner
            record = receipt["inner"] = {
                "manifest_sha256": idigest, "bundle_dir": str(inner_bundle),
                "inward_offset_mm": ireport["inward_offset_mm"], "outcome": "pending", "ops": [],
            }
            # An inner failure is the inner's: it is recorded on the inner's rows, never on the outer's.
            row, diagnostics_key = None, None
            outer_bodies, outer_features = as_built, sw.boundary_features()
            try:
                as_built = _build_inner(sw, iplan, icurves, folder, record, checkpoint)
            except Exception as exc:          # SolidWorks refusals, failed checks, raw COM errors alike
                record["outcome"] = "refused"
                record["error"] = f"{exc}" if isinstance(exc, (swcom.SolidWorksError, ValueError)) \
                    else f"{type(exc).__name__}: {exc}"
                if record["ops"]:
                    record["ops"][-1]["error"] = record["error"]
                if getattr(exc, "diagnostics", None) is not None:
                    record["diagnostics"] = exc.diagnostics
                _remove_inner_features(sw, outer_features, record, checkpoint)
                after = record["bodies_after"] = sw.body_census()
                if (_body_signature(after) != _body_signature(outer_bodies)
                        or sw.boundary_features() != outer_features):
                    raise swcom.SolidWorksError(
                        f"The inner Boundary failed ({record['error']}) and the part's bodies or Boundary features "
                        "are no longer the outer's alone after removing it; nothing was exported. Build the outer "
                        "bundle alone to get its body.") from exc
                checkpoint(f"the inner Boundary was refused ({record['error']}); the outer body stays alone and "
                           "is exported and saved")
            else:
                record["outcome"] = "built"
                receipt["netblend_features"] = sw.boundary_features()
                checkpoint("built the inner Boundary in the same part: two solid bodies")

        row = start_op(export)
        diagnostics_key = "export"
        exported = row["export"] = sw.export_artifact(str(folder / export["leaf"]))
        if exported.get("passed") is not True:
            raise swcom.SolidWorksError("STEP export failed.")
        diagnostics_key = None
        row["bodies"] = sw.body_census()
        checkpoint("exported the as-built STEP")

        row = start_op(save)
        diagnostics_key = "save"
        native = row["save"] = sw.save_copy(str(folder / save["leaf"]))
        if native.get("passed") is not True:
            raise swcom.SolidWorksError("Native part copy failed.")
        diagnostics_key = None
        checkpoint("saved the as-built SolidWorks copy")

        row = start_op(rebuild)
        timer = perf_counter()
        row["ok"] = sw.rebuild(force=True)
        row["seconds"] = perf_counter() - timer
        rebuilt = row["bodies"] = sw.body_census()
        row["whats_wrong"] = sw.whats_wrong()
        row["census_changed"] = _body_signature(as_built) != _body_signature(rebuilt)
        _verify_artifact(folder / export["leaf"], exported)
        _verify_artifact(folder / save["leaf"], native)
        if receipt["executor_sha256"] != _executor_hashes():
            raise swcom.SolidWorksError("The Converter executor changed during the run.")
        if not row["ok"] or row["census_changed"]:
            raise swcom.SolidWorksError("The Boundary did not survive a forced rebuild with the same census.")
        receipt["completed"] = True
        receipt["stage"] = "complete"
        checkpoint("read the rebuilt part and verified the as-built artifacts")
    except Exception as exc:
        receipt["completed"] = False
        diagnostics = getattr(exc, "diagnostics", None)
        if diagnostics_key == "tip_constraint":
            receipt["outcome"] = "NOT BUILT: tip sketch"
            if diagnostics is not None:
                receipt["tip_constraint"] = diagnostics
        if row is not None:
            if diagnostics is not None:
                if diagnostics_key is None:
                    row.update(diagnostics)
                else:
                    row[diagnostics_key] = diagnostics
            row["error"] = str(exc)
        receipt["error"] = str(exc)
        checkpoint(f"stopped: {exc}")
        raise
    return receipt


def cut_body(expected: Mapping[str, int], sections: int) -> dict:
    """The planned solid cut across at every one of its sections, as SolidWorks may return it: each skin face is then one
    face from section to section and one to the tip, 63 faces, 124 edges and 63 vertices for 31 sections of two halves."""
    return {"faces": (expected["faces"] - 1) * sections + 1, "edges": expected["edges"] * sections,
            "vertices": (expected["vertices"] - 1) * sections + 1}


def _require_one_solid(census: Mapping[str, Any], expected: Mapping[str, int], sections: int) -> str:
    """An inner body in its own part is one fault-free solid with the planned faces, edges and vertices, or with those of
    the same solid cut at every section. Returns which of the two; whether the cuts are smooth is step_check's to say."""
    solids, sheets = census.get("solid", []), census.get("sheet", [])
    cut = cut_body(expected, sections)
    if len(solids) == 1 and not sheets and not solids[0].get("faults"):
        for counts, shape in ((expected, "as planned"), (cut, "cut at every section: tip.step_check must find the seams "
                                                              "smooth in the STEP")):
            if all(solids[0].get(key) == count for key, count in counts.items()):
                return shape
    raise swcom.SolidWorksError(f"The inner body should be one fault-free solid with {dict(expected)}, or {cut} if cut "
                                f"at every section; the part holds solids {solids} and {len(sheets)} sheets.")


def load_set(folder: Path) -> list:
    """The bundles of a set of inner bodies: (folder name, bundle folder, plan, manifest digest, curves) for each."""
    parent = json.loads(_read_file(folder / SET))
    try:
        _require(parent["format"] == SET_FORMAT and type(parent["version"]) is int and parent["version"] == 1
                 and parent["units"] == "mm", f"Not a version 1 set of inner bodies: {folder / SET}")
        _require(len(parent["bodies"]) > 0, "The set holds no inner body: every depth was refused.")
        loaded = []
        for body in parent["bodies"]:
            name = body["folder"]
            _require(isinstance(name, str) and bool(OWN_PREFIX.fullmatch(name + "_")), f"Invalid body folder: {name!r}")
            (plan, digest, curves), _ = load_pair(folder / name, None)
            _require(digest == body["manifest_sha256"], f"{name} is not the bundle its set was made with.")
            loaded.append((name, folder / name, plan, digest, curves))
    except (KeyError, TypeError, AttributeError) as exc:
        raise ValueError(f"Malformed set of inner bodies: {exc}") from exc
    return loaded


def build_set(attach: Callable[[], SolidWorks], folder: Path, out: Path, *, requested_pid: Optional[int] = None) -> dict:
    """Build every body of a set in its own new part, each into its own folder under out. All bundles are checked before
    the first is built, and a body that fails is recorded and does not stop the rest. Returns the set's receipt."""
    folder = Path(folder).resolve()
    loaded = load_set(folder)
    out = _reserve_output(folder, Path(out))
    receipt = {"format": "airfoil-converter-inner-bodies-receipt", "version": 1, "set_dir": str(folder),
               "manifest_sha256": sha256(_read_file(folder / SET)).hexdigest(), "bodies": []}
    for name, bundle, plan, digest, curves in loaded:
        target = out / name
        target.mkdir()
        entry = {"folder": name, "receipt": f"{name}/{RECEIPT}", "built": False}
        receipt["bodies"].append(entry)
        try:
            _run(attach, plan, bundle, target, digest, curves, requested_pid=requested_pid)
            entry["built"] = True
        except Exception as exc:                  # a refusal, a failed check or a raw COM error: this body's alone
            entry["error"] = f"{type(exc).__name__}: {exc}"
        (out / SET_RECEIPT).write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    return receipt


def build_boundary(sw: SolidWorks, plan: Path, folder: Path, inner: Optional[Path] = None) -> dict:
    """Build from a bundle's boundary-plan.json and write the receipt under folder; with inner (an inner bundle's
    folder), build its Boundary in the same part after the outer one."""
    plan = Path(plan)
    _require(plan.name == PLAN, f"Expected {PLAN}: {plan}")
    bundle = plan.parent.resolve()
    inner_bundle = Path(inner).resolve() if inner is not None else None
    (verified, digest, curves), loaded_inner = load_pair(bundle, inner_bundle)
    out = _reserve_output(bundle, Path(folder), inner_bundle)
    return _run(lambda: sw, verified, bundle, out, digest, curves, inner=loaded_inner, inner_bundle=inner_bundle)


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path, help="directory containing the verified tip bundle, or a set of inner "
                                                  "bodies")
    parser.add_argument("--out", type=Path, required=True, help="new or empty output directory")
    parser.add_argument("--pid", type=int, help="exact running SolidWorks process ID")
    parser.add_argument("--inner", type=Path,
                        help="an inner (offset) bundle built from this one: its Boundary goes in the same part")
    args = parser.parse_args(argv)
    if args.pid is not None and args.pid <= 0:
        parser.error("--pid must be a positive process ID")
    if (args.bundle / SET).is_file():
        if args.inner is not None:
            parser.error("--inner takes a single outer bundle, not a set of inner bodies")
        attach = partial(swcom.connect, pid=args.pid, require_single=True)
        try:
            receipt = build_set(attach, args.bundle, args.out, requested_pid=args.pid)
        except (ValueError, OSError) as exc:
            print(f"Inner bodies not built: {exc}", file=sys.stderr)
            return 1
        failed = [body for body in receipt["bodies"] if not body["built"]]
        for body in failed:
            print(f"{body['folder']} was not built: {body['error']}", file=sys.stderr)
        print(args.out.resolve() / SET_RECEIPT)
        return 0 if not failed else 3 if len(failed) < len(receipt["bodies"]) else 1
    try:
        bundle = args.bundle.resolve()
        inner_bundle = args.inner.resolve() if args.inner is not None else None
        (plan, digest, curves), inner = load_pair(bundle, inner_bundle)
        folder = _reserve_output(bundle, args.out, inner_bundle)
        attach = partial(swcom.connect, pid=args.pid, require_single=True)
        receipt = _run(attach, plan, bundle, folder, digest, curves, requested_pid=args.pid, inner=inner,
                       inner_bundle=inner_bundle)
    except Exception as exc:
        print(f"Boundary build failed: {exc}", file=sys.stderr)
        return 1
    print(folder / RECEIPT)
    if inner is not None and receipt["inner"]["outcome"] != "built":
        print(f"The inner Boundary was refused: {receipt['inner'].get('error')}. The outer body was built, "
              "exported and saved alone.", file=sys.stderr)
        return 3
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
