"""Build one native SolidWorks Boundary from an Airfoil Converter tip bundle."""

from __future__ import annotations

import argparse
import json
import math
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
OPTIONAL_SIDECARS = {"offset-report.json": "airfoil-converter-tip-offset-report"}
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


def _load_bundle(folder: Path) -> tuple[dict, str, dict[str, bytes]]:
    """Verify the file inventory, provenance, and the supported recipe before CAD."""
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
                         prefix="inner_" if "offset-report.json" in documents else "")
    except (AttributeError, KeyError, TypeError, IndexError) as exc:
        raise ValueError(f"Malformed Boundary bundle: {exc}") from exc
    return plan, sha256(manifest).hexdigest(), {leaf: contents[leaf] for leaf in files.values()}


def _validate_recipe(plan: dict, tip: dict, contents: Mapping[str, bytes], prefix: str = "") -> None:
    """Check the plan is the supported recipe. An inner (offset) bundle prefixes its tip point and Boundary with
    "inner_" and may join three curves per profile (halves and a blunt trailing-edge line)."""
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
                 and all(len(join["curves"]) == 2 or (prefix and len(join["curves"]) == 3) for join in joins),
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


def _reserve_output(bundle: Path, folder: Path) -> Path:
    target = folder.resolve()
    _require(target != bundle and bundle not in target.parents,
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


def _run(attach: Callable[[], SolidWorks], plan: dict, bundle: Path, folder: Path,
         manifest_sha256: str, curves: Mapping[str, bytes], *,
         requested_pid: Optional[int] = None) -> dict:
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
        receipt["netblend_features"] = sw.boundary_features()
        checkpoint("read the Boundary feature and its as-built bodies")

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


def build_boundary(sw: SolidWorks, plan: Path, folder: Path) -> dict:
    """Build from a bundle's boundary-plan.json and write the receipt under folder."""
    plan = Path(plan)
    _require(plan.name == PLAN, f"Expected {PLAN}: {plan}")
    bundle = plan.parent.resolve()
    verified, digest, curves = _load_bundle(bundle)
    return _run(lambda: sw, verified, bundle, _reserve_output(bundle, Path(folder)), digest, curves)


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path, help="directory containing the verified tip bundle")
    parser.add_argument("--out", type=Path, required=True, help="new or empty output directory")
    parser.add_argument("--pid", type=int, help="exact running SolidWorks process ID")
    args = parser.parse_args(argv)
    if args.pid is not None and args.pid <= 0:
        parser.error("--pid must be a positive process ID")
    try:
        bundle = args.bundle.resolve()
        plan, digest, curves = _load_bundle(bundle)
        folder = _reserve_output(bundle, args.out)
        attach = partial(swcom.connect, pid=args.pid, require_single=True)
        _run(attach, plan, bundle, folder, digest, curves, requested_pid=args.pid)
    except Exception as exc:
        print(f"Boundary build failed: {exc}", file=sys.stderr)
        return 1
    print(folder / RECEIPT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
