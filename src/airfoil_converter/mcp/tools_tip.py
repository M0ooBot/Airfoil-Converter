"""MCP input and publication for a single Boundary curve bundle."""

from __future__ import annotations

import glob
import json
import os
import re
import shutil
import stat
import tempfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Union

from .. import store, writer
from ..export import InputError, wing_base
from .server import PathError, Project, Refused, ServerContext, add_tool
from .tools_profile import may_replace

_MANIFEST = "SHA256SUMS.json"
_PLAN = "boundary-plan.json"
_REPORT = "tip-report.json"
_TIP = "tip-point.json"
_STATIONS = "stations.json"
_JSON_FILES = {_PLAN, _REPORT, _TIP, _STATIONS}
_OFFSET = "offset-report.json"   # an inner (offset) bundle only
_DIGEST = re.compile(r"[0-9a-f]{64}")
_CURVE = re.compile(r'[^<>:"/\\|?*\x00-\x1f\x7f]+\.sldcrv')
_DEVICES = re.compile(r"(?:CON|PRN|AUX|NUL|CONIN\$|CONOUT\$|COM[1-9¹²³]|LPT[1-9¹²³])", re.IGNORECASE)

ObjectArg = Union[Dict[str, Any], str]


def _core():
    # The server and other tools also run when installed with the mcp extra alone.
    try:
        from ..tip import build
    except ModuleNotFoundError as exc:
        if exc.name not in {"numpy", "scipy"}:
            raise
        raise Refused('Tip tools need NumPy and SciPy. Install the "tip" extra with '
                      'python -m pip install ".[tip]".') from None
    return build


def _regular_file(path: Path, label: str) -> bool:
    """Check the resolved path before a read, allowing an absent file."""
    try:
        mode = path.stat().st_mode
    except FileNotFoundError:
        return False
    if not stat.S_ISREG(mode):
        raise PathError(f"{label} is not a regular file.")
    return True


def _input(ctx: ServerContext, value: Any, what: str, sources: List[str]) -> Any:
    if not isinstance(value, str):
        return value
    source = ctx.readable(value, what)
    if not _regular_file(Path(source), f"{what} {ctx.show(source)}"):
        raise PathError(f"{what} {ctx.show(source)} is not there.")
    sources.append(source)
    try:
        with open(source, encoding="utf-8") as handle:
            return json.load(handle)
    except ValueError as exc:
        raise InputError(f"{what} {ctx.show(source)} is not valid JSON: {exc}.") from None


def _digest_map(body: bytes, base: str) -> Dict[str, str]:
    def unique(entries):
        result = dict(entries)
        if len(entries) != len(result):
            raise ValueError("Duplicate entry in the tip manifest.")
        return result

    entries = json.loads(body, object_pairs_hook=unique)
    if not isinstance(entries, dict) or not _JSON_FILES <= entries.keys():
        raise ValueError("The tip manifest is missing required files.")
    curves = entries.keys() - _JSON_FILES - {_OFFSET}
    if not curves or any(
        not _CURVE.fullmatch(leaf) or not leaf.startswith(base + "_")
        or _DEVICES.fullmatch(leaf.split(".", 1)[0].rstrip(" "))
        for leaf in curves
    ) or len({leaf.casefold() for leaf in entries}) != len(entries):
        raise ValueError("The tip manifest has an invalid or duplicate curve filename.")
    if any(not isinstance(digest, str) or not _DIGEST.fullmatch(digest)
           for digest in entries.values()):
        raise ValueError("The tip manifest has an invalid SHA-256 digest.")
    return entries


def _features(base: str, entries: Dict[str, str], report: bytes, plan: bytes) -> List[str]:
    report_doc = json.loads(report)
    if (not isinstance(report_doc, dict)
            or report_doc.get("format") != "airfoil-converter-tip-report"
            or report_doc.get("version") != 1 or report_doc.get("units") != "mm"
            or report_doc.get("name") != base):
        raise ValueError("The tip report does not identify this tip.")
    plan_doc = json.loads(plan)
    if (not isinstance(plan_doc, dict)
            or plan_doc.get("format") != "airfoil-converter-boundary-plan"
            or plan_doc.get("version") != 1 or plan_doc.get("units") != "mm"):
        raise ValueError("The bundle does not contain a Boundary plan.")
    files, joins = plan_doc.get("files"), plan_doc.get("joins")
    if (not isinstance(files, dict) or not isinstance(joins, list)
            or any(leaf != f"{feature}.sldcrv" for feature, leaf in files.items())
            or set(files.values()) != entries.keys() - _JSON_FILES - {_OFFSET}):
        raise ValueError("The Boundary plan and manifest list different curve files.")
    # An inner bundle names its tip point and Boundary inner_tip_point and inner_tip_boundary.
    prefix = "inner_" if _OFFSET in entries else ""
    names = list(files) + [prefix + "tip_point", prefix + "tip_boundary"]
    for join in joins:
        if not isinstance(join, dict) or not isinstance(join.get("name"), str):
            raise ValueError("The Boundary plan has an invalid composite name.")
        names.append(join["name"])
    return names


def _read_existing(path: Path) -> Optional[bytes]:
    return path.read_bytes() if _regular_file(path, f"The output {path.name}") else None


def _previous(ctx: ServerContext, out: str, base: str) -> Dict[str, str]:
    """Read ownership only from a manifest bound to this tip's report and plan."""
    path = Path(out) / _MANIFEST
    body = _read_existing(path)
    if body is None:
        return {}
    try:
        entries = _digest_map(body, base)
        metadata = [path.with_name(leaf) for leaf in (_REPORT, _PLAN)]
        ctx.check_targets([str(file) for file in metadata])
        report, plan = [_read_existing(file) for file in metadata]
        if any(body is None or writer.sha256_hex(body) != entries[file.name]
               for file, body in zip(metadata, (report, plan))):
            return {}
        _features(base, entries, report, plan)
    except (ValueError, FileNotFoundError):
        return {}
    return entries


def _project_targets(ctx: ServerContext, out: str, project: Optional[Project],
                     features: Sequence[str]) -> List[str]:
    sidecars = sorted(glob.glob(os.path.join(glob.escape(out), "*" + store.SIDECAR_SUFFIX)))
    if project is not None:
        sidecars.append(project.sidecar_path)
    reserved = []
    folded = {feature.casefold() for feature in features}
    for path in dict.fromkeys(sidecars):
        path = ctx.readable(path, "project record")
        if not _regular_file(Path(path), f"The project record {ctx.show(path)}"):
            continue
        sidecar = store.load(path, move_aside=False)
        if sidecar is None:
            continue
        reserved.append(path)
        for feature in sidecar.all_feature_names():
            if feature.casefold() in folded:
                raise InputError(f"{feature} already belongs to a project in {ctx.show(path)}. "
                                 "Give the tip another name or use another folder.")
        part = ctx.resolved(sidecar.part_path)
        if part:
            reserved.append(part)
        for record in sidecar.records():
            for curve in record.curves:
                path = ctx.resolved(curve.file)
                if path:
                    reserved.append(path)
    return reserved


def _commit_bundle(ctx: ServerContext, out: str, changes: Dict[str, bytes],
                   retired: Sequence[str]) -> None:
    if not changes and not retired:
        return
    # Same filesystem as the destination, so each replacement is atomic. Stage
    # both the new bytes and rollback copies before replacing any existing file.
    folder = Path(out)
    parent = folder
    while not parent.is_dir():
        parent = parent.parent
    stage = Path(tempfile.mkdtemp(prefix=".tip-stage-", dir=parent))
    preserve = False
    try:
        new = stage / "new"
        new.mkdir()
        for leaf, body in changes.items():
            ctx.write_file(str(new / leaf), body)
        if not folder.exists():
            ctx.output_folder(str(folder.parent))
            os.replace(new, folder)
            return

        old = stage / "old"
        old.mkdir()
        order = [leaf for leaf in changes if leaf != _MANIFEST] + list(retired)
        if _MANIFEST in changes:
            order.append(_MANIFEST)
        for leaf in order:
            target = folder / leaf
            if target.exists():
                shutil.copy2(target, old / leaf)

        applied = []
        try:
            for leaf in order:
                target = folder / leaf
                if leaf in changes:
                    os.replace(new / leaf, target)
                else:
                    target.unlink()
                applied.append(leaf)
        except OSError as publish_error:
            failed = []
            for leaf in reversed(applied):
                target, backup = folder / leaf, old / leaf
                try:
                    if backup.exists():
                        os.replace(backup, target)
                    else:
                        target.unlink(missing_ok=True)
                except OSError:
                    failed.append(leaf)
            if failed:
                preserve = True
                backups = [leaf for leaf in failed if (old / leaf).exists()]
                added = [leaf for leaf in failed if leaf not in backups]
                steps = []
                if backups:
                    steps.append(f"Restore {', '.join(backups)} from {ctx.show(str(old))}.")
                if added:
                    steps.append(f"Remove the newly written {', '.join(added)}.")
                raise Refused(
                    f"Tip publication failed: {publish_error}. Rollback in {ctx.show(out)} is "
                    f"incomplete. {' '.join(steps)} Retry after restoring these files."
                ) from publish_error
            raise
    finally:
        if not preserve:
            shutil.rmtree(stage)


def _publish_tip(ctx: ServerContext, name: str, bundle: Dict[str, bytes],
                 folder: Optional[str], project: Optional[str] = None, overwrite: bool = False,
                 *, reserved: Sequence[str] = ()) -> Dict[str, Any]:
    """Publish validated output from the core. Used by the MCP tool after D1 validation.

    Acceptance can publish its already-built k=1 fixture here without relaxing
    the public tools' supported-envelope check.
    """
    base = wing_base(name)
    try:
        entries = _digest_map(bundle[_MANIFEST], base)
        if (bundle.keys() - {_MANIFEST} != entries.keys()
                or any(writer.sha256_hex(bundle[leaf]) != digest
                       for leaf, digest in entries.items())):
            raise ValueError("The tip bundle does not match its SHA-256 manifest.")
        features = _features(base, entries, bundle[_REPORT], bundle[_PLAN])
        stations = json.loads(bundle[_STATIONS])
        plan = json.loads(bundle[_PLAN])
        if (not isinstance(stations, dict)
                or stations.get("format") != "airfoil-converter-tip-stations"
                or type(stations.get("version")) is not int or stations["version"] != 1
                or stations.get("units") != "mm"
                or not isinstance(stations.get("frame"), dict)
                or not isinstance(stations.get("source"), dict)
                or any(stations[key] != plan.get(key) for key in ("frame", "source"))
                or not isinstance(stations.get("stations"), list)):
            raise ValueError("The bundle has an invalid tip stations record.")
    except (KeyError, ValueError) as exc:
        raise Refused(f"Cannot publish an invalid tip bundle: {exc}") from None

    with ctx.lock:
        proj = None
        if project is not None:
            part = ctx.writable(project, "project")
            record = ctx.writable(store.sidecar_path(part), "project record")
            _regular_file(Path(record), f"The project record {ctx.show(record)}")
            proj = ctx.open_project(part, read_only=True)
        default = os.path.dirname(proj.part_path) if proj is not None else ctx.workspace
        out = ctx.output_folder(folder if folder is not None else default, make=False)
        paths = {leaf: str(Path(out) / leaf) for leaf in bundle}
        ctx.check_targets(list(paths.values()), reserved=reserved)
        prior = _previous(ctx, out, base)
        stale = prior.keys() - entries.keys()
        protected = list(reserved) + _project_targets(
            ctx, out, proj, features + [Path(leaf).stem for leaf in stale]
        )
        if proj is not None:
            protected.append(proj.part_path)
        ctx.check_targets(list(paths.values()), reserved=protected)
        changes = {}
        for leaf, path in paths.items():
            current = _read_existing(Path(path))
            own = bool(prior) if leaf == _MANIFEST else (
                current is not None and prior.get(leaf) == writer.sha256_hex(current)
            )
            if not own:
                may_replace(ctx, path, None, overwrite)
            if current != bundle[leaf]:
                changes[leaf] = bundle[leaf]

        # Only retire old curve files whose current contents still match our
        # previous manifest. Never remove an edited or unrelated file.
        retired = []
        for leaf in stale:
            path = Path(out) / leaf
            ctx.check_targets([str(path)], reserved=protected)
            previous = _read_existing(path)
            if previous is not None and writer.sha256_hex(previous) == prior[leaf]:
                retired.append(leaf)
        _commit_bundle(ctx, out, changes, sorted(retired))

    result = {
        "name": base,
        "folder": ctx.show(out),
        "manifest": ctx.show(paths[_MANIFEST]),
        "boundary_plan": ctx.show(paths[_PLAN]),
        "tip_report": ctx.show(paths[_REPORT]),
        "tip_point": ctx.show(paths[_TIP]),
        "stations": ctx.show(paths[_STATIONS]),
        "curve_count": len(entries) - len(_JSON_FILES) - (_OFFSET in entries),
        "changed_files": len(changes),
        "retired_curves": len(retired),
    }
    if _OFFSET in entries:
        result["offset_report"] = ctx.show(paths[_OFFSET])
    return result


def plan(ctx: ServerContext, law_source: ObjectArg, settings: ObjectArg) -> Dict[str, Any]:
    """Validate and plan under the public supported envelope."""
    sources: List[str] = []
    with ctx.lock:
        source = _input(ctx, law_source, "cap law source", sources)
        options = _input(ctx, settings, "tip settings", sources)
    try:
        return _core().plan_tip(source, options, supported=True)
    except ValueError as exc:
        raise Refused(str(exc)) from None


def _offset_option(offset: Any) -> Dict[str, Any]:
    if not isinstance(offset, dict) or not set(offset) <= {"inward_mm", "folder"} or "inward_mm" not in offset:
        raise InputError('offset must be an object {"inward_mm": d, "folder": optional folder}.')
    inward = offset["inward_mm"]
    if isinstance(inward, bool) or not isinstance(inward, (int, float)) or not inward > 0 or inward == float("inf"):
        raise InputError("offset inward_mm must be a distance above 0 mm.")
    if "folder" in offset and not isinstance(offset["folder"], str):
        raise InputError("offset folder must be a folder path.")
    return offset


def _nested(first: str, second: str) -> bool:
    first, second = os.path.realpath(first), os.path.realpath(second)
    return os.path.commonpath([first, second]) in (first, second)


def _retire_inner(ctx: ServerContext, out: str, base: str, project: Optional[str] = None) -> List[str]:
    """Remove a previous inner bundle's own files and its manifest, so a bundle built at another offset cannot be
    picked up after this offset was refused. As _publish_tip does, a file is ours only if it still matches the
    manifest, and a file a project record names is never touched; when a project owns one of the bundle's
    features, every curve stays and only the manifest goes."""
    if not out or not os.path.isdir(out):
        return []
    with ctx.lock:
        prior = _previous(ctx, out, base)
        if not prior:
            return []
        proj = None
        if project is not None:
            proj = ctx.open_project(ctx.writable(project, "project"), read_only=True)
        features = [Path(leaf).stem for leaf in prior if leaf.endswith(".sldcrv")]
        try:
            protected = {os.path.realpath(p) for p in _project_targets(ctx, out, proj, features)}
        except InputError:
            protected = None
        removed = []
        for leaf, digest in prior.items():
            path = Path(out) / leaf
            if protected is None or os.path.realpath(path) in protected:
                continue
            ctx.check_targets([str(path)])
            body = _read_existing(path)
            if body is not None and writer.sha256_hex(body) == digest:
                path.unlink()
                removed.append(leaf)
        manifest = Path(out) / _MANIFEST
        ctx.check_targets([str(manifest)])
        manifest.unlink()
        removed.append(_MANIFEST)
    return removed


def build(ctx: ServerContext, name: str, wing_stations: ObjectArg, law_source: ObjectArg,
          settings: ObjectArg, folder: Optional[str] = None, project: Optional[str] = None,
          overwrite: bool = False, offset: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """Build under the public supported envelope and publish in the workspace.

    With offset, also build the inner body offset inward by offset["inward_mm"] and publish it in
    offset["folder"] (default: the outer folder with "-inner" appended). The two folders must be apart, neither
    inside the other. A refused offset publishes only the outer bundle, says why, and retires an inner bundle
    left in the inner folder by an earlier build.
    """
    sources: List[str] = []
    if offset is not None:
        offset = _offset_option(offset)
    with ctx.lock:
        stations = _input(ctx, wing_stations, "wing stations", sources)
        source = _input(ctx, law_source, "cap law source", sources)
        options = _input(ctx, settings, "tip settings", sources)
        if folder is not None:
            ctx.output_folder(folder, make=False)
        inner_folder = inner_out = None
        if offset is not None:
            default = (os.path.dirname(ctx.writable(project, "project")) if project is not None
                       else ctx.workspace)
            outer_out = ctx.output_folder(folder if folder is not None else default, make=False)
            if "folder" in offset:
                inner_folder = offset["folder"]
            elif folder is not None and os.path.normpath(folder) not in (os.curdir, os.sep):
                inner_folder = os.path.normpath(folder) + "-inner"
            else:
                raise Refused("An offset needs its own folder: give folder for the outer bundle (its inner "
                              "bundle goes beside it with -inner appended; not the workspace itself) or "
                              "offset.folder outside the outer one.")
            inner_out = ctx.output_folder(inner_folder, make=False)
            if _nested(inner_out, outer_out):
                raise Refused(f"The inner bundle's folder {ctx.show(inner_out)} must not be the outer bundle's "
                              f"folder {ctx.show(outer_out)}, inside it, or contain it.")
    core = _core()
    inner = refusal = None
    with tempfile.TemporaryDirectory(prefix=".tip-build-", dir=ctx.workspace) as stage:
        try:
            if offset is None:
                bundle = core.build_tip(name, stations, source, options, work_dir=stage, supported=True)
            else:
                bundle, inner, refusal = core.build_tip_offset(
                    name, stations, source, options, offset["inward_mm"], work_dir=stage, supported=True)
        except ValueError as exc:
            raise Refused(str(exc)) from None
    result = _publish_tip(ctx, name, bundle, folder, project, overwrite, reserved=sources)
    if offset is None:
        return result
    inner_base = wing_base("inner_" + wing_base(name))
    published_note = f"The outer bundle was published in {result['folder']}."
    if inner is None:
        retired = _retire_inner(ctx, inner_out, inner_base, project)
        result["offset"] = {"inward_mm": offset["inward_mm"], "refused": f"{refusal} {published_note}",
                            "retired_inner_files": retired}
        return result
    try:
        published = _publish_tip(ctx, inner_base, inner, inner_folder, project, overwrite, reserved=sources)
    except (Refused, PathError, InputError, OSError) as exc:
        retired = _retire_inner(ctx, inner_out, inner_base, project)
        result["offset"] = {"inward_mm": offset["inward_mm"],
                            "refused": f"The inner bundle was not published: {exc} {published_note}",
                            "retired_inner_files": retired}
        return result
    result["offset"] = {"inward_mm": offset["inward_mm"], **published}
    return result


def register(server: Any, ctx: ServerContext) -> None:
    def plan_tip(law_source: ObjectArg, settings: ObjectArg) -> Dict[str, Any]:
        """Preview the cap layout, tip guide fractions and checks. Writes nothing.

        Pass the cap law source and settings as JSON objects or JSON file paths.
        Paths resolve in the workspace or a configured read root.
        """
        return plan(ctx, law_source, settings)

    def build_tip(name: str, wing_stations: ObjectArg, law_source: ObjectArg, settings: ObjectArg,
                  folder: Optional[str] = None, project: Optional[str] = None,
                  overwrite: bool = False, offset: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
        """Write the wing and rounded tip curves and a plan for one SolidWorks Boundary.

        Pass the wing-builder-law-stations record, cap law source and settings
        as JSON objects or JSON file paths. Choose an output folder in the
        workspace. The default is the workspace, or the part's folder when a
        project is given. The project is checked for feature ownership and
        stays read-only. A retry can replace its own verified files. Set
        overwrite to replace unmanaged or edited files. Requires the tip extra.

        Optional offset {"inward_mm": d, "folder": ...} also writes the inner
        body, every section offset inward by d mm, as a second bundle named
        inner_<name> with offset-report.json (folder default: the outer folder
        with -inner appended). A refused offset writes no inner bundle and the
        result says why.
        """
        return build(ctx, name, wing_stations, law_source, settings, folder, project, overwrite, offset)

    add_tool(server, plan_tip, read_only=True, idempotent=True)
    add_tool(server, build_tip, destructive=True, idempotent=True)
