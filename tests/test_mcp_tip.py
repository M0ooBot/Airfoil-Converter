"""Boundary tip requests through a real, offline MCP client session."""

import builtins
import hashlib
import io
import json
import os
import sys
from importlib.util import find_spec
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pytest

pytest.importorskip("mcp.server.mcpserver")

from airfoil_converter import store
from airfoil_converter.mcp import tools_tip
from mcp_tools import anyio_backend, call, refused, session as open_session, symlink

pytestmark = pytest.mark.anyio

TIP_AVAILABLE = all(find_spec(name) is not None for name in ("numpy", "scipy"))
if TIP_AVAILABLE:
    from test_tip_build import sharp_input


def session(workspace, read_roots=()):
    return open_session(workspace, read_roots, enable_tips=True)


def json_bytes(document):
    return json.dumps(document).encode()


def bundle(name, *, revision=1):
    curves = {f"{name}_s01.sldcrv": f"section {revision}".encode(),
              f"{name}_le.sldcrv": b"guide"}
    if revision == 1:
        curves[f"{name}_upper_05.sldcrv"] = b"extra guide"
    header = dict(version=1, units="mm", frame={"fixture": True}, source={"fixture": True})
    files = {**curves,
             "stations.json": json_bytes(dict(header, format="airfoil-converter-tip-stations",
                                              stations=[{"fixture": True}])),
             "tip-point.json": json_bytes(dict(header, format="airfoil-converter-tip-point")),
             "tip-report.json": json_bytes(dict(header, format="airfoil-converter-tip-report",
                                                name=name, revision=revision)),
             "boundary-plan.json": json_bytes(dict(header, format="airfoil-converter-boundary-plan",
                                                   files={Path(leaf).stem: leaf for leaf in curves},
                                                   joins=[{"name": f"{name}_s01_joined"}]))}
    files["SHA256SUMS.json"] = json_bytes({leaf: digest(body) for leaf, body in files.items()})
    return files


def digest(body):
    return hashlib.sha256(body).hexdigest()


def read_folder(folder):
    return {path.name: path.read_bytes() for path in folder.iterdir() if path.is_file()}


@pytest.fixture
def fixture_core(monkeypatch, tmp_path):
    invoked = []

    def plan_tip(source, settings, *, supported):
        assert supported is True
        assert source == {"fixture": "source"}
        if settings.get("sharp_steps_short") == 1:
            raise ValueError("k must be 2 or 3; SolidWorks refuses a last profile one step from the tip")
        return {"steps": 32}

    def build_tip(name, stations, source, settings, *, work_dir, supported):
        assert stations == {"format": "wing-builder-law-stations"}
        plan_tip(source, settings, supported=supported)
        directory = Path(work_dir)
        assert tmp_path in directory.parents and directory.is_dir()
        (directory / "temporary").write_bytes(b"private")
        invoked.append(directory)
        return bundle(name, revision=settings.get("revision", 1))

    monkeypatch.setattr(tools_tip, "_core", lambda: SimpleNamespace(plan_tip=plan_tip, build_tip=build_tip))
    return invoked


def arguments(**updates):
    return dict(dict(name="tip", folder="bundle", law_source={"fixture": "source"},
                     wing_stations={"format": "wing-builder-law-stations"}, settings={}), **updates)


async def test_workspace_paths_public_envelope_and_idempotent_retry(tmp_path, fixture_core):
    workspace, read_root = tmp_path / "workspace", tmp_path / "inputs"
    workspace.mkdir()
    read_root.mkdir()
    source = read_root / "source.json"
    source.write_bytes(json_bytes({"fixture": "source"}))
    (workspace / "stations.json").write_bytes(json_bytes({"format": "wing-builder-law-stations"}))
    (workspace / "settings.json").write_text("{}")
    args = arguments(law_source=str(source), settings="settings.json", wing_stations="stations.json")
    async with session(str(workspace), [str(read_root)]) as client:
        tools = {tool.name: tool for tool in (await client.list_tools()).tools}
        assert tools["plan_tip"].annotations.read_only_hint
        assert "supported" not in tools["build_tip"].input_schema["properties"]
        assert await call(client, "plan_tip", law_source=str(source), settings="settings.json") == {"steps": 32}
        before = read_folder(workspace)
        for tool in ("plan_tip", "build_tip"):
            bad = dict(args, folder="no-output", settings={"sharp_steps_short": 1})
            if tool == "plan_tip":
                bad = {key: bad[key] for key in ("law_source", "settings")}
            assert "k must be 2 or 3" in await refused(client, tool, **bad)
        assert read_folder(workspace) == before
        assert not (workspace / "no-output").exists()
        assert "outside" in await refused(client, "build_tip", **dict(args, folder=str(read_root)))
        assert "outside" in await refused(client, "plan_tip", law_source=str(tmp_path / "other"),
                                          settings={})
        result = await call(client, "build_tip", **args)
        out = workspace / result["folder"]
        mtimes = {path.name: path.stat().st_mtime_ns for path in out.iterdir()}
        retry = await call(client, "build_tip", **args)
    assert result["manifest"] == "bundle/SHA256SUMS.json"
    assert result["stations"] == "bundle/stations.json"
    assert result["curve_count"] == 3
    assert read_folder(out) == bundle("tip")
    assert retry["changed_files"] == retry["retired_curves"] == 0
    assert {path.name: path.stat().st_mtime_ns for path in out.iterdir()} == mtimes
    assert len(fixture_core) == 2 and all(not path.exists() for path in fixture_core)


async def test_modified_files_and_project_features(tmp_path, fixture_core):
    out = tmp_path / "bundle"
    async with session(str(tmp_path)) as client:
        await call(client, "build_tip", **arguments())
        curve = out / "tip_s01.sldcrv"
        curve.write_bytes(b"user edit")
        unrelated = out / "unrelated.txt"
        unrelated.write_bytes(b"other file")
        before = read_folder(out)
        assert "already there" in await refused(client, "build_tip", **arguments(settings={"revision": 2}))
        assert read_folder(out) == before
        sidecar = out / "part.airfoils.json"
        store.save(str(sidecar), store.Sidecar(part_path=str(out / "part.SLDPRT"), exports=[
            store.ExportRecord(export_id="record", curves=[
                store.CurveRecord(role="section", feature="TIP_S01_JOINED", file="")
            ])
        ]))
        assert "already belongs to a project" in await refused(
            client, "build_tip", **arguments(settings={"revision": 2}, overwrite=True)
        )
        sidecar.unlink()
        result = await call(client, "build_tip", **arguments(settings={"revision": 2}, overwrite=True))
    assert result["retired_curves"] == 1
    assert read_folder(out) == dict(bundle("tip", revision=2), **{"unrelated.txt": b"other file"})


async def test_untrusted_manifest_and_symlink_are_refused(tmp_path, fixture_core):
    out = tmp_path / "bundle"
    async with session(str(tmp_path)) as client:
        await call(client, "build_tip", **arguments())
        manifest = out / "SHA256SUMS.json"
        entries = json.loads(manifest.read_bytes())
        outside = tmp_path / "keep.sldcrv"
        outside.write_bytes(b"owned elsewhere")
        entries["../keep.sldcrv"] = digest(outside.read_bytes())
        manifest.write_bytes(json_bytes(entries))
        assert "already there" in await refused(client, "build_tip", **arguments(settings={"revision": 2}))
        assert outside.read_bytes() == b"owned elsewhere"
        curve = out / "tip_s01.sldcrv"
        curve.unlink()
        symlink(outside, curve)
        assert "symbolic link" in await refused(client, "build_tip", **arguments(overwrite=True))
    assert outside.read_bytes() == b"owned elsewhere"


async def test_failed_replacement_restores_old_manifest_and_curves(tmp_path, fixture_core):
    out = tmp_path / "bundle"
    async with session(str(tmp_path)) as client:
        await call(client, "build_tip", **arguments())
        before = read_folder(out)
        curve = out / "tip_s01.sldcrv"
        curve.chmod(0o640)
        before_stat = curve.stat()
        replace = tools_tip.os.replace

        def fail_manifest(source, destination):
            if Path(destination) == out / "SHA256SUMS.json":
                raise OSError("injected publication failure")
            return replace(source, destination)

        with patch.object(tools_tip.os, "replace", fail_manifest):
            assert "injected publication failure" in await refused(
                client, "build_tip", **arguments(settings={"revision": 2})
            )
        assert read_folder(out) == before
        assert sorted(path.name for path in out.iterdir()) == sorted(before)
        assert curve.stat().st_mtime_ns == before_stat.st_mtime_ns
        assert curve.stat().st_mode == before_stat.st_mode
        await call(client, "build_tip", **arguments(settings={"revision": 2}))
    assert read_folder(out) == bundle("tip", revision=2)


async def test_missing_tip_extra_is_reported_when_called(tmp_path):
    import builtins

    original = builtins.__import__

    def missing(name, globals=None, locals=None, fromlist=(), level=0):
        if level == 2 and name == "tip" and fromlist == ("build",):
            raise ModuleNotFoundError("No module named 'numpy'", name="numpy")
        return original(name, globals, locals, fromlist, level)

    with patch.object(builtins, "__import__", missing):
        async with session(str(tmp_path)) as client:
            await call(client, "converter_info")
            assert 'Install the "tip" extra' in await refused(client, "build_tip", **arguments())
    assert not list(tmp_path.iterdir())


async def test_failed_restoration_keeps_backup_and_restores_other_files(tmp_path, fixture_core):
    out = tmp_path / "bundle"
    async with session(str(tmp_path)) as client:
        await call(client, "build_tip", **arguments())
        before = read_folder(out)
        replace = tools_tip.os.replace

        def fail_twice(source, destination):
            source, destination = Path(source), Path(destination)
            if destination == out / "SHA256SUMS.json":
                raise OSError("publication failed")
            if source.parent.name == "old" and destination == out / "tip-report.json":
                raise OSError("restoration failed")
            return replace(source, destination)

        with patch.object(tools_tip.os, "replace", fail_twice):
            error = await refused(client, "build_tip", **arguments(settings={"revision": 2}))
        (backup,) = out.glob(".tip-stage-*/old/tip-report.json")
        assert "Rollback in bundle is incomplete" in error
        assert backup.parent.relative_to(tmp_path).as_posix() in error
        assert backup.read_bytes() == before["tip-report.json"]
        assert read_folder(out) == dict(before, **{
            "tip-report.json": bundle("tip", revision=2)["tip-report.json"],
        })
        assert "already there" in await refused(client, "build_tip", **arguments(settings={"revision": 2}))
        backup.replace(out / backup.name)
        assert read_folder(out) == before
        await call(client, "build_tip", **arguments(settings={"revision": 2}))
    assert read_folder(out) == bundle("tip", revision=2)


async def test_unmanaged_identical_curve_requires_explicit_overwrite(tmp_path, fixture_core):
    out = tmp_path / "bundle"
    out.mkdir()
    identical = out / "tip_upper_05.sldcrv"
    identical.write_bytes(bundle("tip")[identical.name])
    async with session(str(tmp_path)) as client:
        assert "already there" in await refused(client, "build_tip", **arguments())
        assert read_folder(out) == {identical.name: bundle("tip")[identical.name]}
        await call(client, "build_tip", **arguments(overwrite=True))
        await call(client, "build_tip", **arguments(settings={"revision": 2}))
    assert read_folder(out) == bundle("tip", revision=2)


async def test_stdio_enables_the_tip_pair_only_with_flag(tmp_path):
    from mcp import Client
    from mcp.client.stdio import StdioServerParameters

    src = Path(__file__).resolve().parents[1] / "src"
    env = dict(os.environ, PYTHONPATH=str(src))
    params = StdioServerParameters(
        command=sys.executable,
        args=["-m", "airfoil_converter.mcp", "--workspace", str(tmp_path), "--tips"],
        env=env,
    )
    async with Client(params) as client:
        enabled = {tool.name for tool in (await client.list_tools()).tools}
    async with open_session(str(tmp_path)) as client:
        default = {tool.name for tool in (await client.list_tools()).tools}
    assert enabled - default == {"plan_tip", "build_tip"}


@pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="FIFOs are unavailable")
@pytest.mark.parametrize(("location", "tool", "overrides"), [
    ("law.json", "plan_tip", {"law_source": "law.json", "settings": {}}),
    ("bundle/model.airfoils.json", "build_tip", {}),
    ("outside-bundle/model.airfoils.json", "build_tip", {"project": "outside-bundle/model.SLDPRT"}),
    ("bundle/SHA256SUMS.json", "build_tip", {"overwrite": True}),
    ("bundle/tip_s01.sldcrv", "build_tip", {"overwrite": True}),
])
async def test_nonregular_inputs_and_targets_are_refused(
    tmp_path, fixture_core, monkeypatch, location, tool, overrides,
):
    pipe = tmp_path / location
    pipe.parent.mkdir(parents=True, exist_ok=True)
    os.mkfifo(pipe)
    attempted = []

    def guard(open_file):
        def check(file, *args, **kwargs):
            if not isinstance(file, int) and Path(file) == pipe:
                attempted.append(file)
                raise OSError("test prevented a blocking FIFO open")
            return open_file(file, *args, **kwargs)
        return check

    monkeypatch.setattr(builtins, "open", guard(builtins.open))
    monkeypatch.setattr(io, "open", guard(io.open))
    args = arguments(**overrides) if tool == "build_tip" else overrides
    async with session(str(tmp_path)) as client:
        error = await refused(client, tool, **args)
    assert "not a regular file" in error
    assert not attempted
    assert pipe.is_fifo()


@pytest.mark.skipif(not TIP_AVAILABLE, reason="The tip extra is unavailable")
async def test_real_tip_plans_refuses_and_publishes_through_mcp(tmp_path, sharp_input):
    stations, source = sharp_input
    options = {"reach_mm": 20}
    args = arguments(name="Test tip", wing_stations=stations, law_source=source, settings=options)
    async with session(str(tmp_path)) as client:
        layout = await call(client, "plan_tip", law_source=source, settings=options)
        assert layout["format"] == "airfoil-converter-tip-layout"
        assert layout["frame"] == source["frame"]
        assert layout["sharp_steps_short"] == 3
        unsupported = dict(options, sharp_steps_short=1)
        assert "k must be 2 or 3" in await refused(
            client, "plan_tip", law_source=source, settings=unsupported,
        )
        assert "k must be 2 or 3" in await refused(client, "build_tip", **dict(args, settings=unsupported))
        assert not list(tmp_path.iterdir())
        answer = await call(client, "build_tip", **args)

    manifest = json.loads((tmp_path / answer["manifest"]).read_bytes())
    files = read_folder(tmp_path / answer["folder"])
    assert manifest == {leaf: digest(body) for leaf, body in files.items() if leaf != "SHA256SUMS.json"}
    assert sum(leaf.endswith(".sldcrv") for leaf in manifest) == answer["curve_count"]
    report = json.loads((tmp_path / answer["tip_report"]).read_bytes())
    point = json.loads((tmp_path / answer["tip_point"]).read_bytes())
    plan = json.loads((tmp_path / answer["boundary_plan"]).read_bytes())
    written_stations = json.loads((tmp_path / answer["stations"]).read_bytes())
    assert report["passes"] and report["name"] == "Test tip"
    assert written_stations["frame"] == source["frame"]
    assert plan["tip"] == point["xyz_mm"]
    boundary = next(op for op in plan["ops"] if op["op"] == "boundary")
    for guide in boundary["d2"]:
        assert files[plan["files"][guide["curve"]]].splitlines()[-1] == point["row"].encode("ascii")
