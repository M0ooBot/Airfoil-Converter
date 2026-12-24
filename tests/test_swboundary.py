"""Exercise the native Boundary recipe through the public link with a fake Session."""

import json
from hashlib import sha256
from pathlib import Path

import pytest

from airfoil_converter import swboundary, swcom
from airfoil_converter.tip.plan import boundary_plan
from test_tip_plan import bundle_data


def _document(value):
    return json.dumps(value).encode("utf-8")


def _manifest(bundle, files):
    data = _document({leaf: sha256(contents).hexdigest() for leaf, contents in files.items()})
    (bundle / swboundary.MANIFEST).write_bytes(data)
    return sha256(data).hexdigest()


def _bundle(tmp_path, sharp=True):
    _, build, files, tip, pairs, guides = bundle_data(sharp)
    plan = boundary_plan(build, files, tip, pairs, guide_names=guides)
    metadata = {key: plan[key] for key in ("version", "units", "frame", "source")}
    files.update({
        "boundary-plan.json": _document(plan),
        "tip-point.json": _document({**metadata, **tip, "format": "airfoil-converter-tip-point"}),
        "tip-report.json": _document({**metadata, "format": "airfoil-converter-tip-report",
                                      "passes": True, "outcome": "ready"}),
        "stations.json": _document({**metadata, "format": "airfoil-converter-tip-stations"}),
    })
    bundle = tmp_path / "bundled wing"
    bundle.mkdir()
    for leaf, data in files.items():
        (bundle / leaf).write_bytes(data)
    return bundle, plan, _manifest(bundle, files)


class FakeSession:
    """The public protocol omits editing and document switching entirely."""

    def __init__(self):
        self.calls = []
        self.feature_delta = 1
        self.miss = False
        self.fail_tie = False
        self.readback_ok = True
        self.rebuild_ok = True
        self.renamed_body = False

    def new_part(self):
        self.calls.append(("new_part",))
        return swcom.DocInfo("Part1", "", 1)

    def insert_curve(self, path, name):
        assert Path(path).is_file()
        self.calls.append(("curve", name))
        return name

    def insert_composite_curve(self, sources, name):
        self.calls.append(("join", name, sources))
        return name

    def insert_sketch_point(self, xyz, name):
        self.calls.append(("point", name, xyz))
        return name

    def tie_point_to_guide_end(self, sketch, guides, xyz):
        self.calls.append(("tie", sketch, guides, xyz))
        if self.fail_tie:
            error = swcom.SolidWorksError("No coincident guide-end vertex")
            error.diagnostics = {"vertex_pick": False, "passed": False}
            raise error
        return {"method": "relation", "status_after": 3, "passed": True,
                "tip_mm": [xyz[0], xyz[1] + 0.1, xyz[2]] if self.miss else xyz}

    def guide_end_tangents(self, pairs, xyz):
        self.calls.append(("tangents", pairs, xyz))
        return {"guide_ends": {}, "tangent_pairs": [{"angle_deg": 0.123}]}

    def insert_boundary(self, direction1, direction2, name, picks):
        self.calls.append(("boundary", direction1, direction2, name, picks))
        self.directions = len(direction1), len(direction2)
        return {"selection_complete": True, "selected": sum(self.directions),
                "call_started": True, "call_completed": True, "returned_non_null": False,
                "features_added": self.feature_delta, "feature": (
                    {"name": name, "type": "NetBlend", "error": 0} if self.feature_delta
                    else {"returned": False}
                )}

    def boundary_counts(self, name):
        self.calls.append(("counts", name))
        return {"d1_count": self.directions[0] if self.readback_ok else 0,
                "d2_count": self.directions[1], "d1_influence": 32, "d2_influence": 32,
                "merge_result": False}

    def whats_wrong(self):
        self.calls.append(("whats_wrong",))
        return []

    def body_census(self):
        self.calls.append(("census",))
        return {"solid": [{"name": "Rebuilt" if self.renamed_body else "As built",
                           "faces": 1, "edges": 2, "vertices": 3, "faults": 0}],
                "sheet": []}

    def _copy(self, kind, path):
        self.calls.append((kind, Path(path).name))
        data = kind.encode("ascii")
        with open(path, "xb") as handle:
            handle.write(data)
        return {"passed": True, "doc_path_unchanged": True, "path": path,
                "bytes": len(data), "sha256": sha256(data).hexdigest()}

    def export_artifact(self, path):
        return self._copy("step", path)

    def save_copy(self, path):
        return self._copy("native", path)

    def rebuild(self, force=False):
        self.calls.append(("rebuild", force))
        self.renamed_body = True
        return self.rebuild_ok

    def boundary_features(self):
        self.calls.append(("features",))
        return ["tip_boundary|NetBlend|0"]


@pytest.mark.parametrize("sharp", [True, False])
def test_boundary_build_order_and_receipt(tmp_path, sharp):
    bundle, plan, manifest = _bundle(tmp_path, sharp)
    folder = tmp_path / "result"
    sw = FakeSession()
    receipt = swboundary.build_boundary(sw, bundle / swboundary.PLAN, folder)
    tangents, boundary, *_ = plan["ops"]
    guides = [item["curve"] for item in boundary["d2"]]
    assert sw.calls == [
        ("new_part",),
        *(("curve", name) for name in plan["imports"]),
        *(("join", join["name"], join["curves"]) for join in plan["joins"]),
        ("point", "tip_point", plan["tip"]),
        ("tie", "tip_point", guides, plan["tip"]),
        ("tangents", tangents["pairs"], plan["tip"]),
        ("boundary", boundary["d1"][:-1] + [{"point": "tip_point"}],
         boundary["d2"], boundary["name"], plan["picks"]),
        ("counts", "tip_boundary"), ("whats_wrong",), ("census",), ("features",),
        ("step", "boundary.STEP"), ("census",), ("native", "boundary.SLDPRT"),
        ("rebuild", True), ("census",), ("whats_wrong",),
    ]
    assert receipt == json.loads((folder / swboundary.RECEIPT).read_bytes())
    assert receipt["manifest_sha256"] == manifest
    assert receipt["document_path"] == ""
    assert receipt["completed"] is True
    assert receipt["ops"][0]["tangent_pairs"][0]["angle_deg"] == 0.123
    assert receipt["ops"][-1]["census_changed"] is False
    snapshot = Path(receipt["curve_snapshot"]["path"])
    assert snapshot.parent == folder
    assert receipt["curve_snapshot"]["sha256"] == {
        leaf: sha256((bundle / leaf).read_bytes()).hexdigest() for leaf in plan["files"].values()
    }
    assert {path.name for path in folder.iterdir()} == {
        "boundary.json", "boundary.STEP", "boundary.SLDPRT", snapshot.name,
    }


@pytest.mark.parametrize("fail_tie", [True, False])
def test_tip_check_aborts_before_tangents_or_boundary(tmp_path, fail_tie):
    bundle, _, _ = _bundle(tmp_path)
    folder = tmp_path / "result"
    sw = FakeSession()
    sw.fail_tie = fail_tie
    sw.miss = not fail_tie
    with pytest.raises(swcom.SolidWorksError, match="coincident guide-end|constraint or position"):
        swboundary.build_boundary(sw, bundle / swboundary.PLAN, folder)
    assert sw.calls[-1][0] == "tie"
    receipt = json.loads((folder / swboundary.RECEIPT).read_bytes())
    assert receipt["outcome"] == "NOT BUILT: tip sketch"
    assert receipt["completed"] is False
    assert receipt["ops"] == []
    assert "tip_constraint" in receipt


@pytest.mark.parametrize("delta", [0, 2])
def test_refuses_unexpected_feature_count(tmp_path, delta):
    bundle, _, _ = _bundle(tmp_path)
    folder = tmp_path / "result"
    sw = FakeSession()
    sw.feature_delta = delta
    message = "would not build" if delta == 0 else "feature failed"
    with pytest.raises(swcom.SolidWorksError, match=message):
        swboundary.build_boundary(sw, bundle / swboundary.PLAN, folder)
    assert sw.calls[-1][0] == "boundary"
    receipt = json.loads((folder / swboundary.RECEIPT).read_bytes())
    assert receipt["ops"][-1]["features_added"] == delta
    assert receipt["ops"][-1]["selection_complete"] is True


def test_refuses_wrong_readback_before_export(tmp_path):
    bundle, _, _ = _bundle(tmp_path)
    sw = FakeSession()
    sw.readback_ok = False
    with pytest.raises(swcom.SolidWorksError, match="definition did not match"):
        swboundary.build_boundary(sw, bundle / swboundary.PLAN, tmp_path / "result")
    assert not any(call[0] in ("step", "native", "rebuild") for call in sw.calls)


def test_preserves_as_built_files_if_rebuild_fails(tmp_path):
    bundle, _, _ = _bundle(tmp_path)
    sw = FakeSession()
    sw.rebuild_ok = False
    folder = tmp_path / "result"
    with pytest.raises(swcom.SolidWorksError, match="did not survive"):
        swboundary.build_boundary(sw, bundle / swboundary.PLAN, folder)
    assert (folder / "boundary.STEP").read_bytes() == b"step"
    assert (folder / "boundary.SLDPRT").read_bytes() == b"native"
    assert json.loads((folder / swboundary.RECEIPT).read_bytes())["completed"] is False


def test_refuses_colliding_or_nested_output_before_touching_solidworks(tmp_path):
    bundle, _, _ = _bundle(tmp_path)
    sw = FakeSession()
    out = tmp_path / "result"
    out.mkdir()
    collision = out / "boundary.STEP"
    collision.write_bytes(b"keep")
    with pytest.raises(ValueError, match="empty"):
        swboundary.build_boundary(sw, bundle / swboundary.PLAN, out)
    with pytest.raises(ValueError, match="outside"):
        swboundary.build_boundary(sw, bundle / swboundary.PLAN, bundle / "nested")
    assert not sw.calls
    assert collision.read_bytes() == b"keep"
    assert not (bundle / "nested").exists()


def test_cli_verifies_bundle_before_attach_and_preserves_input(tmp_path, monkeypatch):
    bundle, plan, _ = _bundle(tmp_path)
    sw = FakeSession()
    sw.pid = 9012
    monkeypatch.setattr(swcom, "connect", lambda **kwargs: sw)
    out = tmp_path / "result"
    snapshot = {path.name: path.read_bytes() for path in bundle.iterdir()}
    assert swboundary.main([str(bundle), "--out", str(out)]) == 0
    assert json.loads((out / swboundary.RECEIPT).read_bytes())["solidworks_pid"] == 9012
    assert {path.name: path.read_bytes() for path in bundle.iterdir()} == snapshot
    curve = bundle / plan["files"][plan["imports"][0]]
    curve.write_bytes(b"tampered")
    sw.calls.clear()
    bad = tmp_path / "failed"
    assert swboundary.main([str(bundle), "--out", str(bad)]) == 1
    assert not bad.exists()
    assert not sw.calls


def test_cli_imports_verified_snapshot_if_bundle_changes_after_validation(tmp_path, monkeypatch):
    bundle, plan, manifest = _bundle(tmp_path)
    leaf = plan["files"][plan["imports"][0]]
    curve = bundle / leaf
    original = curve.read_bytes()
    out = tmp_path / "result"
    sw = FakeSession()
    insert_curve = sw.insert_curve

    def connect(**kwargs):
        curve.write_bytes(b"edited after validation")
        return sw

    def import_snapshot(path, name):
        staged = Path(path)
        assert staged.parent.parent == out
        if staged.name == leaf:
            assert staged.read_bytes() == original
        return insert_curve(path, name)

    monkeypatch.setattr(swcom, "connect", connect)
    sw.insert_curve = import_snapshot
    assert swboundary.main([str(bundle), "--out", str(out)]) == 0
    receipt = json.loads((out / swboundary.RECEIPT).read_bytes())
    assert receipt["manifest_sha256"] == manifest
    assert receipt["curve_snapshot"]["sha256"][leaf] == sha256(original).hexdigest()
    assert curve.read_bytes() == b"edited after validation"


def test_cli_keeps_receipt_if_attachment_fails(tmp_path, monkeypatch):
    bundle, _, manifest = _bundle(tmp_path)
    out = tmp_path / "result"
    out.mkdir()

    def connect(**kwargs):
        raise swcom.NotRunning("SolidWorks session unavailable")

    monkeypatch.setattr(swcom, "connect", connect)
    assert swboundary.main([str(bundle), "--out", str(out)]) == 1
    receipt = json.loads((out / swboundary.RECEIPT).read_bytes())
    assert receipt["stage"] == "attach"
    assert receipt["completed"] is False
    assert receipt["error"] == "SolidWorks session unavailable"
    assert receipt["manifest_sha256"] == manifest
    assert receipt["ops"] == []
    assert {path.name for path in out.iterdir()} == {swboundary.RECEIPT}


def test_cli_requests_exact_pid_and_records_it_before_document_creation(tmp_path, monkeypatch):
    bundle, _, _ = _bundle(tmp_path)
    out = tmp_path / "result"
    sw = FakeSession()
    sw.pid = 1234

    def connect(*, pid, require_single):
        assert pid == sw.pid and require_single
        return sw

    def fail_new_part():
        raise swcom.SolidWorksError("Part creation failed")

    monkeypatch.setattr(swcom, "connect", connect)
    monkeypatch.setattr(sw, "new_part", fail_new_part)
    assert swboundary.main([str(bundle), "--out", str(out), "--pid", "1234"]) == 1
    receipt = json.loads((out / swboundary.RECEIPT).read_bytes())
    assert receipt["stage"] == "create_part"
    assert receipt["requested_pid"] == receipt["solidworks_pid"] == 1234
    assert receipt["error"] == "Part creation failed"


# ---------------------------------------------------------------- an inner (offset) bundle in the same part
def _inner_bundle(tmp_path, outer_manifest, *, refusals=(), sharp=True, name="inner bundle"):
    _, build, files, tip, pairs, guides = bundle_data(sharp, base="inner_Trial 7")
    tip = {**tip, "name": "inner_tip_point"}
    plan = boundary_plan(build, files, tip, pairs, guide_names=guides, prefix="inner_")
    metadata = {key: plan[key] for key in ("version", "units", "frame", "source")}
    files.update({
        "boundary-plan.json": _document(plan),
        "tip-point.json": _document({**metadata, **tip, "format": "airfoil-converter-tip-point"}),
        "tip-report.json": _document({**metadata, "format": "airfoil-converter-tip-report",
                                      "passes": True, "outcome": "ready"}),
        "stations.json": _document({**metadata, "format": "airfoil-converter-tip-stations"}),
        "offset-report.json": _document({**metadata, "format": "airfoil-converter-tip-offset-report",
                                         "outer_manifest_sha256": outer_manifest, "inward_offset_mm": 0.8,
                                         "feature_prefix": "inner_",
                                         "refusals": list(refusals)}),
    })
    bundle = tmp_path / name
    bundle.mkdir()
    for leaf, data in files.items():
        (bundle / leaf).write_bytes(data)
    _manifest(bundle, files)
    return bundle, plan


class TwoBodies(FakeSession):
    """Each Boundary adds a feature and a solid; the inner one can be refused, or added with an error code and no
    body (SolidWorks' insert_boundary then raises, as swcom's does)."""

    def __init__(self, refuse_inner=False, errored_inner=False):
        super().__init__()
        self.solids = 0
        self.features = []
        self.refuse_inner = refuse_inner
        self.errored_inner = errored_inner

    def insert_boundary(self, direction1, direction2, name, picks):
        inner = name.startswith("inner_")
        if inner and self.errored_inner:
            self.calls.append(("boundary", direction1, direction2, name, picks))
            self.features.append((name, 41, False))
            raise swcom.SolidWorksError("SolidWorks built the Boundary with error 41.", diagnostics={
                "selection_complete": True, "features_added": 1,
                "feature": {"returned": True, "name": name, "type": "NetBlend", "error": 41}})
        self.feature_delta = 0 if inner and self.refuse_inner else 1
        record = super().insert_boundary(direction1, direction2, name, picks)
        if self.feature_delta:
            self.features.append((name, 0, True))
            self.solids += 1
        return record

    def boundary_features(self):
        self.calls.append(("features",))
        return [f"{name}|NetBlend|{code}" for name, code, _ in self.features]

    def delete_feature(self, name):
        self.calls.append(("delete", name))
        gone = next(f for f in self.features if f[0] == name)
        self.features.remove(gone)
        self.solids -= gone[2]

    def rebuild(self, force=False):
        super().rebuild(force)
        return all(code == 0 for _, code, _ in self.features)

    def body_census(self):
        self.calls.append(("census",))
        body = {"name": "Rebuilt" if self.renamed_body else "As built", "faces": 3, "edges": 4, "vertices": 3,
                "faults": 0}
        return {"solid": [dict(body, name=f"{body['name']} {n}") for n in range(self.solids)], "sheet": []}


def test_inner_boundary_goes_in_the_same_part_after_the_outer(tmp_path):
    bundle, plan, manifest = _bundle(tmp_path)
    inner, iplan = _inner_bundle(tmp_path, manifest)
    sw = TwoBodies()
    receipt = swboundary.build_boundary(sw, bundle / swboundary.PLAN, tmp_path / "result", inner=inner)
    names = [call[1] for call in sw.calls if call[0] == "curve"]
    assert names == plan["imports"] + iplan["imports"]
    boundaries = [call[3] for call in sw.calls if call[0] == "boundary"]
    assert boundaries == ["tip_boundary", "inner_tip_boundary"]
    points = [call[1] for call in sw.calls if call[0] == "point"]
    assert points == ["tip_point", "inner_tip_point"]
    order = [call[0] for call in sw.calls]
    assert order.index("step") > max(i for i, c in enumerate(order) if c == "boundary")
    assert order.count("step") == 1 and order.count("native") == 1
    assert receipt["completed"] is True
    assert receipt["inner"]["outcome"] == "built"
    assert receipt["inner"]["manifest_sha256"] == sha256((inner / swboundary.MANIFEST).read_bytes()).hexdigest()
    assert receipt["inner"]["ops"][-1]["name"] == "inner_tip_boundary"
    assert len(receipt["inner"]["ops"][-1]["bodies"]["solid"]) == 2
    assert receipt["ops"][-1]["census_changed"] is False
    assert len(receipt["ops"][-1]["bodies"]["solid"]) == 2


def test_a_refused_inner_boundary_keeps_the_outer_and_says_so(tmp_path, monkeypatch):
    bundle, _, manifest = _bundle(tmp_path)
    inner, _ = _inner_bundle(tmp_path, manifest)
    sw = TwoBodies(refuse_inner=True)
    sw.pid = 77
    monkeypatch.setattr(swcom, "connect", lambda **kwargs: sw)
    out = tmp_path / "result"
    assert swboundary.main([str(bundle), "--inner", str(inner), "--out", str(out)]) == 3
    receipt = json.loads((out / swboundary.RECEIPT).read_bytes())
    assert receipt["completed"] is True
    assert receipt["inner"]["outcome"] == "refused"
    assert "would not build the inner Boundary" in receipt["inner"]["error"]
    assert len(receipt["inner"]["bodies_after"]["solid"]) == 1
    assert (out / "boundary.STEP").read_bytes() == b"step"


def _main_inner(tmp_path, monkeypatch, sw):
    bundle, _, manifest = _bundle(tmp_path)
    inner, _ = _inner_bundle(tmp_path, manifest)
    sw.pid = 5
    monkeypatch.setattr(swcom, "connect", lambda **kwargs: sw)
    out = tmp_path / "result"
    code = swboundary.main([str(bundle), "--inner", str(inner), "--out", str(out)])
    return code, json.loads((out / swboundary.RECEIPT).read_bytes()), out


def _outer_alone(receipt, out, sw):
    """The outer was exported, saved and rebuilt alone, with nothing of the inner failure on its own rows."""
    assert receipt["completed"] is True and "error" not in receipt
    assert all("error" not in row for row in receipt["ops"])
    assert receipt["ops"][-1]["census_changed"] is False
    assert len(receipt["ops"][-1]["bodies"]["solid"]) == 1
    assert (out / "boundary.STEP").read_bytes() == b"step"
    assert sw.features == [("tip_boundary", 0, True)]


def test_a_faulty_inner_body_is_deleted_and_the_outer_exported_alone(tmp_path, monkeypatch):
    sw = TwoBodies()
    census = sw.body_census

    def faulty():
        bodies = census()
        if sw.solids == 2:
            bodies["solid"][1]["faults"] = 1
        return bodies

    sw.body_census = faulty
    code, receipt, out = _main_inner(tmp_path, monkeypatch, sw)
    assert code == 3
    inner = receipt["inner"]
    assert inner["outcome"] == "refused" and "faulty bodies: As built 1 (1 faults)" in inner["error"]
    assert inner["deleted_features"] == ["inner_tip_boundary"]
    assert inner["ops"][-1]["error"] == inner["error"]
    assert len(inner["bodies_after"]["solid"]) == 1
    _outer_alone(receipt, out, sw)


def test_an_inner_feature_added_with_an_error_code_is_deleted_before_export(tmp_path, monkeypatch):
    sw = TwoBodies(errored_inner=True)
    code, receipt, out = _main_inner(tmp_path, monkeypatch, sw)
    assert code == 3
    inner = receipt["inner"]
    assert inner["outcome"] == "refused" and "error 41" in inner["error"]
    assert inner["ops"][-1]["feature"]["error"] == 41 and inner["ops"][-1]["error"] == inner["error"]
    assert inner["deleted_features"] == ["inner_tip_boundary"]
    order = [call[0] for call in sw.calls]
    assert order.index("delete") < order.index("step") < order.index("rebuild")
    _outer_alone(receipt, out, sw)


def test_a_raw_com_error_while_importing_inner_curves_keeps_the_outer(tmp_path, monkeypatch):
    sw = TwoBodies()
    insert_curve = sw.insert_curve

    def com_error(path, name):
        if name.startswith("inner_"):
            raise RuntimeError("(-2147352567, 'Exception occurred.')")    # stands in for pywintypes.com_error
        return insert_curve(path, name)

    sw.insert_curve = com_error
    code, receipt, out = _main_inner(tmp_path, monkeypatch, sw)
    assert code == 3
    inner = receipt["inner"]
    assert inner["outcome"] == "refused" and inner["error"].startswith("RuntimeError: ")
    assert inner["import_count"] == 0 and inner["deleted_features"] == []
    _outer_alone(receipt, out, sw)


def test_an_inner_failure_that_leaves_the_bodies_changed_exports_nothing(tmp_path):
    bundle, _, manifest = _bundle(tmp_path)
    inner, _ = _inner_bundle(tmp_path, manifest)
    sw = TwoBodies()
    census = sw.body_census

    def faulty():
        bodies = census()
        if sw.solids == 2:
            bodies["solid"][1]["faults"] = 1
        return bodies

    sw.body_census = faulty
    sw.delete_feature = lambda name: sw.calls.append(("delete", name))      # SolidWorks keeps the body
    out = tmp_path / "result"
    with pytest.raises(swcom.SolidWorksError, match="nothing was exported"):
        swboundary.build_boundary(sw, bundle / swboundary.PLAN, out, inner=inner)
    receipt = json.loads((out / swboundary.RECEIPT).read_bytes())
    assert receipt["completed"] is False and receipt["inner"]["outcome"] == "refused"
    assert all("error" not in row for row in receipt["ops"])        # not on the outer's rows
    assert not any(call[0] in ("step", "native") for call in sw.calls)


def test_mismatched_or_standalone_inner_bundles_are_refused_before_solidworks(tmp_path):
    bundle, _, manifest = _bundle(tmp_path)
    sw = TwoBodies()
    other, _ = _inner_bundle(tmp_path, "0" * 64, name="other")
    with pytest.raises(ValueError, match="another outer bundle"):
        swboundary.build_boundary(sw, bundle / swboundary.PLAN, tmp_path / "a", inner=other)
    refused, _ = _inner_bundle(tmp_path, manifest, refusals=["wall"], name="refused")
    with pytest.raises(ValueError, match="refusal"):
        swboundary.build_boundary(sw, bundle / swboundary.PLAN, tmp_path / "b", inner=refused)
    good, _ = _inner_bundle(tmp_path, manifest, name="good")
    with pytest.raises(ValueError, match="inner .offset. bundle"):
        swboundary.build_boundary(sw, good / swboundary.PLAN, tmp_path / "c")
    with pytest.raises(ValueError, match="not an inner"):
        swboundary.build_boundary(sw, bundle / swboundary.PLAN, tmp_path / "d", inner=bundle)
    with pytest.raises(ValueError, match="outside"):
        swboundary.build_boundary(sw, bundle / swboundary.PLAN, good / "nested", inner=good)
    assert not sw.calls


def test_an_outer_bundle_still_refuses_a_three_curve_join(tmp_path):
    bundle, plan, _ = _bundle(tmp_path, sharp=False)
    plan["joins"][0]["curves"].append(plan["joins"][1]["curves"][1])
    files = {path.name: path.read_bytes() for path in bundle.iterdir() if path.name != swboundary.MANIFEST}
    files["boundary-plan.json"] = _document(plan)
    (bundle / "boundary-plan.json").write_bytes(files["boundary-plan.json"])
    _manifest(bundle, files)
    with pytest.raises(ValueError, match="composite joins"):
        swboundary.build_boundary(TwoBodies(), bundle / swboundary.PLAN, tmp_path / "result")
