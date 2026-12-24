"""The files of a set of inner bodies: a bundle per depth under one parent manifest, and how they are built and read back."""

import dataclasses
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("scipy")

from test_swboundary import FakeSession
from test_tip_row_skin import OUTBOARD, document, straight

from airfoil_converter import swboundary, swcom, writer
from airfoil_converter.tip import bodies, build, closing, inner, inner_bundle, outer_file, row_skin, step_check

SEAM = {"outboard": 30.0}


@pytest.fixture(scope="module")
def outer():
    """A thin straight wing tapered to 16 mm of chord over 160 mm, and its file."""
    sections = straight(np.arange(0.0, 161.0, 20.0), chord=lambda s: 80.0 - 0.4 * s, thick=0.8)
    data = json.dumps(document(sections)).encode()
    return row_skin.OuterWing(outer_file.parse_outer_sections(data)), data


@pytest.fixture(scope="module")
def result(outer):
    return bodies.build(outer[0], [0.8, 0.95, 2.9], pairs=[(0.8, 0.95)], top_seam=SEAM)


@pytest.fixture(scope="module")
def files(outer, result):
    """The set of three depths, the last too deep for its wing."""
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(bodies, "build", lambda *args, **options: result)
        return inner_bundle.build_set(*outer, [2.9, 0.8, 0.95], pairs=[(0.95, 0.8)], top_seam=SEAM)


def read(files, path):
    return json.loads(files[path])


def bundle_of(files, stem):
    return {path.split("/")[1]: data for path, data in files.items() if path.startswith(stem + "/")}


def write(folder, files):
    for path, data in files.items():
        (folder / path).parent.mkdir(parents=True, exist_ok=True)
        (folder / path).write_bytes(data)
    return folder


def test_the_parent_manifest_ties_depths_pairs_and_the_outer_file_together(files, outer):
    parent = read(files, "inner-bodies.json")
    assert parent["outer"] == {"file": "outer-sections.json", "sha256": writer.sha256_hex(outer[1])}
    assert files["outer-sections.json"] == outer[1]
    assert [(body["depth_mm"], body["folder"]) for body in parent["bodies"]] == [(0.8, "in080"), (0.95, "in095")]
    assert {path.split("/")[0] for path in files if "/" in path} == {"in080", "in095"}
    for body in parent["bodies"]:
        assert body["manifest_sha256"] == writer.sha256_hex(files[body["folder"] + "/SHA256SUMS.json"])
        assert body["guides"] == 36 and body["notes"] == [] and body["guide_row_ratio_built_before"] in (True, False)
        assert body["cap"] == {k: read(files, body["folder"] + "/offset-report.json")["cap"][k] for k in body["cap"]}
    pair, = parent["pairs"]
    assert pair["depths_mm"] == [0.8, 0.95] and pair["passes"] and pair["least_gap_in_caps_mm"] >= 0.149
    assert parent["request"] == {"depths_mm": [0.8, 0.95, 2.9], "pairs": [[0.8, 0.95]], "top_seam": SEAM, "starts": None,
                                 "reaches": None, "nose_radius": None}


def test_a_refused_depth_is_in_the_manifest_with_the_deepest_that_works(files):
    refused, = read(files, "inner-bodies.json")["refused"]
    assert refused["depth_mm"] == 2.9 and 0.95 < refused["deepest_mm"] < 2.9
    assert f"The deepest offset that works is {refused['deepest_mm']:.2f} mm" in refused["reason"]
    assert "why_no_deepest" not in refused
    for reason, why in (("1 mm: x. Depth is not the cause: room", "depth is not the cause"),
                        ("1 mm: blunt. It is sharp from 1.40 mm.", "names the depth it is sharp from"),
                        ("1 mm: blunt. The offset runs out before that edge is sharp.", "a deeper one runs out"),
                        ("1 mm: x. No shallower offset leaves both room for a closing cap there and a sharp trailing edge "
                         "either", "or a blunt trailing edge"),
                        ("1 mm: x. No shallower offset leaves room for a closing cap there either", "no shallower")):
        assert why in inner_bundle._refusal(reason, None)["why_no_deepest"]


def test_every_name_in_a_bundle_starts_with_its_depth(files):
    for stem in ("in080", "in095"):
        bundle = bundle_of(files, stem)
        plan, tip = read(bundle, "boundary-plan.json"), read(bundle, "tip-point.json")
        names = [*plan["imports"], *(join["name"] for join in plan["joins"]), tip["name"], plan["ops"][1]["name"]]
        assert all(name.startswith(stem + "_") for name in names)
        assert tip["name"] == f"{stem}_tip_point" and plan["ops"][1]["name"] == f"{stem}_tip_boundary"
        manifest = read(bundle, build.MANIFEST)
        assert manifest == {leaf: writer.sha256_hex(data) for leaf, data in bundle.items() if leaf != build.MANIFEST}
        assert {leaf for leaf in bundle if leaf.endswith(".sldcrv")} == set(plan["files"].values())


def test_the_written_curves_are_the_bodys_own(files, result):
    for body in result.bodies.values():
        plan = read(files, f"{body.stem}/boundary-plan.json")
        rows = lambda name: inner._rows(files[f"{body.stem}/{name}.sldcrv"])  # noqa: E731, B023
        assert len(plan["joins"]) == len(body.drawn) and plan["expected_body"] == {"faces": 3, "edges": 4, "vertices": 3}
        for join, item in zip(plan["joins"], body.drawn):
            for name, side in zip(join["curves"], ("upper", "lower")):
                assert np.abs(rows(name) - item[side]).max() < 1e-9
        for name, points in body.guides.items():
            assert np.abs(rows(name) - points).max() < 1e-9
        assert plan["ops"][0]["pairs"] == body.pairs


def test_the_offset_report_carries_the_wall_the_cap_and_the_outer_file(files, result, outer):
    for body in result.bodies.values():
        report = read(files, f"{body.stem}/offset-report.json")
        assert report["inward_offset_mm"] == body.d and report["outer_sections_sha256"] == writer.sha256_hex(outer[1])
        assert report["wall_below_cap"] == body.report["wall_below_cap"] and report["refusals"] == []
        assert report["cap"]["up"] == pytest.approx(OUTBOARD.tolist())
        assert "outer_manifest_sha256" not in report
        stations = read(files, f"{body.stem}/stations.json")["stations"]
        assert [s["region"] for s in stations] == ["wing"] * (len(body.sections) - 1) + ["closing cap"]


def test_check_points_lie_on_the_intended_body_and_not_on_its_curves(files, result, outer):
    wing = outer[0]
    for body in result.bodies.values():
        points = np.array(read(files, f"{body.stem}/check-points.json")["points"])
        assert len(points) == read(files, f"{body.stem}/offset-report.json")["check_points"] > 500
        start = np.array(body.cap["start_mm"]) @ OUTBOARD
        wall, capped = wing.skin.wall(points) - body.d, points @ OUTBOARD > start + 1e-6
        assert np.abs(wall[~capped]).max() < 1e-4 and wall[capped].min() > -1e-4 and wall[capped].max() > 0.05
        assert capped.sum() > 300 and (~capped).sum() > 200
        written = {round(float(item["upper"][0] @ OUTBOARD), 6) for item in body.drawn}
        assert not written & set(np.round(points @ OUTBOARD, 6).tolist())
        assert np.linalg.norm(points - body.tip, axis=1).min() < 1e-6


def test_what_a_person_should_know_reaches_the_manifest(outer, result, monkeypatch):
    body = result.bodies[0.95]
    corners = [{**s, "corners": [c for c in s["corners"] if c["where"] != "nose"]} for s in body.sections]
    plain = dataclasses.replace(body, sections=corners, report={
        **body.report, "guide_row_ratio_built_before": True, "last_rows_dropped": {}})
    assert inner_bundle.flags_of(plain) == []
    assert inner_bundle.flags_of(dataclasses.replace(plain, sections=[
        {**corners[0], "corners": [{"where": "nose", "turn_deg": 5.0}]}])) == ["creased_nose"]
    told = dataclasses.replace(
        plain, notes=("At s01 a part is left out.",), cap={**body.cap, "misses": ["the cap starts below the top print seam"]},
        report={**plain.report, "guide_row_ratio_built_before": False, "guide_row_ratio": 0.70,
                "last_rows_dropped": {"in095_upper_55": 5}})
    monkeypatch.setattr(bodies, "build", lambda *args, **options: bodies.Result({0.95: told}, {}, []))
    monkeypatch.setattr(inner_bundle, "check_points", lambda *args: np.zeros((1, 3)))
    files = inner_bundle.build_set(*outer, [0.95])
    entry, = read(files, "inner-bodies.json")["bodies"]
    assert entry["flags"] == ["guide_row_ratio_not_built_before", "guide_rows_dropped", "cap_misses_its_conditions", "notes"]
    assert entry["notes"] == ["At s01 a part is left out.", "the cap starts below the top print seam"]
    assert entry["guide_row_ratio_built_before"] is False and entry["guide_row_ratio"] == 0.70
    for leaf in ("offset-report.json", "tip-report.json"):
        report = read(files, f"in095/{leaf}")
        assert report["flags"] == entry["flags"] and report["notes"] == entry["notes"]


def test_a_start_moved_far_in_is_told(outer, result, monkeypatch):
    body = result.bodies[0.95]
    assert body.cap["start_moved_in_mm"] >= 0.0
    monkeypatch.setattr(inner_bundle, "check_points", lambda *args: np.zeros((1, 3)))

    def entry_of(moved):
        cap = {**body.cap, "start_moved_in_mm": moved, "start_moved_from_position": 7.0}
        told = dataclasses.replace(body, cap=cap, report={**body.report, "cap": cap})
        monkeypatch.setattr(bodies, "build", lambda *args, **options: bodies.Result({0.95: told}, {}, []))
        files = inner_bundle.build_set(*outer, [0.95])
        entry, = read(files, "inner-bodies.json")["bodies"]
        report = read(files, "in095/offset-report.json")
        assert report["flags"] == entry["flags"] and report["notes"] == entry["notes"]
        assert report["cap"]["start_moved_in_mm"] == entry["cap"]["start_moved_in_mm"] == moved
        return entry

    near = entry_of(3.0)
    assert "cap_start_moved_far_in" not in near["flags"] and near["notes"] == list(body.notes)
    far = entry_of(92.85)
    names = outer[0].outer.names
    assert "cap_start_moved_far_in" in far["flags"]
    note = far["notes"][-1]
    assert "0.95 mm body" in note and "92.8 mm" in note and "drawn as SolidWorks has built them" in note
    assert f"near {names[round(body.cap['start_position'])]} and not {names[7]}" in note


def test_a_body_whose_curves_fail_their_checks_costs_only_itself(outer, result, monkeypatch):
    real = inner._checks

    def checks(files, *rest):
        found = real(files, *rest)
        if any(leaf.startswith("in080_") for leaf in files):
            found["gates"]["counts"]["passes"] = found["passes"] = False
        return found

    monkeypatch.setattr(inner, "_checks", checks)
    monkeypatch.setattr(inner_bundle, "check_points", lambda *args: np.zeros((1, 3)))
    monkeypatch.setattr(bodies, "build", lambda *args, **options: result)
    files = inner_bundle.build_set(*outer, [0.8, 0.95], pairs=[(0.8, 0.95)])
    parent = read(files, "inner-bodies.json")
    assert [body["folder"] for body in parent["bodies"]] == ["in095"] and not bundle_of(files, "in080")
    assert parent["refused"][0]["reason"].startswith("0.8 mm: The written curves fail their checks: counts. Depth is not")
    assert parent["refused"][0]["deepest_mm"] is None and "depth is not the cause" in parent["refused"][0]["why_no_deepest"]
    assert parent["pairs"] == [{"depths_mm": [0.8, 0.95], "clearance_mm": pytest.approx(0.15), "passes": False,
                                "reason": "not built: 0.8 mm was refused"}]


# ---------------------------------------------------------------- the command
def test_the_command_passes_its_options_on_and_exits_with_what_it_got(outer, tmp_path, monkeypatch, capsys):
    source = tmp_path / "outer.json"
    source.write_bytes(outer[1])
    asked, answer = {}, {}

    def build_set(wing, data, depths, *, progress, **options):
        asked.update(options, depths=depths, data=data)
        return {"inner-bodies.json": json.dumps(answer).encode(), "in150/x": b"x"}

    monkeypatch.setattr(inner_bundle, "build_set", build_set)
    body = {"depth_mm": 1.5, "folder": "in150", "sections": 3, "guides": 36, "flags": ["creased_nose"], "notes": ["Look."]}
    arguments = [str(source), "--depth", "1.5", "1.65", "--pair", "1.5", "1.65", "--top-seam", "s01", "--start", "1.5=up:80",
                 "--reach", "1.5=9.5", "--nose-radius", "0.2", "--out"]
    split = {"depths_mm": [1.5, 1.65], "split": True, "passes": False, "least_gap_in_caps_mm": None,
             "why": "no shared start: runs out"}
    for n, (built, refused, passes, code) in enumerate((
            ([body], [], True, 0), ([body], [{"reason": "too deep"}], True, 3), ([body], [], False, 3), ([], [], True, 1),
            ([body], [], None, 3))):
        answer.update(bodies=built, refused=refused, pairs=[
            {"depths_mm": [1.5, 1.65], "passes": passes, "least_gap_in_caps_mm": 0.15} if passes is not None else split])
        assert inner_bundle.main([*arguments, str(tmp_path / f"out{n}")]) == code
        assert (tmp_path / f"out{n}" / "in150" / "x").read_bytes() == b"x"
    assert asked == {"depths": [1.5, 1.65], "pairs": [[1.5, 1.65]], "top_seam": "s01", "starts": {1.5: {"up": 80.0}},
                     "reaches": {1.5: 9.5}, "nose_radius": 0.2, "data": outer[1]}
    said = capsys.readouterr()
    assert "note: Look." in said.out and "refused: too deep" in said.err and "no shared start: runs out" in said.out
    with pytest.raises(SystemExit):                                               # one depth, two pinned starts
        inner_bundle.main([*arguments[:-1], "--start", "1.50=up:90", "--out", str(tmp_path / "twice")])
    assert "1.5 mm is given twice, the second time as '1.50=up:90'" in capsys.readouterr().err
    with pytest.raises(SystemExit):                                               # never into a folder that is there
        inner_bundle.main([*arguments, str(tmp_path / "out0")])
    with pytest.raises(ValueError, match="must not exist yet"):
        inner_bundle.write_set({}, tmp_path / "out0")


# ---------------------------------------------------------------- building a set in SolidWorks
class Bodies(FakeSession):
    """Every Boundary makes one body as an inner body should be; the names in wrong get another."""

    def __init__(self, wrong=()):
        super().__init__()
        self.wrong, self.body = dict(wrong), {}

    def insert_boundary(self, direction1, direction2, name, picks):
        self.body = {"faces": 3, "edges": 4, "vertices": 3, "faults": 0, **self.wrong.get(name, {})}
        if name in self.wrong and not self.wrong[name]:
            raise RuntimeError("(-2147023170, 'The remote procedure call failed.')")
        return super().insert_boundary(direction1, direction2, name, picks)

    def body_census(self):
        return {"solid": [{"name": "As built", **self.body}] * (2 if self.body.get("twice") else 1), "sheet": []}


def test_each_body_of_a_set_is_built_in_its_own_new_part(files, tmp_path, monkeypatch, capsys):
    folder, sw = write(tmp_path / "set", files), Bodies()
    monkeypatch.setattr(swcom, "connect", lambda **options: sw)
    assert swboundary.main([str(folder), "--out", str(tmp_path / "out")]) == 0
    order = [call[0] if call[0] != "boundary" else call[3] for call in sw.calls
             if call[0] in ("new_part", "boundary", "step", "native")]
    assert order == ["new_part", "in080_tip_boundary", "step", "native", "new_part", "in095_tip_boundary", "step", "native"]
    for stem in ("in080", "in095"):
        assert (tmp_path / "out" / stem / "boundary.STEP").is_file()
        assert json.loads((tmp_path / "out" / stem / "boundary.json").read_bytes())["completed"] is True
    receipt = json.loads((tmp_path / "out" / swboundary.SET_RECEIPT).read_bytes())
    assert [body["built"] for body in receipt["bodies"]] == [True, True]
    # one body alone is an ordinary bundle
    assert swboundary.main([str(folder / "in095"), "--out", str(tmp_path / "alone")]) == 0


@pytest.mark.parametrize("wrong", [{}, {"faces": 4}, {"faults": 1}, {"twice": True}])
def test_a_body_that_fails_does_not_stop_the_others(files, tmp_path, wrong):
    folder, sw = write(tmp_path / "set", files), Bodies({"in080_tip_boundary": wrong})
    receipt = swboundary.build_set(lambda: sw, folder, tmp_path / "out")
    failed, built = receipt["bodies"]
    assert not failed["built"] and ("one fault-free solid" in failed["error"] or "RuntimeError" in failed["error"])
    assert built["built"] and (tmp_path / "out" / "in095" / "boundary.STEP").is_file()
    assert not (tmp_path / "out" / "in080" / "boundary.STEP").exists()


def test_a_body_cut_at_every_section_is_built_and_said(files, tmp_path):
    sections = len(read(files, "in080/boundary-plan.json")["joins"])
    cut = {"faces": 2 * sections + 1, "edges": 4 * sections, "vertices": 2 * sections + 1}
    assert swboundary.cut_body({"faces": 3, "edges": 4, "vertices": 3}, 31) == {"faces": 63, "edges": 124, "vertices": 63}
    folder = write(tmp_path / "set", files)
    for n, (wrong, built) in enumerate(((cut, True), ({**cut, "edges": cut["edges"] - 1}, False),
                                        ({**cut, "faults": 1}, False), ({**cut, "twice": True}, False),
                                        ({**cut, "faces": cut["faces"] - 2}, False))):
        receipt = swboundary.build_set(lambda: Bodies({"in080_tip_boundary": wrong}), folder, tmp_path / f"out{n}")  # noqa
        assert [body["built"] for body in receipt["bodies"]] == [built, True]
    for stem, shape in (("in080", "cut at every section"), ("in095", "as planned")):
        rows = json.loads((tmp_path / "out0" / stem / "boundary.json").read_bytes())["ops"]
        assert [row["shape"][:len(shape)] for row in rows if "shape" in row] == [shape]


def test_a_set_is_checked_whole_before_solidworks(files, tmp_path):
    def attach():
        raise AssertionError("SolidWorks was asked for")

    changed = write(tmp_path / "changed", files)
    with (changed / "in095" / "in095_le.sldcrv").open("ab") as handle:
        handle.write(b" ")
    with pytest.raises(ValueError, match="checksum mismatch"):
        swboundary.build_set(attach, changed, tmp_path / "a")
    parent = read(files, "inner-bodies.json")
    for change, text in (({"format": "other"}, "Not a version 1 set"), ({"bodies": []}, "every depth was refused"),
                         ({"bodies": [{**parent["bodies"][0], "manifest_sha256": "0" * 64}]}, "not the bundle its set"),
                         ({"bodies": [{**parent["bodies"][0], "folder": "../in080"}]}, "Invalid body folder")):
        with pytest.raises(ValueError, match=text):
            folder = write(tmp_path / text[:8], {**files, "inner-bodies.json": json.dumps({**parent, **change}).encode()})
            swboundary.build_set(attach, folder, tmp_path / "b")
    assert not (tmp_path / "a").exists() and not (tmp_path / "b").exists()


@pytest.mark.parametrize("prefix", ["inner_", "in095_tip_", "x_"])
def test_a_body_of_a_set_is_named_by_its_depth_or_refused(files, tmp_path, prefix):
    folder = write(tmp_path / "set", rewritten(files, "in095", lambda report: report.update(feature_prefix=prefix)))
    with pytest.raises(ValueError, match="feature prefix"):
        swboundary.load_pair(folder / "in095", None)
    assert swboundary.load_pair(write(tmp_path / "sound", files) / "in095", None)[1] is None


def test_a_body_of_a_set_never_goes_beside_an_outer_one(files, tmp_path):
    from test_swboundary import _bundle, _inner_bundle

    folder = write(tmp_path / "set", files)
    outer, _, manifest = _bundle(tmp_path)
    with pytest.raises(ValueError, match="built in its own part, not beside"):
        swboundary.load_pair(outer, folder / "in080")
    beside, _ = _inner_bundle(tmp_path, manifest)
    with pytest.raises(ValueError, match="nothing goes beside it"):
        swboundary.load_pair(folder / "in080", beside)
    with pytest.raises(ValueError, match="Build it beside its outer bundle"):
        swboundary.load_pair(beside, None)


# ---------------------------------------------------------------- reading a set back for the checks of its STEP files
def test_a_sets_bundles_are_read_for_the_step_check(files, result, tmp_path):
    folder = write(tmp_path / "set", files)
    manifest, wing = step_check.read_set(folder)
    body = result.bodies[0.95]
    planned = step_check.read_bundle(folder, "in095", manifest, wing)
    assert len(planned.sections) == len(body.drawn) and planned.body == {"faces": 3, "edges": 4, "vertices": 3}
    assert np.allclose(planned.sections[0]["upper"][[0, -1]], body.drawn[0]["upper"][[0, -1]], atol=1e-6)
    assert planned.d == 0.95 and planned.faces == 3 and planned.reach == body.cap["reach_mm"]
    assert np.allclose(planned.tip, body.tip, atol=1e-6) and np.allclose(planned.base.origin, body.cap["start_mm"])
    outer = step_check.Surroundings(wing, planned.base)
    assert outer.height(planned.tip[None])[0] == pytest.approx(planned.reach)
    assert outer.height(np.array([[0.0, 0, 0], 40 * OUTBOARD])).tolist() == [-np.inf, -np.inf]
    wall, region = outer.wall(planned.checks)
    assert wall.min() > 0.949 and set(region) == {"wing"}
    # the check points in the cap lie on the intended cap, on one skin or the other
    capped = planned.checks[outer.height(planned.checks) > 1e-6]
    off, thick = planned.off_cap(capped)
    assert np.abs(off).min(axis=0).max() < 2e-3 and thick.max() > 0.5
    pair = step_check.PairSurroundings(outer, outer)
    assert np.array_equal(pair.height(capped), outer.height(capped))


def rewritten(files, stem, change):
    """The set with one bundle's offset report changed and every hash made right again."""
    bundle = bundle_of(files, stem)
    report = read(bundle, "offset-report.json")
    change(report)
    bundle["offset-report.json"] = json.dumps(report).encode()
    bundle.pop(build.MANIFEST)
    bundle[build.MANIFEST] = json.dumps({leaf: writer.sha256_hex(data) for leaf, data in bundle.items()}).encode()
    parent = read(files, "inner-bodies.json")
    next(b for b in parent["bodies"] if b["folder"] == stem)["manifest_sha256"] = writer.sha256_hex(bundle[build.MANIFEST])
    return {**files, **{f"{stem}/{leaf}": data for leaf, data in bundle.items()},
            "inner-bodies.json": json.dumps(parent).encode()}


@pytest.mark.parametrize("change, text", [
    (lambda r: r.update(inward_offset_mm=0.96), "depth 0.96 against 0.95"),
    (lambda r: r.update(outer_sections_sha256="0" * 64), "another outer file"),
    (lambda r: r["cap"].update(start_position=r["cap"]["start_position"] - 1e-3), "its cap starts at"),
    (lambda r: r["cap"].update(reach_mm=r["cap"]["reach_mm"] + 0.01), "its cap closes at"),
    (lambda r: r["cap"].update(closes_at_chord=0.45), "closes at 0.45 of the chord"),
    (lambda r: r.update(check_points=r["check_points"] + 1), "holds no list of the"),
])
def test_a_bundle_that_does_not_match_its_set_is_refused(files, tmp_path, change, text):
    folder = write(tmp_path / "set", rewritten(files, "in095", change))
    manifest, wing = step_check.read_set(folder)
    with pytest.raises(ValueError, match=text):
        step_check.read_bundle(folder, "in095", manifest, wing)


def test_a_set_with_another_outer_file_or_bundle_is_refused(files, tmp_path, outer):
    folder = write(tmp_path / "set", files)
    manifest, wing = step_check.read_set(folder)
    manifest["bodies"][0]["manifest_sha256"] = "0" * 64
    with pytest.raises(ValueError, match="not the bundle its set"):
        step_check.read_bundle(folder, "in080", manifest, wing)
    with pytest.raises(ValueError, match="in290 is not a body of the set"):
        step_check.read_bundle(folder, "in290", manifest, wing)
    (folder / "outer-sections.json").write_bytes(outer[1] + b" ")
    with pytest.raises(ValueError, match="not the file the set was made from"):
        step_check.read_set(folder)


def test_check_points_must_make_sense():
    good = [[0.0, 1.0, 2.0], [3.0, 4.0, 5.0]]
    assert np.array_equal(step_check.read_checks({"points": good}, 2), good)
    for points, count, text in ((good, 3, "no list of the 3"), ([], 0, "no list"), ([good[0]] * 2, 2, "repeats points"),
                                ([good[0], [float("nan")] * 3], 2, "not numbers")):
        with pytest.raises(ValueError, match=text):
            step_check.read_checks({"points": points}, count)


@pytest.mark.parametrize("passes", [True, False])
def test_the_step_check_reads_the_sets_own_pairs_and_exits_with_its_verdict(tmp_path, monkeypatch, passes):
    step = tmp_path / "body.STEP"
    step.write_bytes(b"solid")
    manifest = {"pairs": [{"depths_mm": [1.5, 1.65]}, {"depths_mm": [2.5, 2.65]}]}
    wing, seen = SimpleNamespace(outer=SimpleNamespace(sha256="0")), []
    monkeypatch.setattr(step_check, "read_set", lambda folder: (manifest, wing))
    monkeypatch.setattr(step_check, "read_bundle", lambda *_: SimpleNamespace(bundle={}, base=None))
    monkeypatch.setattr(step_check, "Surroundings", lambda *_: None)
    monkeypatch.setattr(step_check, "read_step", lambda path: None)
    monkeypatch.setattr(step_check, "check_body", lambda shape, *_: SimpleNamespace(record={}, failures=[]))
    monkeypatch.setattr(step_check, "check_pair", lambda a, b, _: seen.append((a, b)) or {"passes": passes})
    named = [f"{name}={step}" for name in ("in150", "in165", "in250")]
    assert step_check.main([str(tmp_path), *named, "--out", str(tmp_path / "report.json")]) == (0 if passes else 1)
    assert len(seen) == 1 and json.loads((tmp_path / "report.json").read_text())["pairs"] == [{"passes": passes}]
    with pytest.raises(SystemExit):
        step_check.main([str(tmp_path), *named, "--pair", "in150", "in999"])


def test_a_rounded_nose_may_be_thicker_there_by_what_was_taken_off(outer, tmp_path):
    wing, data = outer
    result = bodies.build(wing, [0.95], starts={0.95: {"outboard": 60.0}}, nose_radius=0.2)
    with pytest.MonkeyPatch.context() as patch:
        patch.setattr(bodies, "build", lambda *args, **options: result)
        files = inner_bundle.build_set(wing, data, [0.95], nose_radius=0.2)
    folder = write(tmp_path / "set", files)
    planned = step_check.read_bundle(folder, "in095", *step_check.read_set(folder))
    band, extra = planned.rounded
    assert band == pytest.approx(0.6) and 0.01 < extra < 0.4
    assert read(files, "inner-bodies.json")["bodies"][0]["nose_rounding"]["radius_mm"] == 0.2
    # the check points and the cap made afresh have the rounded nose too
    cap = inner_bundle.cap_of(wing, 0.95, result.bodies[0.95].cap, 0.2)
    assert isinstance(cap, closing.Cap) and "rounded" in cap.true(0.9)[0]
    capped = planned.checks[step_check.Surroundings(wing, planned.base).height(planned.checks) > 1e-6]
    assert np.abs(planned.off_cap(capped)[0]).min(axis=0).max() < 2e-3


def test_the_sw_agent_script_refuses_a_network_path_before_it_reads_or_draws():
    script = (Path(__file__).resolve().parents[1] / "design" / "inner-bodies" / "build-inner.cs").read_text("utf-8")
    guard = script.index('if (folder.StartsWith(@"\\\\") || folder.StartsWith("//"))\n    throw new InvalidOperationException(')
    assert script.index('var folder = ctx.Params.GetString("bundle");') < guard
    for later in ("File.ReadAllText(", "Kit.Batch(", "InsertCurveFile("):
        assert guard < script.index(later)
