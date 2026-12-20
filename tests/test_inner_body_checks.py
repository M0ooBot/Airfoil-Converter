"""The inner-body checkers of design/inner-bodies/spike: sound bodies pass, damaged or misplaced ones fail. Each limit has
a body or an input that only it stops.

The bodies are capsules: a cylinder along -x with its flat root at x = 0 and a round end, three faces like the real ones,
inside an outer capsule, so every wall and gap is known exactly.
"""

import json
import math
import sys
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("scipy")

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "design" / "inner-bodies" / "spike"))

import check_gap  # noqa: E402
import check_step  # noqa: E402

OUTER, LENGTH = 10.0, 30.0


class Capsule:
    """The outer skin, and heights along the axis."""

    def height(self, points):
        return -np.asarray(points, float)[:, 0]

    def cell(self, points):
        return np.full(len(points), 2.0)

    def wall(self, points):
        centre = np.column_stack([np.clip(points[:, 0], -LENGTH, None), np.zeros((len(points), 2))])
        return OUTER - np.linalg.norm(points - centre, axis=1), np.full(len(points), "wing", dtype=object)


def on_capsule(r, n=24):
    """Check points: rings along the cylinder, and round the end out to its tip."""
    turn = np.linspace(0, 2 * np.pi, n, endpoint=False)
    rings = [(-x, r) for x in np.linspace(0.5, LENGTH, 30)]
    rings += [(-LENGTH - r * math.sin(a), r * math.cos(a)) for a in np.linspace(0.05, np.pi / 2, 20)]
    return np.array([(x, q * math.cos(t), q * math.sin(t)) for x, q in rings for t in turn])


def off_sphere(r):
    """How far points lie from a round end of radius r."""
    return lambda points: np.abs(np.linalg.norm(np.asarray(points) + [LENGTH, 0, 0], axis=1) - r)


def last_two(points, r=8.5):
    """Which points lie in the last 2 mm under the tip."""
    return -np.asarray(points)[:, 0] > LENGTH + r - 2.0


def planned(d, name="body", **changes):
    r = OUTER - d
    line = np.column_stack([np.linspace(0, -LENGTH, 200), np.zeros(200), np.full(200, r)])
    plan = {"name": name, "d": d, "start": LENGTH, "reach": r, "tip": np.array([-LENGTH - r, 0.0, 0.0]), "faces": 3,
            "edges": line, "checks": on_capsule(r), "off_cap": off_sphere(r)}
    return SimpleNamespace(**{**plan, **changes})


@pytest.fixture
def occ(monkeypatch):
    pytest.importorskip("OCP")
    monkeypatch.setattr(check_step, "CELLS_MM", {"wing": 2.0, "winglet": 2.0, "edge": 2.0, "cap": 1.5, "crest": 0.7})


def revolved(*edges):
    """The solid of a profile in the xz plane from (0, 0) round to the axis, turned about the axis."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeWire
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeRevol
    from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt
    from OCP.TopoDS import TopoDS

    wire = BRepBuilderAPI_MakeWire()
    for edge in edges:
        wire.Add(edge)
    made = BRepPrimAPI_MakeRevol(BRepBuilderAPI_MakeFace(wire.Wire(), True).Face(), gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0)))
    return TopoDS.Solid_s(check_step.parts(made.Shape(), "solid")[0])


def line(a, b):
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge
    from OCP.gp import gp_Pnt

    return BRepBuilderAPI_MakeEdge(gp_Pnt(a[0], 0, a[1]), gp_Pnt(b[0], 0, b[1])).Edge()


def capsule(r, bulge=1.0, length=LENGTH, split=False):
    """A round-ended cylinder; a bulge under 1 caves its end in without changing its faces, root or tip, and split cuts
    the cylinder's face in two."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge
    from OCP.GC import GC_MakeArcOfCircle
    from OCP.gp import gp_Pnt

    half = bulge * r * math.sqrt(0.5)
    round_end = GC_MakeArcOfCircle(gp_Pnt(-length, 0, r), gp_Pnt(-length - half, 0, half), gp_Pnt(-length - r, 0, 0)).Value()
    side = [(0.0, r), *([(-length / 2, r)] if split else []), (-length, r)]
    return revolved(line((0, 0), side[0]), *(line(a, b) for a, b in zip(side[:-1], side[1:])),
                    BRepBuilderAPI_MakeEdge(round_end).Edge(), line((-length - r, 0), (0, 0)))


DENT_AT = 0.6                     # radians round the end from the cylinder


def dented(r, deep):
    """A capsule with a groove about 1.5 mm wide and deep mm deep round its end, and the same three faces."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge
    from OCP.GeomAPI import GeomAPI_Interpolate
    from OCP.TColgp import TColgp_HArray1OfPnt
    from OCP.gp import gp_Pnt

    turns = np.linspace(0, np.pi / 2, 121)
    out = r - deep * np.exp(-((turns - DENT_AT) * r / 0.6) ** 2)
    rows = TColgp_HArray1OfPnt(1, len(turns))
    for i, (a, q) in enumerate(zip(turns, out)):
        rows.SetValue(i + 1, gp_Pnt(-LENGTH - q * math.sin(a), 0, q * math.cos(a) if i + 1 < len(turns) else 0.0))
    curve = GeomAPI_Interpolate(rows, False, 1e-9)
    curve.Perform()
    return revolved(line((0, 0), (0, r)), line((0, r), (-LENGTH, r)), BRepBuilderAPI_MakeEdge(curve.Curve()).Edge(),
                    line((-LENGTH - r, 0), (0, 0)))


def moved(shape, *by):
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
    from OCP.gp import gp_Trsf, gp_Vec

    shift = gp_Trsf()
    shift.SetTranslation(gp_Vec(*by))
    return BRepBuilderAPI_Transform(shape, shift, True).Shape()


def check(shape, d, name="body", **changes):
    return check_step.check_body(shape, planned(d, name, **changes), Capsule())


def says(body, text):
    return any(text in failure for failure in body.failures)


def test_a_sound_pair_passes(occ):
    shallow, deep = check(capsule(8.5), 1.5, "shallow"), check(capsule(8.35), 1.65, "deep")
    assert shallow.failures == [] and deep.failures == []
    assert shallow.record["faces"] == 3 and shallow.record["root_faces"] == 1
    assert abs(shallow.record["wall_minus_depth"]["wing"]["min_mm"]) < 1e-6
    pair = check_step.check_pair(shallow, deep, Capsule())
    assert pair["passes"], pair["failures"]
    for region in pair["gap"].values():
        assert region["min_mm"] == pytest.approx(0.15, abs=1e-6) and region["max_mm"] == pytest.approx(0.15, abs=1e-6)


def test_a_notch_fails_by_its_faces_and_its_shape(occ):
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox
    from OCP.gp import gp_Pnt

    notch = BRepPrimAPI_MakeBox(gp_Pnt(-20, -3, 7.5), gp_Pnt(-12, 3, 12)).Shape()
    body = check(BRepAlgoAPI_Cut(capsule(8.5), notch).Shape(), 1.5)
    text = " | ".join(body.failures)
    assert "faces, not the planned 3" in text and "only the root may be flat" in text
    assert "check points off the body" in text and "wall over the depth" in text      # the flat faces are measured too


def test_a_caved_cap_fails_though_its_faces_and_ends_are_right(occ):
    body = check(capsule(8.5, bulge=0.95), 1.5)
    assert body.record["valid"] and body.record["faces"] == 3
    assert abs(body.record["ends"]["top_past_planned_tip_mm"]) < 0.05
    assert len(body.failures) == 2 and says(body, "check points off the body") and says(body, "the cap is off its shape")


def test_a_narrow_dent_between_the_check_points_fails(occ, monkeypatch):
    monkeypatch.setitem(check_step.CELLS_MM, "cap", 0.5)
    rings = on_capsule(8.5)
    away = np.abs(np.arctan2(-rings[:, 0] - LENGTH, np.hypot(rings[:, 1], rings[:, 2])) - DENT_AT) * 8.5 > 2.0
    body = check(dented(8.5, 0.3), 1.5, checks=rings[away])
    assert len(body.failures) == 1 and says(body, "the cap is off its shape"), body.failures
    assert body.record["cap_samples_off_the_intended_cap"]["cap"]["max_mm"] == pytest.approx(0.3, abs=0.06)


@pytest.mark.parametrize("below, above, wrong", [(0.01, 0.10, False), (0.05, 0.0, True), (0.0, 0.30, True)])
def test_the_cap_keeps_its_intended_shape(occ, below, above, wrong):
    """0.02 mm, and 0.15 mm in the last 2 mm under the tip: for the samples of the cap, and for the check points."""
    body = check(capsule(8.5), 1.5, off_cap=lambda points: np.where(last_two(points), above, below))
    assert says(body, "the cap is off its shape") == wrong and len(body.failures) == wrong
    points = on_capsule(8.5)
    out = (points + [LENGTH, 0, 0]) * [0, 1, 1] + np.minimum(points + [LENGTH, 0, 0], 0) * [1, 0, 0]
    out /= np.linalg.norm(out, axis=1)[:, None]
    body = check(capsule(8.5), 1.5, checks=points + out * np.where(last_two(points), above, below)[:, None])
    assert says(body, "check points off the body") == wrong and len(body.failures) == wrong


def test_two_solids_fail(occ):
    from OCP.BRep import BRep_Builder
    from OCP.TopoDS import TopoDS_Compound

    builder, both = BRep_Builder(), TopoDS_Compound()
    builder.MakeCompound(both)
    for shape in (capsule(8.5), moved(capsule(8.5), 0, 0, 40)):
        builder.Add(both, shape)
    assert says(check(both, 1.5), "2 solids, not 1")


def test_an_open_solid_fails_as_invalid(occ):
    from OCP.BRep import BRep_Builder
    from OCP.TopoDS import TopoDS_Shell, TopoDS_Solid

    builder, shell, solid = BRep_Builder(), TopoDS_Shell(), TopoDS_Solid()
    builder.MakeShell(shell)
    builder.MakeSolid(solid)
    for face in check_step.parts(capsule(8.5), "face"):
        if not check_step.is_root(face):
            builder.Add(shell, face)
    builder.Add(solid, shell)
    body = check(solid, 1.5)
    assert not body.record["valid"] and says(body, "OpenCascade finds the shape invalid")


def test_an_inside_out_solid_fails(occ):
    body = check(capsule(8.5).Reversed(), 1.5)
    assert body.record["volume_mm3"] < 0 and says(body, "inside out")
    assert check(capsule(8.5), 1.5).record["volume_mm3"] > 0


def test_a_face_too_many_fails(occ):
    body = check(capsule(8.5, split=True), 1.5)
    assert body.failures == ["4 faces, not the planned 3"]


def test_a_root_off_the_centreline_fails(occ):
    # 0.03 mm, inside what the ends may miss
    body = check(moved(capsule(8.5), 0.03, 0, 0), 1.5)
    assert says(body, "0 of them the root at x = 0") and not says(body, "the ends miss")


def test_the_wall_limit_holds_both_ways(occ):
    assert says(check(capsule(8.51), 1.5), "wall under the depth")
    assert says(check(capsule(8.49), 1.5), "wall over the depth below the cap")
    assert not says(check(capsule(8.505), 1.5), "wall") and not says(check(capsule(8.495), 1.5), "wall")


def test_a_body_that_stops_short_fails(occ):
    body = check(capsule(8.5, length=LENGTH - 0.1), 1.5)
    assert says(body, "the ends miss their plan: top -0.100 mm")


def test_a_body_without_check_points_or_without_a_cap_fails(occ):
    assert check(capsule(8.5), 1.5, checks=np.zeros((0, 3))).failures == ["no check points to read the body's shape at"]
    assert says(check(capsule(8.5), 1.5, start=100.0), "the body has no cap")


def test_no_skin_lies_further_from_a_sample_than_the_report_says(occ):
    body = check(capsule(8.5), 1.5)
    from scipy.spatial import cKDTree

    cells = {"2": lambda h: (h > 0) & (h < LENGTH - 3), "1.5": lambda h: (h > LENGTH + 1) & (h < LENGTH + 6),
             "0.7": lambda h: h > LENGTH + 8}
    skin = np.vstack([on_capsule(8.5, 400), [[-x, 8.5 * math.cos(t), 8.5 * math.sin(t)] for x in np.arange(0, 30, 0.23)
                                            for t in np.arange(0, 2 * np.pi, 0.03)]])
    away = cKDTree(body.points).query(skin)[0]
    told = body.record["sampling"]["furthest_skin_from_a_point_mm_by_cell"]
    for cell, here in cells.items():
        furthest = away[here(-skin[:, 0])].max()
        assert furthest < 1.5 * float(cell), (cell, furthest)
        assert furthest < told[cell] + 0.5 * float(cell)


def test_a_gap_too_wide_below_the_caps_fails(occ):
    shallow, deep = check(capsule(8.5), 1.5), check(capsule(8.33), 1.65)
    failures = check_step.check_pair(shallow, deep, Capsule())["failures"]
    assert len(failures) == 1 and "below the caps" in failures[0]


def test_a_search_that_reads_more_than_opencascade_fails(occ, monkeypatch):
    shallow, deep = check(capsule(8.5), 1.5), check(capsule(8.35), 1.65)
    true = check_step.Body.distance_by_opencascade
    monkeypatch.setattr(check_step.Body, "distance_by_opencascade", lambda self, points: true(self, points) - 0.005)
    failures = check_step.check_pair(shallow, deep, Capsule())["failures"]
    assert len(failures) == 1 and "more than OpenCascade" in failures[0]


def test_a_touching_pair_fails(occ):
    shallow, deep = check(capsule(8.5), 1.5), check(moved(capsule(8.35), 0, 0, 0.15), 1.65)
    pair = check_step.check_pair(shallow, deep, Capsule())
    assert any("touches or leaves" in text for text in pair["failures"])


def test_a_deeper_body_outside_the_shallower_fails(occ):
    shallow, deep = check(capsule(8.5), 1.5), check(capsule(8.65), 1.65)
    pair = check_step.check_pair(shallow, deep, Capsule())
    assert all(region["max_mm"] < 0 for region in pair["gap"].values())
    assert any("touches or leaves" in text for text in pair["failures"])


def test_a_small_loss_of_gap_in_the_caps_alone_fails(occ):
    # 0.002 mm too little between the caps is past the 0.001 mm allowed there, though fine below them
    shallow, deep = check(capsule(8.5), 1.5), check(capsule(8.352), 1.65)
    failures = check_step.check_pair(shallow, deep, Capsule())["failures"]
    assert len(failures) == 1 and "in the caps" in failures[0]


ARC, SAG = 40.0, 37.0             # two arcs of radius ARC, centres SAG either side of the chord: sharp at both ends


def lens_points(radius, n=41):
    """The upper arc of a lens from its tail to its nose; a smaller radius is the same lens offset inward."""
    reach = math.acos(SAG / radius)
    turn = np.linspace(reach, -reach, n)
    return np.column_stack([radius * np.sin(turn), np.zeros(n), radius * np.cos(turn) - SAG])


def in_lens(points, radius):
    return np.all([np.hypot(points[:, 0], points[:, 2] + side * SAG) < radius for side in (1, -1)], axis=0)


def round_the_tail(radius):
    tail = lens_points(radius)[0]
    rng = np.random.default_rng(3)
    return tail + np.column_stack([rng.uniform(-0.3, 0.3, 200), rng.uniform(-5, 5, 200), rng.uniform(-0.1, 0.1, 200)])


def test_the_sign_at_a_sharp_edge_comes_from_both_faces(occ):
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeWire
    from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
    from OCP.GC import GC_MakeArcOfCircle
    from OCP.gp import gp_Pnt, gp_Vec

    arc = lens_points(ARC) - [0, 10, 0]
    wire = BRepBuilderAPI_MakeWire()
    for flip in (1, -1):
        ends = [gp_Pnt(*map(float, arc[i] * [1, 1, flip])) for i in (0, 20, -1)]
        wire.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(*ends).Value()).Edge())
    solid = BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(wire.Wire()).Face(), gp_Vec(0, 20, 0)).Shape()
    body = check_step.Body(solid, planned(1.5), Capsule())
    points = round_the_tail(ARC)
    assert np.array_equal(body.gap(points) > 0, in_lens(points, ARC))
    # aft of the tail and below it, the upper face alone would call the point inside: an edge is left to the classifier
    beyond = lens_points(ARC)[0] + [0.1, 0, -0.1]
    skins = [face for face in body.faces if not check_step.is_flat(face.shape)]
    assert len(skins) == 2
    for face in skins:
        seed = face.tree.query(beyond)[1]
        distance, side, _ = face.foot(beyond, *face.uv[seed])
        assert distance == pytest.approx(0.1 * math.sqrt(2), abs=1e-6) and side is None


def lens_model(radius, lift=0.0):
    sections = []
    for y in (-15.0, -5.0, 5.0, 15.0):
        upper = lens_points(radius) + [0, y, lift]
        lower = (lens_points(radius) * [1, 1, -1])[::-1] + [0, y, lift]
        every = list(range(len(upper)))
        sections.append({"upper": upper, "lower": lower, "anchors": {"upper": every, "lower": every}})
    return check_gap.inner.InnerModel(sections)


def skin_of(model):
    return np.vstack([s.sample(1.5, np.arange(0.0, s.M, 5.0)) for s in model.halves])


def test_the_gap_between_bundles_is_signed_and_judged():
    shallow = lens_model(ARC)
    points = skin_of(lens_model(ARC - 0.15))
    gap = check_gap.signed_gap(shallow, points)
    assert np.abs(gap - 0.15).max() < 1e-3        # the model's own curves are splines through 41 points
    below = np.ones(len(points), bool)
    assert check_gap.judge(gap, below, 0.15, points) == []
    touching = skin_of(lens_model(ARC - 0.15, lift=0.15))
    assert check_gap.judge(check_gap.signed_gap(shallow, touching), below, 0.15, touching)
    assert check_gap.signed_gap(shallow, skin_of(lens_model(ARC + 0.15))).max() < 0
    tail = round_the_tail(ARC)
    assert np.array_equal(check_gap.signed_gap(shallow, tail) > 0, in_lens(tail, ARC))


def test_the_gap_in_the_caps_may_fall_short_by_a_micrometre_only():
    points, capped = np.zeros((1, 3)), np.zeros(1, bool)
    assert check_gap.judge(np.array([0.1495]), capped, 0.15, points) == []
    assert check_gap.judge(np.array([0.1485]), capped, 0.15, points)
    assert check_gap.judge(np.array([0.1485]), ~capped, 0.15, points) == []


def test_the_gap_limits_between_bundles():
    points, below = np.zeros((1, 3)), np.ones(1, bool)
    for gap, wrong in ((0.135, True), (0.142, False), (0.158, False), (0.165, True)):
        assert bool(check_gap.judge(np.array([gap]), below, 0.15, points)) == wrong


def test_the_gap_search_is_not_caught_in_the_wrong_hollow():
    # a skin with eight waves along it, and points where a search from the fourth or ninth nearest sample alone ends
    # in the next hollow, 0.02-0.06 mm too far
    from scipy.spatial import cKDTree

    x, sections = np.linspace(30, 0, 41), []
    for y in (0.0, 4.0, 8.0, 12.0):
        rise = 3 * np.sin(np.pi * x / 30)
        upper = np.column_stack([x, np.full(41, y), rise + 2 * np.sin(8 * np.pi * x / 30) ** 2])
        lower = np.column_stack([x, np.full(41, y), -rise])[::-1]
        sections.append({"upper": upper, "lower": lower, "anchors": {"upper": list(range(41)), "lower": list(range(41))}})
    model = check_gap.inner.InnerModel(sections)
    skin = np.vstack([s.sample(q, np.arange(0, s.M - 1, 0.05)) for s in model.halves for q in np.linspace(0, 3, 241)])
    rng = np.random.default_rng(0)
    points = np.column_stack([rng.uniform(4, 26, 3000), rng.uniform(1, 11, 3000), rng.uniform(1, 9, 3000)])
    assert (np.abs(check_gap.signed_gap(model, points)) - cKDTree(skin).query(points)[0]).max() < 1e-3


def test_check_points_must_be_the_pinned_file(tmp_path):
    path = tmp_path / "body-checks.json"

    def read(checks, count=None, pinned="its own"):
        path.write_text(json.dumps(checks))
        own = sha256(path.read_bytes()).hexdigest()
        return check_step.read_checks(path, len(checks) if count is None else count, own if pinned == "its own" else pinned)

    good = [[0.0, 1.0, 2.0], [3.0, 4.0, 5.0]]
    assert np.array_equal(read(good), good)
    for wrong, text in ((dict(pinned=None), "pinned neither"), (dict(pinned="0" * 64), "not the pinned file"),
                        (dict(count=3), "no list of the 3 points")):
        with pytest.raises(ValueError, match=text):
            read(good, **wrong)
    for checks, text in (([], "no list"), ([good[0]] * 2, "repeats points"), ([good[0], [float("nan")] * 3], "not numbers")):
        with pytest.raises(ValueError, match=text):
            read(checks)


def test_a_bundle_that_does_not_match_or_pass_is_refused(tmp_path, monkeypatch):
    from airfoil_converter.tip import build
    from test_tip_offset import SETTINGS, STRAIGHT, wing

    files = build.build_tip("Test tip", *wing(STRAIGHT), SETTINGS, work_dir=None, supported=True)
    checks = json.dumps([[0.0, 1.0, 2.0], [3.0, 4.0, 5.0]]).encode()
    monkeypatch.setattr(check_step, "IntendedCap", lambda *_: SimpleNamespace(off=None))
    folder = tmp_path / "body"

    def read(sources=None, passes=True, pin=sha256(checks).hexdigest(), spoil=None):
        """Write the bundle as an inner body's, change what is asked, and read it."""
        report = json.loads(files["tip-report.json"])
        report.update(depth_mm=1.0, passes=passes, check_points={"count": 2, "sha256": pin},
                      cap={"start_height_mm": 1.0, "reach_mm": 2.0, "tip_mm": [0, 0, 0]})
        written = {**files, "tip-report.json": json.dumps(report).encode()}
        written.pop("SHA256SUMS.json")
        written["SHA256SUMS.json"] = json.dumps({k: sha256(v).hexdigest() for k, v in written.items()}).encode()
        folder.mkdir(exist_ok=True)
        for leaf, data in written.items():
            (folder / leaf).write_bytes(data + (b" " if leaf == spoil else b""))
        (tmp_path / "body-checks.json").write_bytes(checks)
        return check_step.read_bundle(tmp_path, "body", SimpleNamespace(sources=sources or {}))

    assert read().d == 1.0 and len(read().checks) == 2
    for wrong, text in ((dict(spoil="Test tip_le.sldcrv"), "checksum mismatch"), (dict(passes=False), "ready bundle"),
                        (dict(sources={"sections.json": "0" * 64}), "other FW-v1 files"),
                        (dict(pin="0" * 64), "not the pinned file"), (dict(pin=None), "pinned neither")):
        with pytest.raises(ValueError, match=text):
            read(**wrong)
