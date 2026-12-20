"""The inner-body checkers of design/inner-bodies/spike: sound bodies pass, damaged or misplaced ones fail.

The bodies are capsules: a cylinder along -x with its flat root at x = 0 and a round end, three faces like the real ones,
inside an outer capsule, so every wall and gap is known exactly.
"""

import math
import sys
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


def planned(d, name="body"):
    r = OUTER - d
    line = np.column_stack([np.linspace(0, -LENGTH, 200), np.zeros(200), np.full(200, r)])
    return SimpleNamespace(name=name, d=d, start=LENGTH, reach=r, tip=np.array([-LENGTH - r, 0.0, 0.0]), faces=3,
                           edges=line, checks=on_capsule(r))


@pytest.fixture
def occ(monkeypatch):
    pytest.importorskip("OCP")
    monkeypatch.setattr(check_step, "CELLS_MM", {"wing": 2.0, "winglet": 2.0, "edge": 2.0, "cap": 1.5, "crest": 0.7})


def capsule(r, bulge=1.0):
    """A solid of revolution; a bulge under 1 caves its end in without changing its faces, root or tip."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeWire
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeRevol
    from OCP.GC import GC_MakeArcOfCircle
    from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt
    from OCP.TopoDS import TopoDS

    half = bulge * r * math.sqrt(0.5)
    corners = [gp_Pnt(0, 0, 0), gp_Pnt(0, 0, r), gp_Pnt(-LENGTH, 0, r), gp_Pnt(-LENGTH - r, 0, 0)]
    wire = BRepBuilderAPI_MakeWire()
    wire.Add(BRepBuilderAPI_MakeEdge(corners[0], corners[1]).Edge())
    wire.Add(BRepBuilderAPI_MakeEdge(corners[1], corners[2]).Edge())
    wire.Add(BRepBuilderAPI_MakeEdge(GC_MakeArcOfCircle(corners[2], gp_Pnt(-LENGTH - half, 0, half), corners[3]).Value()).Edge())
    wire.Add(BRepBuilderAPI_MakeEdge(corners[3], corners[0]).Edge())
    face = BRepBuilderAPI_MakeFace(wire.Wire(), True).Face()
    made = BRepPrimAPI_MakeRevol(face, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0))).Shape()
    return TopoDS.Solid_s(check_step.parts(made, "solid")[0])


def moved(shape, *by):
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
    from OCP.gp import gp_Trsf, gp_Vec

    shift = gp_Trsf()
    shift.SetTranslation(gp_Vec(*by))
    return BRepBuilderAPI_Transform(shape, shift, True).Shape()


def check(shape, d, name="body"):
    return check_step.check_body(shape, planned(d, name), Capsule())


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
    assert len(body.failures) == 1 and "check points off the body" in body.failures[0]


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
