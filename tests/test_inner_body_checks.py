"""The checkers of built inner bodies: sound bodies pass, damaged or misplaced ones fail. Each limit has a body or an input
that only it stops. What reads and judges a solid is tried on both STEP checkers: S3F's in design/inner-bodies/spike, kept
as the record, and airfoil_converter.tip.step_check, made from it for any wing. How the latter reads its bundles is tested
in test_tip_inner_bundle.py.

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

from airfoil_converter.tip import step_check  # noqa: E402
from airfoil_converter.tip.line_cuts import Cuts  # noqa: E402

CHECKERS = {"spike": check_step, "general": step_check}

OUTER, LENGTH = 10.0, 30.0


class Capsule:
    """The outer skin, and heights along the axis."""

    outboard = np.array([-1.0, 0.0, 0.0])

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


def one_skin(off):
    """An intended cap of one skin, as a round end is: each point's distance to it, and a thickness that never limits."""
    def measure(points):
        values = np.broadcast_to(np.asarray(off(points), float), (len(points),))
        return values[None], np.full((1, len(points)), 100.0)
    return measure


def off_sphere(r):
    """How far points lie outside a round end of radius r."""
    return one_skin(lambda points: np.linalg.norm(np.asarray(points) + [LENGTH, 0, 0], axis=1) - r)


def last_two(points, r=8.5):
    """Which points lie in the last 2 mm under the tip."""
    return -np.asarray(points)[:, 0] > LENGTH + r - 2.0


def planned(d, name="body", **changes):
    r = OUTER - d
    line = np.column_stack([np.linspace(0, -LENGTH, 200), np.zeros(200), np.full(200, r)])
    plan = {"name": name, "d": d, "start": LENGTH, "reach": r, "tip": np.array([-LENGTH - r, 0.0, 0.0]), "faces": 3,
            "edges": line, "checks": on_capsule(r), "off_cap": off_sphere(r)}
    return SimpleNamespace(**{**plan, **changes})


@pytest.fixture(params=CHECKERS)
def checker(request, monkeypatch):
    """Runs a test on each STEP checker in turn: check_step is the one under test."""
    monkeypatch.setitem(globals(), "check_step", CHECKERS[request.param])


@pytest.fixture
def occ(checker, monkeypatch):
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
    assert body.record["cap_samples_off_the_intended_cap"]["cap"]["min_mm"] == pytest.approx(-0.3, abs=0.06)


@pytest.mark.parametrize("below, above, wrong", [(0.015, 0.025, False), (-0.015, -0.025, False), (0.025, 0.0, True),
                                                 (-0.025, 0.0, True), (0.0, 0.035, True), (0.0, -0.035, True)])
def test_the_cap_keeps_its_intended_shape(occ, below, above, wrong):
    """0.02 mm either way, and 0.03 mm in the last 2 mm under the tip: for the samples of the cap, and for the check
    points."""
    body = check(capsule(8.5), 1.5, off_cap=one_skin(lambda points: np.where(last_two(points), above, below)))
    assert says(body, "the cap is off its shape") == wrong and len(body.failures) == wrong
    points = on_capsule(8.5)
    out = (points + [LENGTH, 0, 0]) * [0, 1, 1] + np.minimum(points + [LENGTH, 0, 0], 0) * [1, 0, 0]
    out /= np.linalg.norm(out, axis=1)[:, None]
    body = check(capsule(8.5), 1.5, checks=points + out * np.where(last_two(points), above, below)[:, None])
    assert says(body, "check points off the body") == wrong and len(body.failures) == wrong


def test_the_looser_shape_limit_holds_in_the_last_2_mm_only(occ):
    three_under = lambda points: (-np.asarray(points)[:, 0] > LENGTH + 8.5 - 4.0) & ~last_two(points)  # noqa: E731
    body = check(capsule(8.5), 1.5, off_cap=one_skin(lambda points: np.where(three_under(points), 0.025, 0.0)))
    assert body.failures and says(body, "the cap is off its shape")


@pytest.mark.parametrize("kind", ["edge", "vertex"])
def test_a_tolerance_that_could_hide_a_slit_fails(occ, kind):
    from OCP.BRep import BRep_Builder

    sound = check(capsule(8.5), 1.5)
    assert max(sound.record["largest_tolerance_mm"].values()) < 1e-6
    shape = capsule(8.5)
    part = check_step.parts(shape, kind)[0]
    (BRep_Builder().UpdateEdge if kind == "edge" else BRep_Builder().UpdateVertex)(part, 3e-5)
    body = check(shape, 1.5)
    assert body.record["valid"] and body.failures == [f"an {kind} has a tolerance of 3e-05 mm, over 1e-05"]


def test_the_skin_is_sampled_as_finely_as_the_readme_says(checker):
    pytest.importorskip("OCP")

    class Wing(Capsule):
        def cell(self, points):
            return np.where(-points[:, 0] > LENGTH / 2, check_step.CELLS_MM["winglet"], check_step.CELLS_MM["wing"])

    body = check_step.check_body(capsule(8.5), planned(1.5), Wing())
    assert body.failures == []
    told = body.record["sampling"]["furthest_skin_from_a_point_mm_by_cell"]
    # wing, winglet, nose and tail, cap, crest
    assert set(told) == {"2.5", "1.5", "0.5", "0.2", "0.1"}
    for cell, furthest in (("2.5", 3.1), ("1.5", 1.8), ("0.5", 0.7), ("0.2", 0.25), ("0.1", 0.12)):
        assert told[cell] <= furthest, (cell, told[cell])
    # the skin within 0.9 mm of the planned edge line (along the top of the cylinder) has a sample within 0.7 mm
    from scipy.spatial import cKDTree

    turn = np.pi / 2 + np.linspace(-0.9, 0.9, 19) / 8.5
    band = np.array([[-x, 8.5 * math.cos(t), 8.5 * math.sin(t)] for x in np.arange(1, 29, 0.1) for t in turn])
    assert cKDTree(body.points).query(band)[0].max() <= 0.7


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


@pytest.mark.parametrize("by", [0.003, 0.03])
def test_a_root_off_the_centreline_fails(occ, by):
    # inside what the ends may miss
    body = check(moved(capsule(8.5), by, 0, 0), 1.5)
    assert says(body, "0 of them the root") and not says(body, "the ends miss")


def test_a_root_end_short_of_the_centreline_fails(occ):
    body = check(moved(capsule(8.5, length=LENGTH - 0.1), -0.1, 0, 0), 1.5)
    assert says(body, "the ends miss their plan: top +0.000 mm, root") and says(body, " -0.100 mm")


def test_the_root_is_square_to_the_wings_own_span():
    """The general checker's wings may run along any axis: this one along +y."""
    pytest.importorskip("OCP")
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
    from OCP.gp import gp_Ax1, gp_Dir, gp_Pnt, gp_Trsf

    turn = gp_Trsf()
    turn.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), -math.pi / 2)            # -x to +y
    roots = [face for face in step_check.parts(BRepBuilderAPI_Transform(capsule(8.5), turn, True).Shape(), "face")
             if step_check.is_root(face, np.array([0.0, 1.0, 0.0]))]
    assert len(roots) == 1 and not step_check.is_root(roots[0])
    # a wing that starts 60 mm outboard has its root there
    shifted = moved(BRepBuilderAPI_Transform(capsule(8.5), turn, True).Shape(), 0, 60, 0)
    faces = step_check.parts(shifted, "face")
    assert sum(step_check.is_root(face, np.array([0.0, 1.0, 0.0]), np.array([5.0, 60.0, 1.0])) for face in faces) == 1
    assert not any(step_check.is_root(face, np.array([0.0, 1.0, 0.0])) for face in faces)


def test_a_body_of_a_wing_that_starts_outboard_is_judged_from_its_own_root(checker, monkeypatch):
    if check_step is not step_check:
        pytest.skip("the spike's wing starts on the centre plane")
    pytest.importorskip("OCP")
    monkeypatch.setattr(step_check, "CELLS_MM", {"wing": 2.0, "winglet": 2.0, "edge": 2.0, "cap": 1.5, "crest": 0.7})
    out = np.array([-60.0, 0.0, 0.0])

    class Outboard(Capsule):
        """The outer capsule 60 mm further out."""

        root = (Capsule.outboard, out)

        def height(self, points):
            return super().height(points - out)

        def wall(self, points):
            return super().wall(points - out)

    plan = planned(1.5)
    plan = planned(1.5, tip=plan.tip + out, edges=plan.edges + out, checks=plan.checks + out,
                   off_cap=lambda points: off_sphere(8.5)(points - out))
    body = step_check.check_body(moved(capsule(8.5), *out), plan, Outboard())
    assert body.failures == [] and body.record["root_faces"] == 1
    assert body.record["ends"]["root_past_its_plane_mm"] == pytest.approx(0.0, abs=1e-6)
    short = step_check.check_body(moved(capsule(8.5, length=LENGTH - 0.1), *(out - [0.1, 0, 0])), plan, Outboard())
    assert short.record["ends"]["root_past_its_plane_mm"] == pytest.approx(-0.1, abs=1e-6)
    assert says(short, "0 of them the root") and says(short, "root -0.100 mm")
    # measured from the centre plane the same sound body fails
    monkeypatch.delattr(Outboard, "root")
    centred = step_check.check_body(moved(capsule(8.5), *out), plan, Outboard())
    assert says(centred, "0 of them the root") and says(centred, "root -60.000 mm")


def test_wall_a_rounded_nose_took_off_is_allowed_there_alone(checker):
    if check_step is not step_check:
        pytest.skip("the spike has no rounded noses")
    pytest.importorskip("OCP")
    # 0.02 mm too much wall all over, allowed within 1 mm of the planned edge along the top of the cylinder
    band = check(capsule(8.48), 1.5, rounded=(1.0, 0.02))
    assert says(band, "wall over the depth below the cap")
    assert not says(check(capsule(8.48), 1.5, rounded=(100.0, 0.02)), "wall")
    assert says(check(capsule(8.48), 1.5, rounded=(100.0, 0.01)), "wall over the depth")
    assert np.array_equal(band.rounded(np.array([[-10.0, 0, 8.48], [-10.0, 0, -8.48]])), [0.02, 0.0])


def test_the_wall_limit_holds_both_ways(occ):
    assert says(check(capsule(8.51), 1.5), "wall under the depth")
    # in the cap too: an end bulging 0.017 mm out
    body = check(capsule(8.5, bulge=1.002), 1.5)
    assert [failure for failure in body.failures if "wall" in failure] and says(body, "wall under the depth")
    assert not says(body, "below the cap")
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
    monkeypatch.setattr(check_step.Body, "distance_by_opencascade",
                        lambda self, points, faces: true(self, points, faces) - 0.005)
    failures = check_step.check_pair(shallow, deep, Capsule())["failures"]
    assert len(failures) == 1 and "the gap search and OpenCascade differ by 0.0050 mm" in failures[0]


def wavy():
    """A block 30 x 12 mm whose top has eight waves along x, 3 to 5 mm high: a skin with many hollows to search."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeWire
    from OCP.BRepPrimAPI import BRepPrimAPI_MakePrism
    from OCP.GeomAPI import GeomAPI_Interpolate
    from OCP.TColgp import TColgp_HArray1OfPnt
    from OCP.gp import gp_Pnt, gp_Vec

    x = np.linspace(30, 0, 241)
    rows = TColgp_HArray1OfPnt(1, len(x))
    for i, (a, b) in enumerate(zip(x, 3 + 2 * np.sin(8 * np.pi * x / 30) ** 2)):
        rows.SetValue(i + 1, gp_Pnt(float(a), 0, float(b)))
    top = GeomAPI_Interpolate(rows, False, 1e-9)
    top.Perform()
    wire = BRepBuilderAPI_MakeWire()
    wire.Add(BRepBuilderAPI_MakeEdge(top.Curve()).Edge())
    for a, b in (((0, 0, 3), (0, 0, 0)), ((0, 0, 0), (30, 0, 0)), ((30, 0, 0), (30, 0, 3))):
        wire.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(*a), gp_Pnt(*b)).Edge())
    solid = BRepPrimAPI_MakePrism(BRepBuilderAPI_MakeFace(wire.Wire()).Face(), gp_Vec(0, 12, 0)).Shape()
    plan = SimpleNamespace(name="wavy", d=1.5, start=np.inf, reach=1.0, tip=np.zeros(3), faces=6, edges=np.zeros((1, 3)))
    return check_step.Body(solid, plan, Capsule())


def test_the_gap_search_finds_the_nearest_point_on_a_skin_of_many_hollows(occ):
    body = wavy()
    rng = np.random.default_rng(0)
    points = np.column_stack([rng.uniform(4, 26, 800), rng.uniform(1, 11, 800), rng.uniform(1, 4.5, 800)])
    points = points[points[:, 2] < 2.95 + 2 * np.sin(8 * np.pi * points[:, 0] / 30) ** 2]
    # and 0.125 mm under the waves, up to the side walls
    top = next(face for face in body.faces if face.near[:, 2].max() > 4)
    under = []
    inside = np.flatnonzero((top.near[:, 1] > 0.05) & (top.near[:, 1] < 11.95))
    for u, v in top.uv[rng.choice(inside, 800)]:
        at, a, b, *_ = top.jet(u, v)
        normal = np.cross(a, b) * top.out
        under.append(at - 0.125 * normal / np.linalg.norm(normal))
    points = np.vstack([points, under])
    gap = body.gap(points)
    assert (gap > 0).all()
    assert np.abs(gap - body.distance_by_opencascade(points, body.faces)).max() < 1e-6


def test_the_gap_search_starts_past_the_nearest_part_of_the_mesh(occ):
    # 0.29 mm of wall between a block's flat side and a round hole. The hole's mesh stands off its face, so at x = 100.2
    # the flat side is nearest by the mesh, 0.15 mm away, and the hole by the faces, 0.1403.
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCylinder
    from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt

    axis = gp_Ax2(gp_Pnt(100, -1, 60.29), gp_Dir(0, 1, 0), gp_Dir(math.cos(0.01), 0, math.sin(0.01)))
    block = BRepPrimAPI_MakeBox(gp_Pnt(0, 0, 0), gp_Pnt(200, 10, 160)).Shape()
    solid = BRepAlgoAPI_Cut(block, BRepPrimAPI_MakeCylinder(axis, 60.0, 12).Shape()).Shape()
    plan = SimpleNamespace(name="hole", d=1.5, start=np.inf, reach=1.0, tip=np.zeros(3), faces=7, edges=np.zeros((1, 3)))
    body = check_step.Body(solid, plan, Capsule())
    points = np.column_stack([np.linspace(97, 103, 61), np.full(61, 5.03), np.full(61, 0.15)])
    assert np.abs(body.gap(points) - body.distance_by_opencascade(points, body.faces)).max() < 1e-6


@pytest.mark.parametrize("in_the_caps", [False, True])
def test_a_gap_too_small_never_reads_as_allowed(occ, in_the_caps):
    # 0.125 mm from the side wall and 0.15 mm under the bottom of a hollow: the true gap is 0.125, 0.025 short of 0.15
    shallow, point = wavy(), np.array([[18.75, 11.875, 2.85]])
    assert shallow.distance_by_opencascade(point, shallow.faces)[0] == pytest.approx(0.125, abs=1e-9)
    deep = SimpleNamespace(name="deep", d=1.65, points=point, region=np.array(["wing"], dtype=object),
                           planned=SimpleNamespace(start=-1.0 if in_the_caps else np.inf))
    outer = SimpleNamespace(height=lambda points: np.zeros(len(points)))
    pair = check_step.check_pair(shallow, deep, outer)
    text = "gap under 0.15 mm in the caps: -0.0250" if in_the_caps else "gap off 0.15 mm below the caps: -0.0250"
    assert [failure for failure in pair["failures"] if failure.startswith(text)], pair["failures"]


@pytest.mark.parametrize("where, by", [("lowest", -0.0101), ("highest", 0.0101), ("random", 0.002)])
def test_a_search_off_opencascade_fails_the_pair_wherever_it_is_read(occ, monkeypatch, where, by):
    # one point read wrongly, so that it is among the lowest readings, the highest, or in the middle and one of the 300
    # at random; the deeper body stands 0.005 mm off centre, so that the gaps differ
    shallow, deep = check(capsule(8.5), 1.5), check(moved(capsule(8.35), 0, 0, 0.005), 1.65)
    checked = np.random.default_rng(0).choice(len(deep.points), min(300, len(deep.points)), replace=False)
    order = np.argsort(shallow.gap(deep.points))
    middle = order[len(order) // 3:len(order) // 2]
    i = next(i for i in middle if (i in checked) == (where == "random"))
    true, wrong = check_step.Body.gap, deep.points[i]
    monkeypatch.setattr(check_step.Body, "gap", lambda self, points: true(self, points) + by * (points == wrong).all(axis=1))
    rank = np.flatnonzero(np.argsort(shallow.gap(deep.points)) == i)[0]
    assert {"lowest": rank < 100, "highest": rank >= len(order) - 100, "random": 100 <= rank < len(order) - 100}[where]
    failures = check_step.check_pair(shallow, deep, Capsule())["failures"]
    assert any(f"the gap search and OpenCascade differ by {abs(by):.4f} mm" in text for text in failures), failures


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


# A wafer: the closing end of a thin cap, upper and lower skins meeting along the nose, the tail and a straight top, and
# a flat root at x = 0, like the real bodies' three faces. Heights run along -x; it is 0.18 mm thick 1 mm under the top.
H, CHORD, THICK, DENT_U = 6.0, 8.0, 0.6, 5 / 6


def wafer_point(u, v, dent=0.0):
    """The upper skin at u from 0 (root) to 1 (top) and v from -1 (nose) to 1 (tail), dented dent mm in at u = DENT_U."""
    half = 0.5 * THICK * (1 - u * u)
    bump = dent * math.exp(-((u - DENT_U) * H / 0.4) ** 2 - (v * CHORD / 2 / 0.8) ** 2) * (1 - v * v) * (1 - u) / (1 - DENT_U)
    return np.array([-H * u, half * (1 - v * v) - bump, 0.5 * CHORD * (1 - 0.5 * u) * v])


def wafer(dent=0.0):
    """The solid, both skins dented alike, toward each other."""
    return two_skins(lambda u, v: wafer_point(u, v, dent))


def two_skins(point, us=np.linspace(0, 1, 49), vs=np.linspace(-1, 1, 49)):
    """The solid between a skin through point(u, v) and its mirror image in the plane y = 0, closed by its flat root."""
    from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeSolid,
                                    BRepBuilderAPI_MakeWire, BRepBuilderAPI_Sewing)
    from OCP.GeomAPI import GeomAPI_PointsToBSplineSurface
    from OCP.TColgp import TColgp_Array2OfPnt
    from OCP.TopoDS import TopoDS
    from OCP.gp import gp_Pnt

    sew, root = BRepBuilderAPI_Sewing(1e-6), BRepBuilderAPI_MakeWire()
    for flip in (1, -1):
        grid = TColgp_Array2OfPnt(1, len(us), 1, len(vs))
        for i, u in enumerate(us):
            for j, v in enumerate(vs):
                grid.SetValue(i + 1, j + 1, gp_Pnt(*map(float, point(u, v) * [1, flip, 1])))
        fit = GeomAPI_PointsToBSplineSurface()
        fit.Interpolate(grid)
        surface = fit.Surface()
        sew.Add(BRepBuilderAPI_MakeFace(surface, 1e-7).Face())
        root.Add(BRepBuilderAPI_MakeEdge(surface.UIso(surface.Bounds()[0])).Edge())
    sew.Add(BRepBuilderAPI_MakeFace(root.Wire(), True).Face())
    sew.Perform()
    solid = BRepBuilderAPI_MakeSolid(TopoDS.Shell_s(sew.SewedShape())).Solid()
    return solid if check_step.volume_of(solid) > 0 else TopoDS.Solid_s(solid.Reversed())


def wafer_cap():
    """The intended cap of the undented wafer."""
    rows = []
    for u in np.linspace(0, 1, 41):
        row = {"le": wafer_point(u, -1.0), "te": wafer_point(u, 1.0)}
        for f in check_step.IntendedCap.FRACTIONS:
            row["upper", f] = wafer_point(u, 2 * f - 1)
            row["lower", f] = wafer_point(u, 2 * f - 1) * [1, -1, 1]
        rows.append(row)
    return check_step.IntendedCap(rows)


class Around:
    """Whatever lies round a wafer: heights along -x, and a wall 0.1 mm over the depth."""

    outboard = np.array([-1.0, 0.0, 0.0])

    def height(self, points):
        return -np.asarray(points, float)[:, 0]

    def cell(self, points):
        return np.full(len(points), 2.0)

    def wall(self, points):
        return np.full(len(points), 1.1), np.full(len(points), "wing", dtype=object)


@pytest.fixture
def cap_of_wafer(checker):
    return wafer_cap()


def check_wafer(dent, cap, monkeypatch, solid=None, crest=0.25):
    monkeypatch.setitem(check_step.CELLS_MM, "cap", 0.25)
    monkeypatch.setitem(check_step.CELLS_MM, "crest", crest)
    nose = np.array([wafer_point(u, -1.0) for u in np.linspace(0, 1, 100)])
    checks = np.array([wafer_point(u, v) * [1, flip, 1] for u in np.linspace(0.05, 0.6, 12)
                       for v in np.linspace(-0.9, 0.9, 13) for flip in (1, -1)])
    plan = SimpleNamespace(name="wafer", d=1.0, start=-0.5, reach=H + 0.5, tip=np.array([-H, 0.0, 0.0]), faces=3,
                           edges=np.vstack([nose, nose * [1, 1, -1]]), checks=checks, off_cap=cap.off)
    return check_step.check_body(solid or wafer(dent), plan, Around())


def test_the_intended_cap_is_measured_signed_to_each_skin(cap_of_wafer):
    up = np.array([0.0, 0.01, 0.0])
    on = wafer_point(0.5, 0.3)
    off, thick = cap_of_wafer.off(np.array([on + up, on - up, (on + up) * [1, -1, 1]]))
    # nearly flat here: 0.01 mm along y is all but 0.01 mm along the normal
    assert off[0, :2] == pytest.approx([0.01, -0.01], abs=2e-4)
    assert off[1, 2] == pytest.approx(0.01, abs=2e-4)
    assert off[0, 2] == pytest.approx(-0.01 - 2 * on[1], rel=0.005) and off[1, 0] == pytest.approx(-0.01 - 2 * on[1], rel=0.005)
    assert thick[0, :2] == pytest.approx([2 * on[1]] * 2, rel=0.02)


def test_a_sound_wafer_passes(cap_of_wafer, monkeypatch):
    body = check_wafer(0.0, cap_of_wafer, monkeypatch)
    assert body.failures == [] and sorted(body.record["cap_skin_of_each_face"]) == [0, 1]
    assert body.record["cap_skins_apart"]["last 2 mm"]["least_share_of_intended"] > 0.95


def test_a_cap_with_its_skins_crossed_fails(cap_of_wafer, monkeypatch):
    # 0.14 mm in from each skin 1 mm under the top, where the cap is 0.18 mm thick: each skin passes the other
    body = check_wafer(0.14, cap_of_wafer, monkeypatch)
    assert says(body, "the cap is off its shape: -0.1") and says(body, "the cap's skins cross")
    # and by the skins alone
    monkeypatch.setattr(check_step, "SHAPE_MM", 1.0)
    monkeypatch.setattr(check_step, "CREST_SHAPE_MM", 1.0)
    body = check_wafer(0.14, cap_of_wafer, monkeypatch)
    assert not says(body, "the cap is off its shape") and says(body, "the cap's skins cross")


def test_a_cap_with_one_skin_twice_fails(cap_of_wafer, monkeypatch):
    def upper_only(points):
        off, thick = cap_of_wafer.off(points)
        return off[[0, 0]], thick[[0, 0]]

    body = check_wafer(0.0, SimpleNamespace(off=upper_only), monkeypatch)
    assert body.record["cap_skin_of_each_face"] == [0, 0] and says(body, "no face is the cap's lower skin")


def test_a_face_is_the_skin_most_of_its_samples_lie_on(cap_of_wafer, monkeypatch):
    # an eighth of the upper face read 50 mm off the upper skin does not make it the lower
    def far_at_the_tail(points):
        off, thick = cap_of_wafer.off(points)
        off[0] += np.where(np.asarray(points)[:, 2] > 3.0, 50.0, 0.0)
        return off, thick

    body = check_wafer(0.0, SimpleNamespace(off=far_at_the_tail), monkeypatch)
    assert sorted(body.record["cap_skin_of_each_face"]) == [0, 1] and says(body, "the cap is off its shape")


def test_cap_skins_too_close_fail(cap_of_wafer, monkeypatch):
    # 0.06 mm in from each: 0.06 of the 0.18 mm intended left between them
    monkeypatch.setattr(check_step, "SHAPE_MM", 1.0)
    monkeypatch.setattr(check_step, "CREST_SHAPE_MM", 1.0)
    body = check_wafer(0.06, cap_of_wafer, monkeypatch)
    assert body.failures and all("under 0.5 of the intended thickness apart" in text for text in body.failures)


# ---------------------------------------------------------------- a skin cut across at its sections
# The wafer brought to a point at its top, as the real bodies end, whole or cut across at LEAF_CUTS. kink turns both skins
# by that many degrees at the last cut.
LEAF_CUTS = (0.3, 0.7)


def leaf_point(u, v, kink=0.0):
    last = LEAF_CUTS[-1]
    turned = math.tan(math.radians(kink)) * H * max(u - last, 0.0) * (1 - u) / (1 - last)
    return np.array([-H * u, (0.5 * THICK * (1 - u * u) + turned) * (1 - v * v), 0.5 * CHORD * (1 - u) * v])


def leaf(cuts=LEAF_CUTS, kink=0.0, crease=None):
    """crease, (half its width in v, degrees), turns both skins at the last cut in the middle of the chord alone."""
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakeSolid, BRepBuilderAPI_Sewing
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire
    from OCP.Geom import Geom_BezierSurface
    from OCP.TColgp import TColgp_Array2OfPnt
    from OCP.TopoDS import TopoDS
    from OCP.gp import gp_Pnt

    sew, root, ends = BRepBuilderAPI_Sewing(1e-6), BRepBuilderAPI_MakeWire(), (0.0, *cuts, 1.0)
    for flip in (1, -1):
        for low, high in zip(ends[:-1], ends[1:]):
            # the points are quadratic in u and in v, so three each way make the patch exactly
            at = np.array([[leaf_point(u, v, kink) * [1, flip, 1] for v in (-1, 0, 1)] for u in (low, 0.5 * (low + high), high)])
            for axis in (0, 1):
                first, middle, last = np.moveaxis(at, axis, 0)
                at = np.stack([first, 2 * middle - 0.5 * (first + last), last], axis)
            poles = TColgp_Array2OfPnt(1, 3, 1, 3)
            for i, j in np.ndindex(3, 3):
                poles.SetValue(i + 1, j + 1, gp_Pnt(*map(float, at[i, j])))
            surface = Geom_BezierSurface(poles)
            if crease and low == cuts[-1]:
                surface = creased(surface, *crease, flip)
            sew.Add(BRepBuilderAPI_MakeFace(surface, 1e-7).Face())
            if low == 0.0:
                root.Add(BRepBuilderAPI_MakeEdge(surface.UIso(0.0)).Edge())
    sew.Add(BRepBuilderAPI_MakeFace(root.Wire(), True).Face())
    sew.Perform()
    solid = BRepBuilderAPI_MakeSolid(TopoDS.Shell_s(sew.SewedShape())).Solid()
    return solid if step_check.volume_of(solid) > 0 else TopoDS.Solid_s(solid.Reversed())


def creased(surface, half, degrees, flip):
    """A patch of the leaf turned at its first section, over |v| < half: three stretches between knots of its own there, and
    the one pole over them in the row next to the section moved. The section itself stays as it is."""
    from OCP.GeomConvert import GeomConvert
    from OCP.gp import gp_Pnt

    spline = GeomConvert.SurfaceToBSplineSurface_s(surface)
    for v in (-half, -half / 3, half / 3, half):
        spline.InsertVKnot(0.5 + 0.5 * v, 1, 1e-12)
    pole = spline.Pole(2, 4)
    # its share is 0.75 in the middle, and the patch goes up by twice what the row does over its whole height
    lift = math.tan(math.radians(degrees)) * H * (1 - LEAF_CUTS[-1]) / (2 * 0.75)
    spline.SetPole(2, 4, gp_Pnt(pole.X(), pole.Y() + flip * lift, pole.Z()))
    return spline


def check_leaf(monkeypatch, shape, sections=(0.0, *LEAF_CUTS), **changes):
    pytest.importorskip("OCP")
    for cell in ("cap", "crest"):
        monkeypatch.setitem(step_check.CELLS_MM, cell, 0.25)
    rows = []
    for u in np.append(np.linspace(0, 0.99, 41), 0.9995):                 # short of the point, as from_cap's are
        rows.append({"le": leaf_point(u, -1.0), "te": leaf_point(u, 1.0),
                     **{("upper", f): leaf_point(u, 2 * f - 1) for f in step_check.IntendedCap.FRACTIONS},
                     **{("lower", f): leaf_point(u, 2 * f - 1) * [1, -1, 1] for f in step_check.IntendedCap.FRACTIONS}})
    across, nose = np.linspace(-1, 1, 401), np.array([leaf_point(u, -1.0) for u in np.linspace(0, 1, 100)])
    plan = {"name": "leaf", "d": 1.0, "start": -0.5, "reach": H + 0.5, "tip": np.array([-H, 0.0, 0.0]), "faces": 3,
            "body": {"faces": 3, "edges": 4, "vertices": 3}, "edges": np.vstack([nose, nose * [1, 1, -1]]),
            "sections": [{half: np.array([leaf_point(u, v) * [1, flip, 1] for v in across])
                          for half, flip in (("upper", 1), ("lower", -1))} for u in sections],
            "checks": np.array([leaf_point(u, v) for u in np.linspace(0.05, 0.6, 12) for v in np.linspace(-0.9, 0.9, 13)]),
            "off_cap": step_check.IntendedCap(rows).off}
    return step_check.check_body(shape, SimpleNamespace(**{**plan, **changes}), Around())


def test_a_smooth_skin_may_be_whole_or_cut_at_every_section(monkeypatch):
    pytest.importorskip("OCP")
    whole, cut = check_leaf(monkeypatch, leaf(())), check_leaf(monkeypatch, leaf())
    assert whole.failures == [] and cut.failures == []
    assert whole.record["topology"] == {"is": "as planned", "faces": 3, "edges": 4, "vertices": 3}
    told = cut.record["topology"]
    assert {k: told[k] for k in ("is", "faces", "edges", "vertices", "seams")} == {
        "is": "cut at every section", "faces": 7, "edges": 12, "vertices": 7, "seams": 4}
    assert 0 <= told["worst_seam_deg"] < 0.001


def test_a_creased_seam_fails(monkeypatch):
    pytest.importorskip("OCP")
    slight, creased = (check_leaf(monkeypatch, leaf(kink=kink)) for kink in (0.04, 0.07))
    assert slight.failures == [] and slight.record["topology"]["worst_seam_deg"] == pytest.approx(0.04, rel=0.05)
    text, = creased.failures                                          # nothing else is wrong with it
    assert "a seam between two faces is creased: 0.07" in text and "(2 seams)" in text
    assert creased.record["topology"]["worst_seam_at"][0] == pytest.approx(-H * LEAF_CUTS[-1], abs=1e-3)


@pytest.mark.parametrize("half, degrees", [(0.02, 0.1), (0.01, 5.0), (0.002, 0.1)])
def test_a_crease_over_a_small_part_of_a_seam_fails(monkeypatch, half, degrees):
    pytest.importorskip("OCP")
    body = check_leaf(monkeypatch, leaf(crease=(half, degrees)))
    assert says(body, "a seam between two faces is creased") and says(body, "(2 seams)")
    assert body.record["topology"]["worst_seam_deg"] == pytest.approx(degrees, rel=0.03)
    assert body.record["topology"]["worst_seam_at"] == pytest.approx([-H * LEAF_CUTS[-1], 0.153, 0.0], abs=0.01)


def test_a_skin_cut_in_any_other_way_fails(monkeypatch):
    pytest.importorskip("OCP")
    one_short = check_leaf(monkeypatch, leaf(LEAF_CUTS[:1]))
    assert one_short.failures == ["5 faces, not the planned 3 nor the 7 of a body cut at every section"]
    elsewhere = check_leaf(monkeypatch, leaf((0.3, 0.65)))
    assert elsewhere.failures == ["7 faces, but not cut at its sections: not one seam along the upper half of section 3, "
                                  "lower half of section 3"]
    miscounted = check_leaf(monkeypatch, leaf(), body={"faces": 3, "edges": 5, "vertices": 3})
    assert len(miscounted.failures) == 1 and "and not cut at its sections" in miscounted.failures[0]


@pytest.fixture
def general(monkeypatch):
    """The general checker alone: the spike's calls every negative reading a crossing."""
    pytest.importorskip("OCP")
    monkeypatch.setitem(globals(), "check_step", step_check)
    monkeypatch.setattr(step_check, "SHAPE_MM", 1.0)                       # so that the skins alone are judged
    monkeypatch.setattr(step_check, "CREST_SHAPE_MM", 1.0)


@pytest.mark.parametrize("by", [0.02, 0.005, 0.002])
def test_skins_that_cross_by_a_hair_fail(general, monkeypatch, by):
    # past each other by that much over about 1.5 by 2 mm, a third of the way under the top
    def point(u, v):
        x, y, z = wafer_point(u, v)
        share = math.exp(-((u - 0.6) * H / 1.0) ** 4 - (v * CHORD / 2 / 1.4) ** 4)
        return np.array([x, (1 - share) * y - share * by / 2, z])

    body = check_wafer(0.0, wafer_cap(), monkeypatch, two_skins(point, np.linspace(0, 1, 97), np.linspace(-1, 1, 97)))
    text = next(text for text in body.failures if "the cap's skins cross" in text)
    assert float(text.split(": ")[1].split(" mm")[0]) == pytest.approx(-by, abs=6e-4)
    told = body.record["facing_ridges"]
    assert told["negative_readings"] >= 10 and told["points"] < 0.5 * told["negative_readings"]


def narrow_crossing(by, wide):
    """The wafer with its skins past each other by that much over 0.06 by 0.15 to 0.35 mm, just under the top."""
    def point(u, v):
        x, y, z = wafer_point(u, v)
        share = math.exp(-(((1 - u) * H - 0.05) / 0.03) ** 4 - (v * CHORD / 2 / wide) ** 4)
        return np.array([x, (1 - share) * y - share * by / 2, z])

    return two_skins(point, np.r_[np.linspace(0, 0.9, 20), np.linspace(0.91, 1, 91)],
                     np.r_[np.linspace(-1, -0.3, 15), np.linspace(-0.28, 0.28, 57), np.linspace(0.3, 1, 15)])


@pytest.mark.parametrize("by, wide", [(0.02, 0.15), (0.01, 0.1), (0.005, 0.1), (0.005, 0.2)])
def test_skins_that_cross_in_a_narrow_place_fail(general, monkeypatch, by, wide):
    # OpenCascade's own cutter misses these cuts
    body = check_wafer(0.0, wafer_cap(), monkeypatch, narrow_crossing(by, wide), crest=0.1)
    assert body.layers(np.array([[-H + 0.05, 0.0, 0.0]])).tolist() == [-1.0]
    assert says(body, "the cap's skins cross")
    told = body.record["facing_ridges"]
    assert told["negative_readings"] >= 4 and told["points"] == told["not_settled"] == 0


def test_a_sliver_beside_either_end_of_the_way_counts_as_crossed(general, monkeypatch):
    # a real crossed sliver 0.02 mm thick at one end of a way 0.6 mm long that is air from there on. The way is set here: on
    # the wafer the nearest point of the other skin is never that far beyond a sliver, as it is beside the tip of S3F 2.60
    body = check_wafer(0.0, wafer_cap(), monkeypatch, narrow_crossing(0.02, 0.15), crest=0.1)
    beside, away = np.array([-H + 0.05, -0.01, 0.0]), np.array([-H + 0.05, 0.59, 0.0])
    skin = np.array(body.record["cap_skin_of_each_face"])
    for start, end in ((beside, away), (away, beside)):
        monkeypatch.setattr(body, "nearest_by_opencascade", lambda *_, end=end: end)
        way = body.toward_other_skin(start[None], np.array([0]), skin)[0]
        assert sorted(way) == [-1.0] * 2 + [0.0] * (len(way) - 2)
        assert step_check.crossed_skins(body, start[None], np.array([0]), skin, np.array([-0.01])).all()


def ridged_point(u, v):
    """The wafer with a ridge along each skin's top, 0.02 mm at the most over the line where the two skins meet, and so an
    open groove between them: what SolidWorks leaves beside the tip."""
    x, y, z = wafer_point(u, v)
    w = (1 - u) / 0.005
    return np.array([x - 0.02 * (1 - v * v) * w * math.exp(1 - w), y, z])


def test_two_ridges_with_air_between_are_reported_not_failed(general, monkeypatch):
    fine = np.r_[0.0, np.linspace(0.0005, 0.03, 60), np.geomspace(0.033, 1.0, 30)]
    body = check_wafer(0.0, wafer_cap(), monkeypatch, two_skins(ridged_point, (1 - fine)[::-1]))
    assert body.failures == []
    # points on the groove's two walls, whether or not the sampling met them: the ridges' tops are about 0.001 down
    facing = lambda w: np.array([ridged_point(1 - w, v) * [1, flip, 1] for v in (-0.5, -0.2, 0.0, 0.2, 0.4)  # noqa: E731
                                 for flip in (1, -1)])
    walls = facing(0.0005)
    skin = np.array(body.record["cap_skin_of_each_face"])
    upper = next(n for n, face in enumerate(body.faces) if skin[n] >= 0 and face.near[:, 1].mean() > 0)
    owner = np.where(walls[:, 1] > 0, upper, 1 - upper)
    apart = body.apart(walls, owner, skin)
    assert (apart < 0).sum() >= 6 and apart.min() < -0.0003                # they read like a crossing
    crossed = step_check.crossed_skins(body, walls, owner, skin, apart)
    told = body.record["facing_ridges"]
    assert not crossed.any() and told["points"] == (apart < 0).sum()
    assert told["largest_reading_mm"] == pytest.approx(-apart.min()) and str([0] * 9) in told["in_material_at_places"]
    # from the far side of its own ridge the way starts in material: that is not told from a crossing, so it fails
    far = facing(0.002)
    below = body.apart(far, owner, skin)
    assert (below < 0).any() and step_check.crossed_skins(body, far, owner, skin, below).any()
    # one that the rays cannot tell counts as crossed, and so do those past the number looked into
    monkeypatch.setattr(step_check, "MOST_CROSSINGS", 2)
    assert step_check.crossed_skins(body, walls, owner, skin, apart).sum() == (apart < 0).sum() - 2
    monkeypatch.setattr(step_check, "RAYS_AGREE", len(step_check.RAYS) + 1)
    assert step_check.crossed_skins(body, walls, owner, skin, apart).sum() == (apart < 0).sum()
    # nothing but air all the way is a pair of ridges
    monkeypatch.setattr(step_check, "MOST_CROSSINGS", 300)
    for places, ridges in (([0, 0, 0, 0, 0], True), ([1, 1, 1, 1, 1], False), ([0, 0, 1, 0, 0], False),
                           ([0, 0, -1, 0, 0], False), ([0, 0, math.nan, 0, 0], False)):
        monkeypatch.setattr(body, "toward_other_skin", lambda points, *_: np.array([places] * len(points)))  # noqa: B023
        assert step_check.crossed_skins(body, walls, owner, skin, apart).any() != ridges


def test_layers_count_material_and_air(general, monkeypatch):
    body = check_wafer(0.0, wafer_cap(), monkeypatch)
    inside, above, beyond = [-3.0, 0.0, 0.5], [-3.0, 1.0, 0.5], [-7.0, 0.0, 0.0]
    assert body.layers(np.array([inside, above, beyond])).tolist() == [1.0, 0.0, 0.0]
    # and close to the skins and to the edge at the top, where they meet
    rng = np.random.default_rng(1)
    u, v, share = rng.uniform(0.5, 0.9999, 200), rng.uniform(-0.99, 0.99, 200), rng.uniform(0.9, 1.1, 200)
    near = np.array([wafer_point(*at) for at in zip(u, v)]) * np.column_stack([np.ones(200), share, np.ones(200)])
    assert np.array_equal(body.layers(near), np.where(share < 1, 1.0, 0.0))


def test_a_count_that_cannot_be_settled_is_none(general, monkeypatch):
    solid, up = wafer(), np.array([0.0, 1.0, 0.0])
    cuts = Cuts(check_step.parts(solid, "face"), check_step.parts(solid, "edge"))
    assert cuts.layers([-3.0, 0.0, 0.5], up) == 1 and cuts.layers([-3.0, -1.0, 0.5], up) == 0
    on, edge = wafer_point(0.5, 0.0), wafer_point(0.5, -1.0)
    assert cuts.layers(on, up) is None                                       # on a face
    assert cuts.layers(edge - up, up) is None and cuts.layers(edge - up + [0, 0, 1e-5], up) is None       # through an edge
    assert cuts.layers(edge - up + [0, 0, 1e-3], up) == 0
    # along the skin's own tangent at its thickest line: it touches there, and does not cut
    along = wafer_point(0.0, 0.0) - wafer_point(0.0, 0.0) * [0, 1, 0] + [-1e-3, 0.0, 0.0]
    top = wafer_point(1e-3 / H, 0.0)
    assert cuts.layers([along[0], top[1], -10.0], [0.0, 0.0, 1.0]) is None
    # a face that is no plane, Bezier or B-spline settles nothing
    round_end = capsule(8.5)
    assert Cuts(check_step.parts(round_end, "face"), check_step.parts(round_end, "edge")).layers([-3.0, 0.0, 0.0], up) is None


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


def lens_sections(radius, lift=0.0):
    sections = []
    for y in (-15.0, -5.0, 5.0, 15.0):
        upper = lens_points(radius) + [0, y, lift]
        lower = (lens_points(radius) * [1, 1, -1])[::-1] + [0, y, lift]
        every = list(range(len(upper)))
        sections.append({"upper": upper, "lower": lower, "anchors": {"upper": every, "lower": every}})
    return sections


def lens_model(radius, lift=0.0):
    return check_gap.inner.InnerModel(lens_sections(radius, lift))


def skin_of(model):
    return np.vstack([s.sample(1.5, np.arange(0.0, s.M, 5.0)) for s in model.halves])


def test_the_gap_between_bundles_is_signed_and_judged():
    shallow = lens_model(ARC)
    points = skin_of(lens_model(ARC - 0.15))
    gap = check_gap.signed_gap(shallow, points)
    assert np.abs(gap - 0.15).max() < 1e-3        # the model's own curves are splines through 41 points
    below = np.full(len(points), "winglet", dtype=object)
    assert check_gap.judge(gap, below, 0.15, points) == []
    touching = skin_of(lens_model(ARC - 0.15, lift=0.15))
    assert check_gap.judge(check_gap.signed_gap(shallow, touching), below[:len(touching)], 0.15, touching)
    assert check_gap.signed_gap(shallow, skin_of(lens_model(ARC + 0.15))).max() < 0
    tail = round_the_tail(ARC)
    assert np.array_equal(check_gap.signed_gap(shallow, tail) > 0, in_lens(tail, ARC))


def test_the_gap_in_the_caps_may_fall_short_by_a_micrometre_only():
    points, capped = np.zeros((1, 3)), np.array(["cap"], dtype=object)
    assert check_gap.judge(np.array([0.1495]), capped, 0.15, points) == []
    assert check_gap.judge(np.array([0.1485]), capped, 0.15, points)
    assert check_gap.judge(np.array([0.1485]), np.array(["winglet"], dtype=object), 0.15, points) == []


def test_the_gap_limits_between_bundles():
    points, below = np.zeros((1, 3)), np.array(["winglet"], dtype=object)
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
    pin = sha256(checks).hexdigest()
    monkeypatch.setattr(check_step, "IntendedCap", SimpleNamespace(from_wing=lambda *_: SimpleNamespace(off=None)))
    made = {"start": 1.0, "tip": [0.0, 0.0, 0.0]}
    monkeypatch.setattr(check_step.build_spike, "Cap", lambda wing, d, start_y, reach, close: SimpleNamespace(d=d, **made))
    folder = tmp_path / "body"

    def read(sources=None, passes=True, pin=pin, spoil=None, body=None, spike_pin=None, name="body"):
        """Write the bundle as an inner body's, change what is asked, and read it."""
        report = json.loads(files["tip-report.json"])
        report.update(depth_mm=1.0, passes=passes, check_points={"count": 2, "sha256": pin},
                      cap={"start_y_mm": 0.5, "start_height_mm": 1.0, "reach_mm": 2.0, "tip_mm": [0, 0, 0],
                           "closes_at_chord": 0.5, "sections_up_to": 0.15, "guide_row_ratio": 0.6})
        written = {**files, "tip-report.json": json.dumps(report).encode()}
        written.pop("SHA256SUMS.json")
        written["SHA256SUMS.json"] = json.dumps({k: sha256(v).hexdigest() for k, v in written.items()}).encode()
        folder.mkdir(exist_ok=True)
        for leaf, data in written.items():
            (folder / leaf).write_bytes(data + (b" " if leaf == spoil else b""))
        (tmp_path / "body-checks.json").write_bytes(checks)
        settings = {"bodies": {name: {"depth": 1.0, "start_y": 0.5, "reach": 2.0, **(body or {})}}, "close_at_chord": 0.5,
                    "cap_sections_up_to": 0.15, "guide_row_ratio": 0.6, "checks_sha256": {name: spike_pin} if spike_pin else {}}
        return check_step.read_bundle(tmp_path, "body", SimpleNamespace(sources=sources or {}), settings)

    found = read()
    assert found.d == 1.0 and len(found.checks) == 2 and found.start == 1.0 and found.reach == 2.0
    assert found.bundle["checks_sha256"] == pin and len(found.bundle["manifest_sha256"]) == 64
    assert len(read(pin=None, spike_pin=pin).checks) == 2 and len(read(spike_pin=pin).checks) == 2
    for wrong, text in ((dict(spoil="Test tip_le.sldcrv"), "checksum mismatch"), (dict(passes=False), "ready bundle"),
                        (dict(sources={"sections.json": "0" * 64}), "other FW-v1 files"),
                        (dict(pin="0" * 64), "not the pinned file"), (dict(pin=None), "pinned neither"),
                        (dict(pin=None, spike_pin="0" * 64), "not the pinned file"),
                        (dict(spike_pin="0" * 64), "pinned to two files"), (dict(name="other"), "not a body of spike.json"),
                        (dict(body={"depth": 1.1}), "depth_mm 1.0 against 1.1"),
                        (dict(body={"start_y": 0.6}), "start_y_mm 0.5 against 0.6"),
                        (dict(body={"reach": 2.1}), "reach_mm 2.0 against 2.1"),
                        (dict(body={"guide_row_ratio": 0.65}), "guide_row_ratio 0.6 against 0.65"),
                        (dict(body={"cap_sections_up_to": 0.34}), "sections_up_to 0.15 against 0.34")):
        with pytest.raises(ValueError, match=text):
            read(**wrong)
    for change, text in (({"start": 1.0 + 1e-6}, "start_height_mm"), ({"tip": [0.0, 0.0, 1e-4]}, "tip_mm")):
        made.update(change)
        with pytest.raises(ValueError, match=text):
            read()
        made.update(start=1.0, tip=[0.0, 0.0, 0.0])


@pytest.mark.parametrize("passes", [True, False])
def test_the_step_check_exits_with_its_verdict(tmp_path, monkeypatch, passes):
    step = tmp_path / "body.STEP"
    step.write_bytes(b"solid")
    monkeypatch.setattr(check_step.build_spike, "Wing", lambda repo, settings: None)
    monkeypatch.setattr(check_step, "read_bundle", lambda *_: SimpleNamespace(bundle={}))
    monkeypatch.setattr(check_step, "read_step", lambda path: None)
    monkeypatch.setattr(check_step, "check_body",
                        lambda *_: SimpleNamespace(record={}, failures=[] if passes else ["the cap is off its shape"]))
    monkeypatch.setattr(sys, "argv", ["check_step.py", str(tmp_path), "--bundles", str(tmp_path), f"body={step}",
                                      "--out", str(tmp_path / "report.json")])
    assert check_step.main() == (0 if passes else 1)
    assert json.loads((tmp_path / "report.json").read_text())["bodies"]["body"]["passes"] == passes


@pytest.mark.parametrize("passes", [True, False])
def test_the_gap_check_exits_with_its_verdict(tmp_path, monkeypatch, passes):
    monkeypatch.setattr(check_gap, "check", lambda *_: {"passes": passes})
    monkeypatch.setattr(sys, "argv", ["check_gap.py", str(tmp_path / "a"), str(tmp_path / "b")])
    assert check_gap.main() == (0 if passes else 1)


def test_the_gap_between_bundles_is_judged_below_the_caps_up_to_their_start():
    # sections at y = -15, -5, 5 and 15 out on the winglet, the last of them a cap section; the caps start at y = 0
    def bundle(cap_start):
        made = check_gap.Bundle.__new__(check_gap.Bundle)
        made.model = check_gap.inner.InnerModel([{**s, "upper": s["upper"] - [700, 0, 0], "lower": s["lower"] - [700, 0, 0]}
                                                 for s in lens_sections(ARC)])
        made.stations = [{"region": region} for region in ("winglet", "winglet", "winglet", "cap")]
        made.up, made.cap_start = np.array([0.0, 1.0, 0.0]), cap_start
        return made

    points, names = check_gap.sample_regions(bundle(3.0), bundle(0.0))
    below = points[:, 1] <= 1e-6
    assert below.any() and (~below).any() and np.array_equal(names != "cap", below)
    # 0.02 mm off the 0.15 mm planned fails below the caps, not in them
    gap = np.where(below, 0.15, 0.17)
    assert check_gap.judge(gap, names, 0.15, points) == []
    assert check_gap.judge(np.where(below, 0.17, 0.15), names, 0.15, points)
