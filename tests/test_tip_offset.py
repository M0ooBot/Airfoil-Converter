"""The inward offset of a round-capped wing: inner sections, the inner tip, the inner bundle."""

import json
import math

import pytest

np = pytest.importorskip("numpy")
interpolate = pytest.importorskip("scipy.interpolate")

from airfoil_converter import writer
from airfoil_converter.tip import build, inner, offset

FRAME = {"from": "fixture XYZ", "to": "translated XYZ", "matrix": np.eye(3).tolist(), "origin_mm": [2.0, 0.0, -3.0]}
U = np.linspace(0.0, 1.0, 101)
X = 0.5 * (1 - np.cos(np.pi * U))                 # chord fractions, nose to tail
Y = 0.14 * np.sin(np.pi * U) * (1 - 0.7 * U)      # half thickness, sharp tail
Y[-1] = 0.0


def wing(spans, *, chord=lambda s: 100.0, sweep=0.0, rise=lambda s: 0.0, rise1=lambda s: 0.0,
         rise2=lambda s: 0.0, taper=0.0):
    """A wing along +y (stations at spans, seam at 0) and the cap law source of its seam.

    Each section stands square to the span, nose at x = sweep s, raised by rise(s); the chord is chord(s), linear
    (taper is its slope). The source carries the parent's exact span jets at the seam.
    """
    c0 = chord(0.0)
    law_source = {
        "format": "cap-law-source", "version": 1, "units": "mm", "frame": FRAME,
        "guide_parameter": "chord_cosine", "span": [0, 1, 0], "chord": [1, 0, 0],
        "sides": [], "trailing_profile": None,
    }
    for sign in (1, -1):
        jets = np.zeros((len(U), 3, 3))
        jets[:, 0, 0] = c0 * X
        jets[:, 0, 2] = sign * c0 * Y + rise(0.0)
        jets[:, 1, 0] = sweep + taper * X
        jets[:, 1, 1] = 1.0
        jets[:, 1, 2] = rise1(0.0) + sign * taper * Y
        jets[:, 2, 2] = rise2(0.0)
        spline = interpolate.make_interp_spline(U, jets, k=5)
        law_source["sides"].append({"kind": "spline", "degree": 5, "knots": spline.t.tolist(),
                                    "coefficients": spline.c.tolist()})
    outline = np.column_stack((np.r_[X[::-1], X[1:]], np.r_[Y[::-1], -Y[1:]])).tolist()
    stations = {
        "format": "wing-builder-law-stations", "version": 1, "units": "mm", "frame": FRAME,
        "source": {"fixture": "analytic"}, "s_mm": list(spans), "attachment_s_mm": 0,
        "stations": [
            {"leading_edge": [2 + sweep * s, s, -3 + rise(s)], "chord_direction": [1, 0, 0],
             "up_direction": [0, 0, 1], "chord": chord(s), "profile": outline}
            for s in spans
        ],
    }
    return stations, law_source


STRAIGHT = (-120.0, -60.0, -30.0, -12.0, -6.0, -3.0, -1.5, 0.0)


@pytest.fixture(scope="module")
def straight(tmp_path_factory):
    stations, source = wing(STRAIGHT)
    work = tmp_path_factory.mktemp("straight")
    outer, files, refusal = build.build_tip_offset("Test tip", stations, source, {"reach_mm": 20}, 1.0,
                                                   work_dir=work, supported=True)
    assert refusal is None
    return stations, source, outer, files


def _outline_distance(points2, chord):
    """2D distance from each point to the section outline (dense), in mm."""
    u = np.linspace(0.0, 1.0, 200001)
    x = 0.5 * (1 - np.cos(np.pi * u))
    y = interpolate.CubicSpline(U, Y)(u)
    dense = chord * np.column_stack((np.r_[x[::-1], x[1:]], np.r_[y[::-1], -y[1:]]))
    from scipy.spatial import cKDTree

    return cKDTree(dense).query(points2)[0]


def test_outer_bundle_is_unchanged_by_the_offset(straight, tmp_path):
    stations, source, outer, _ = straight
    assert outer == build.build_tip("Test tip", stations, source, {"reach_mm": 20}, work_dir=tmp_path,
                                    supported=True)


def test_straight_wing_inner_root_is_the_plain_2d_offset(straight):
    *_, files = straight
    report = json.loads(files[inner.OFFSET_REPORT])
    plan = json.loads(files["boundary-plan.json"])
    halves = plan["joins"][0]["curves"]
    rows = np.vstack([inner._rows(files[name + ".sldcrv"]) for name in halves])
    # the root plane is y = 0 - 120 in the part frame (origin y 0); x, z in the plane
    assert np.abs(rows[:, 1] + 120.0).max() < 1e-9
    plane2 = np.column_stack((rows[:, 0] - 2.0, rows[:, 2] + 3.0))
    gap = _outline_distance(plane2, 100.0)
    assert np.abs(gap - 1.0).max() < 1e-4
    assert report["sections"][0]["corners"][0]["where"] == "tail"
    assert report["trailing_edge"]["kind"] == "sharp"
    assert report["wall"]["at_written_sections"]["passes"]
    assert not report["wall"]["touches_or_crosses"]


def test_inner_bundle_names_inventory_and_tip(straight):
    _, source, outer, files = straight
    plan = json.loads(files["boundary-plan.json"])
    tip = json.loads(files["tip-point.json"])
    report = json.loads(files["tip-report.json"])
    offset_report = json.loads(files[inner.OFFSET_REPORT])
    manifest = json.loads(files[build.MANIFEST])
    assert manifest == {leaf: writer.sha256_hex(data) for leaf, data in files.items() if leaf != build.MANIFEST}
    assert inner.OFFSET_REPORT in manifest
    assert offset_report["format"] == "airfoil-converter-tip-offset-report" and offset_report["version"] == 1
    assert offset_report["outer_manifest_sha256"] == writer.sha256_hex(outer[build.MANIFEST])
    assert offset_report["inward_offset_mm"] == 1.0
    assert report["passes"] and report["outcome"] == "ready" and report["name"] == "inner_Test tip"
    assert tip["name"] == "inner_tip_point"
    boundary = next(op for op in plan["ops"] if op["op"] == "boundary")
    assert boundary["name"] == "inner_tip_boundary"
    assert plan["settings"]["tip_constraint"]["name"] == "inner_tip_point"
    assert all(name.startswith("inner_Test tip_") for name in plan["files"])
    assert not set(plan["files"]) & set(json.loads(outer["boundary-plan.json"])["files"])
    assert all(len(join["curves"]) == 2 and join["curves"][0].endswith("_upper") for join in plan["joins"])
    assert plan["expected_body"] == {"faces": 3, "edges": 4, "vertices": 3}
    for guide in boundary["d2"]:
        assert files[plan["files"][guide["curve"]]].splitlines()[-1] == tip["row"].encode("ascii")
    # the inner tip is d from the outer skin, inside the outer tip
    assert abs(offset_report["tip"]["distance_to_outer_mm"] - 1.0) < 1e-4
    for document in (plan, tip, report, offset_report):
        assert document["frame"] == source["frame"]


def test_cap_sections_thinner_than_twice_d_are_dropped(straight):
    *_, files = straight
    report = json.loads(files[inner.OFFSET_REPORT])
    kinds = [section["kind"] for section in report["sections"]]
    assert kinds[:len(STRAIGHT)] == ["wing"] * len(STRAIGHT)
    assert "cap" in kinds
    assert all(entry["kind"] in ("cap", "end") for entry in report["dropped"])
    assert report["wall"]["between_sections"]["min_mm"] > 0.99


def test_offset_refusals(tmp_path):
    stations, source = wing(STRAIGHT[-3:])
    with pytest.raises(ValueError, match="above 0 mm"):
        build.build_tip_offset("t", stations, source, {"reach_mm": 20}, 0.0, work_dir=tmp_path)
    # far deeper than half the section: no inner section at the root
    outer, files, refusal = build.build_tip_offset("t", stations, source, {"reach_mm": 20}, 20.0,
                                                   work_dir=tmp_path)
    assert files is None and "no inner section" in refusal
    assert outer[build.MANIFEST]


def test_blunt_inner_trailing_edge_is_refused_with_the_smallest_sharp_offset():
    strip = 0.6
    outline = [(1.0, 0.3), (0.0, 0.0), (1.0, -0.3)]
    # a 10 degree half wedge: d = strip / (2 (sec - tan))
    loop = np.array([[100.0, 0.3], [100 - 10 * math.cos(math.radians(10)), 0.3 + 10 * math.sin(math.radians(10))],
                     [50, 0], [100 - 10 * math.cos(math.radians(10)), -0.3 - 10 * math.sin(math.radians(10))],
                     [100.0, -0.3]])
    a = math.radians(10)
    expected = strip / (2 * (1 / math.cos(a) - math.tan(a)))
    assert offset.te_sharp_offset(loop, strip) == pytest.approx(expected)
    assert outline


def test_row_surface_reproduces_its_sections_and_guides():
    s = np.array([0.0, 1.0, 3.0, 6.0, 10.0])
    t = np.linspace(0, math.pi, 41)
    pts = np.array([[(np.cos(a), k, np.sin(a)) for a in t] for k in s])
    surface = offset.RowSurface(pts)
    P, _, _ = surface.rows_at([2.0, 4.0])
    assert np.abs(P[0] - pts[2]).max() == 0 and np.abs(P[1] - pts[4]).max() == 0
    e = surface.evaluate([3.0, 17.25], [2.0, 2.5])
    np.testing.assert_allclose(e["X"][0], pts[2, 3], atol=1e-12)
    # on a cylinder the rows are straight and the sections round: the normal points at the axis
    n = np.cross(e["Xt"][1], e["Xs"][1])
    n /= np.linalg.norm(n)
    axis = np.array([0.0, e["X"][1][1], 0.0])
    to_axis = (axis - e["X"][1]) / np.linalg.norm(axis - e["X"][1])
    assert abs(abs(n @ to_axis) - 1) < 1e-6
    assert abs(np.linalg.norm(e["X"][1] - axis) - 1) < 1e-4


@pytest.fixture(scope="module")
def tapered():
    """Swept 16.7 deg, tapered 0.3 mm per mm, flared (rise 0.002 (s + 150)^2): every skin tilts out of the plane."""
    a = 0.002
    stations, source = wing(
        (-150.0, -100.0, -60.0, -30.0, -12.0, -5.0, -2.0, 0.0), chord=lambda s: 100.0 - 0.3 * s,
        sweep=0.3, taper=-0.3, rise=lambda s: a * (s + 150) ** 2, rise1=lambda s: 2 * a * (s + 150),
        rise2=lambda s: 2 * a)
    files, context = build._build_outer("Tapered", stations, source, {"reach_mm": 20}, work_dir=None)
    sections = context["build"].sections
    points = np.array([section.points for section in sections])
    wing_patch = offset.WingPatch(points, (points.shape[1] - 1) // 2)
    cap = offset.CapPatch(context["law"])
    skin = offset.OuterSkin(wing_patch, context["wing_count"] - 1, cap, False)
    return context, wing_patch, cap, skin


@pytest.mark.parametrize("station", [0, 3, 7, 9, 20])
def test_tapered_swept_flared_sections_hold_the_3d_wall(tapered, station):
    context, wing_patch, cap, skin = tapered
    d = 1.5
    placed = context["build"].sections[station]
    plane = offset.Plane(placed.origin, placed.u, placed.v)
    if station < context["wing_count"]:
        result = offset.inner_section(wing_patch, plane, d, float(station), skin)
    else:
        s = context["schedule"]["cap_s_mm"][station - context["wing_count"]]
        result = offset.inner_section(cap, plane, d, s, skin)
    points = result["points"]
    assert np.abs((points - plane.origin) @ plane.n).max() < 1e-9
    wall = skin.distance(points)["distance"]
    # 1e-4: at the seam the wing model and the cap law it hands over to differ by about 2e-5 mm
    assert np.abs(wall - d).max() < 1e-4
    # a flat offset in the plane would not hold it: the skin leans out of every one of these planes
    outline = plane.to_2d(np.asarray(placed.points))
    from scipy.spatial import cKDTree

    flat = cKDTree(outline).query(result["outline"])[0]
    assert flat.max() - d > 0.01
    assert any(c["where"] == "tail" for c in result["corners"])


def test_plan_prefix_names_the_tip_point_and_boundary(straight):
    *_, files = straight
    boundary_plan = json.loads(files["boundary-plan.json"])
    names = [*boundary_plan["imports"], boundary_plan["settings"]["tip_constraint"]["name"],
             *(j["name"] for j in boundary_plan["joins"])]
    assert all(name.startswith("inner_") for name in names)


def test_swboundary_inventory_accepts_the_offset_report(straight, tmp_path):
    from airfoil_converter import swboundary

    *_, files = straight
    for leaf, data in files.items():
        (tmp_path / leaf).write_bytes(data)
    # the inventory and sidecar metadata pass; the inner recipe itself is step 4's (inner_ names)
    with pytest.raises(ValueError) as caught:
        swboundary._load_bundle(tmp_path)
    assert "inventory" not in str(caught.value) and "metadata" not in str(caught.value)
    (tmp_path / "stray.json").write_bytes(b"{}")
    with pytest.raises(ValueError, match="inventory"):
        swboundary._load_bundle(tmp_path)


def test_mcp_publishes_the_inner_bundle_beside_the_outer(straight, tmp_path, monkeypatch):
    pytest.importorskip("mcp")
    from airfoil_converter.mcp import tools_tip
    from airfoil_converter.mcp.server import ServerContext

    _, _, outer, files = straight
    calls = []

    def build_tip_offset(name, stations, source, settings, inward, *, work_dir, supported):
        calls.append(inward)
        return (outer, files, None) if inward == 1.0 else (outer, None, "refused for the test")

    monkeypatch.setattr(tools_tip, "_core", lambda: type("Core", (), {
        "build_tip_offset": staticmethod(build_tip_offset)})())
    ctx = ServerContext.create(str(tmp_path))
    result = tools_tip.build(ctx, "Test tip", {}, {}, {}, folder="tip", offset={"inward_mm": 1.0})
    assert result["folder"] == "tip" and result["offset"]["folder"] == "tip-inner"
    assert result["offset"]["offset_report"] == "tip-inner/offset-report.json"
    written = {p.name: p.read_bytes() for p in (tmp_path / "tip-inner").iterdir()}
    assert written == files
    again = tools_tip.build(ctx, "Test tip", {}, {}, {}, folder="tip", offset={"inward_mm": 1.0})
    assert again["offset"]["changed_files"] == 0
    refused = tools_tip.build(ctx, "Test tip", {}, {}, {}, folder="other", offset={"inward_mm": 2.0,
                                                                               "folder": "other-in"})
    assert refused["offset"] == {"inward_mm": 2.0, "refused": "refused for the test"}
    assert not (tmp_path / "other-in").exists()
    for bad in ({"inward_mm": 0}, {"inward_mm": True}, {"folder": "x"}, {"inward_mm": 1, "extra": 1}):
        with pytest.raises(Exception, match="offset"):
            tools_tip.build(ctx, "Test tip", {}, {}, {}, folder="tip", offset=bad)
    assert calls == [1.0, 1.0, 2.0]
