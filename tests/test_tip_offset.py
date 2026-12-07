"""The inward offset of a round-capped wing: inner sections, the inner tip, the inner bundle."""

import json
import math

import pytest

np = pytest.importorskip("numpy")
interpolate = pytest.importorskip("scipy.interpolate")

from airfoil_converter import geometry as g
from airfoil_converter import writer
from airfoil_converter.tip import build, inner, offset

FRAME = {"from": "fixture XYZ", "to": "translated XYZ", "matrix": np.eye(3).tolist(), "origin_mm": [2.0, 0.0, -3.0]}
U = np.linspace(0.0, 1.0, 101)
X = 0.5 * (1 - np.cos(np.pi * U))                 # chord fractions, nose to tail
Y = 0.14 * np.sin(np.pi * U) * (1 - 0.7 * U)      # half thickness, sharp tail
Y[-1] = 0.0
# Few cap sections keep these builds quick; the law and the offset are the same at any count.
SETTINGS = {"reach_mm": 20, "sigma_steps_at_anchor": 8}


# A NACA 0012 thickness on the same cosine grid: a wedge trailing edge, unlike Y's round one.
NACA = 0.6 * (0.2969 * np.sqrt(X) - 0.1260 * X - 0.3516 * X**2 + 0.2843 * X**3 - 0.1036 * X**4)
NACA[-1] = 0.0


def wing(spans, *, chord=lambda s: 100.0, sweep=0.0, rise=lambda s: 0.0, rise1=lambda s: 0.0,
         rise2=lambda s: 0.0, taper=0.0, strip=0.0, thickness=0.14, naca=False):
    """A wing along +y (stations at spans, seam at 0) and the cap law source of its seam.

    Each section stands square to the span, nose at x = sweep s, raised by rise(s); the chord is chord(s), linear
    (taper is its slope). strip opens the trailing edge to that many mm at the seam chord. The source carries the
    parent's exact span jets at the seam.
    """
    c0 = chord(0.0)
    half = (NACA if naca else thickness / 0.14 * Y) + 0.5 * strip / c0 * X
    law_source = {
        "format": "cap-law-source", "version": 1, "units": "mm", "frame": FRAME,
        "guide_parameter": "chord_cosine", "span": [0, 1, 0], "chord": [1, 0, 0],
        "sides": [], "trailing_profile": None,
    }
    for sign in (1, -1):
        jets = np.zeros((len(U), 3, 3))
        jets[:, 0, 0] = c0 * X
        jets[:, 0, 2] = sign * c0 * half + rise(0.0)
        jets[:, 1, 0] = sweep + taper * X
        jets[:, 1, 1] = 1.0
        jets[:, 1, 2] = rise1(0.0) + sign * taper * half
        jets[:, 2, 2] = rise2(0.0)
        spline = interpolate.make_interp_spline(U, jets, k=5)
        law_source["sides"].append({"kind": "spline", "degree": 5, "knots": spline.t.tolist(),
                                    "coefficients": spline.c.tolist()})
    if strip:
        law_source["trailing_profile"] = {
            "kind": "spline", "endpoints": [side["coefficients"][-1] for side in reversed(law_source["sides"])]}
        outline = np.column_stack((np.r_[X[::-1], X[1:]], np.r_[half[::-1], -half[1:]]))
    else:
        outline = np.column_stack((np.r_[X[::-1], X[1:]], np.r_[half[::-1], -half[1:]]))
    stations = {
        "format": "wing-builder-law-stations", "version": 1, "units": "mm", "frame": FRAME,
        "source": {"fixture": "analytic"}, "s_mm": list(spans), "attachment_s_mm": 0,
        "stations": [
            {"leading_edge": [2 + sweep * s, s, -3 + rise(s)], "chord_direction": [1, 0, 0],
             "up_direction": [0, 0, 1], "chord": chord(s), "profile": outline.tolist()}
            for s in spans
        ],
    }
    return stations, law_source


STRAIGHT = (-60.0, -20.0, -6.0, -2.0, 0.0)


@pytest.fixture(scope="module")
def straight():
    stations, source = wing(STRAIGHT)
    outer, files, refusal = build.build_tip_offset("Test tip", stations, source, SETTINGS, 1.0,
                                                   work_dir=None, supported=True)
    assert refusal is None
    return stations, source, outer, files


def _plan(files):
    return json.loads(files["boundary-plan.json"])


def _curve(files, name):
    return inner._rows(files[name + ".sldcrv"])


def _outline_distance(points2, chord, half=Y):
    """2D distance from each point to the section outline (dense), in mm."""
    from scipy.spatial import cKDTree

    u = np.linspace(0.0, 1.0, 200001)
    x = 0.5 * (1 - np.cos(np.pi * u))
    y = interpolate.CubicSpline(U, half)(u)
    dense = chord * np.column_stack((np.r_[x[::-1], x[1:]], np.r_[y[::-1], -y[1:]]))
    return cKDTree(dense).query(points2)[0]


def test_outer_bundle_is_unchanged_by_the_offset(straight):
    stations, source, outer, _ = straight
    assert outer == build.build_tip("Test tip", stations, source, SETTINGS, work_dir=None, supported=True)


def test_straight_wing_inner_root_is_the_plain_2d_offset(straight):
    *_, outer, files = straight
    from scipy.spatial import cKDTree

    halves = _plan(files)["joins"][0]["curves"]
    rows = np.vstack([_curve(files, name) for name in halves])
    assert np.abs(rows[:, 1] + 60.0).max() < 1e-9                 # the root plane
    # the outer root section as SolidWorks draws it, and the inner one: a plain 2D offset on a prism
    root = inner._dense(inner._rows(outer["Test tip_s01.sldcrv"]), 64)
    dense = np.vstack([inner._dense(_curve(files, name), 8) for name in halves])
    gap = cKDTree(root[:, [0, 2]]).query(dense[:, [0, 2]])[0]
    # the model offsets the outer section through every placed point; SolidWorks draws it through the thinned rows
    agreement = json.loads(files[inner.OFFSET_REPORT])["model"]["agreement_with_written_sections"]
    assert agreement["passes"]
    assert np.abs(gap - 1.0).max() < 1e-4 + agreement["max_mm"]
    assert abs(_outline_distance(np.column_stack((rows[:, 0] - 2.0, rows[:, 2] + 3.0)), 100.0) - 1.0).max() < 1e-3


def test_halves_are_cut_at_the_crease_or_the_foremost_point(straight):
    *_, files = straight
    plan = _plan(files)
    report = json.loads(files[inner.OFFSET_REPORT])
    le = _curve(files, "inner_Test tip_le")
    creases = {c["section"]: c for c in report["creases"]}
    for n, join in enumerate(plan["joins"]):
        upper, lower = (_curve(files, name) for name in join["curves"])
        assert np.array_equal(upper[-1], lower[0]) and np.array_equal(upper[0], lower[-1])
        assert np.array_equal(le[n], upper[-1])
        joined = np.vstack([upper, lower[1:]])
        te = joined[0]
        far = inner._dense(joined, 64)
        foremost = far[np.argmax(np.linalg.norm(far - te, axis=1))]
        cut = report["sections"][n]["cut"]
        if cut["how"] == "crease":
            assert creases.get(n + 1, {}).get("is_cut", True)
            assert np.linalg.norm(le[n] - foremost) <= inner.CUT_RADIUS_MM
        else:
            assert np.linalg.norm(le[n] - foremost) < 1e-3
    assert any(s["cut"]["how"] == "crease" for s in report["sections"])     # the closing cap sections crease


def test_guide_points_sit_at_their_chord_fraction_on_every_section(straight):
    *_, files = straight
    from airfoil_converter.wing import guide_tag

    plan = _plan(files)
    fractions = json.loads(files["tip-report.json"])["geometry"]["fractions"]
    le, te = _curve(files, "inner_Test tip_le"), _curve(files, "inner_Test tip_te")
    for guide in plan["ops"][1]["d2"]:
        name = guide["curve"]
        if not ("_upper_" in name or "_lower_" in name):
            continue
        side = "upper" if "_upper_" in name else "lower"
        fraction = next(f for f in fractions if name.endswith("_" + guide_tag(side, f)))
        rows = _curve(files, name)
        for n, join in enumerate(plan["joins"]):
            axis = te[n] - le[n]
            x = (rows[n] - le[n]) @ axis / (axis @ axis)
            assert abs(x - fraction) < 1e-9
            half = _curve(files, join["curves"][0 if "_upper_" in name else 1])
            assert np.min(np.linalg.norm(half - rows[n], axis=1)) == 0.0


def test_drawn_curves_hold_the_wall(straight):
    stations, source, outer, files = straight
    _, context = build._build_outer("Test tip", stations, source, SETTINGS, work_dir=None, supported=True)
    *_, skin = offset.outer_model(context["law"], context["build"], context["wing_count"])
    report = json.loads(files[inner.OFFSET_REPORT])
    corners = np.array([c["xyz_mm"] for c in report["creases"]] or np.zeros((0, 3)))
    for join in _plan(files)["joins"]:
        for name in join["curves"]:
            dense = inner._dense(_curve(files, name), 3)
            wall = skin.distance(dense)["distance"]
            near = (np.linalg.norm(dense[:, None] - corners[None], axis=2).min(1) < inner.TRIM_ZONE_MM
                    if len(corners) else np.zeros(len(dense), bool))
            assert np.abs(wall[~near] - 1.0).max() <= inner.WALL_LIMIT_MM
            assert wall.min() >= 1.0 - inner.WALL_LIMIT_MM
    for key in ("drawn_sections", "drawn_guides", "between_sections"):
        assert report["wall"][key]["passes"]
    assert report["wall"]["from_outer"]["passes"] and not report["wall"]["touches_or_crosses"]


def test_the_inner_end_closes_like_the_outer(straight):
    *_, files = straight
    report = json.loads(files[inner.OFFSET_REPORT])
    kinds = [s["kind"] for s in report["sections"]]
    assert kinds[:len(STRAIGHT)] == ["wing"] * len(STRAIGHT) and "cap" in kinds and "end" in kinds
    assert all(s["chord_mm"] >= offset.END_CHORD_MIN_MM for s in report["sections"])
    assert report["tip"]["s_mm"] > max(s["cap_s_mm"] for s in report["sections"] if s["cap_s_mm"] is not None)
    assert report["approach"]["planes"]
    assert max(seg["length_mm"] for seg in report["approach"]["last_segments"]) < 0.2
    assert abs(report["tip"]["distance_to_outer_mm"] - 1.0) < 1e-5
    tip = np.array(json.loads(files["tip-point.json"])["xyz_mm"])
    for guide in _plan(files)["ops"][1]["d2"]:
        rows = _curve(files, guide["curve"])
        assert np.linalg.norm(rows[-2] - tip) >= inner.LAST_STEP_MM
        assert np.array_equal(rows[-1], tip)


def test_inner_tangent_pairs_come_from_the_inner_guides(straight):
    *_, files = straight
    plan = _plan(files)
    report = json.loads(files[inner.OFFSET_REPORT])
    pairs = plan["ops"][0]["pairs"]
    assert [p["gated"] for p in pairs] == [True, True, False]
    assert pairs[0] == {"first": "inner_Test tip_le", "second": "inner_Test tip_te", "gated": True}
    readings = {(r["first"], r["second"]): r for r in report["tangent_pairs"]}
    assert readings[("inner_Test tip_le", "inner_Test tip_te")]["off_opposite_deg"] < 1.0


def test_inner_bundle_names_inventory_and_swboundary_load(straight, tmp_path):
    from airfoil_converter import swboundary

    _, source, outer, files = straight
    plan = _plan(files)
    tip = json.loads(files["tip-point.json"])
    report = json.loads(files["tip-report.json"])
    offset_report = json.loads(files[inner.OFFSET_REPORT])
    manifest = json.loads(files[build.MANIFEST])
    assert manifest == {leaf: writer.sha256_hex(data) for leaf, data in files.items() if leaf != build.MANIFEST}
    assert offset_report["outer_manifest_sha256"] == writer.sha256_hex(outer[build.MANIFEST])
    assert set(offset_report["environment"]) == {"python", "numpy", "scipy"}
    assert report["passes"] and report["outcome"] == "ready" and report["name"] == "inner_Test tip"
    assert tip["name"] == "inner_tip_point" and plan["ops"][1]["name"] == "inner_tip_boundary"
    assert not set(plan["files"]) & set(_plan(outer)["files"])
    assert plan["expected_body"] == {"faces": 3, "edges": 4, "vertices": 3}
    assert offset_report["written_curves"]["passes"]
    for document in (plan, tip, report, offset_report):
        assert document["frame"] == source["frame"]
    for name, bundle in (("outer", outer), ("inner", files)):
        folder = tmp_path / name
        folder.mkdir()
        for leaf, data in bundle.items():
            (folder / leaf).write_bytes(data)
        loaded, digest, curves = swboundary._load_bundle(folder)
        assert digest == writer.sha256_hex(bundle[build.MANIFEST])
        assert set(curves) == set(loaded["files"].values())
    (tmp_path / "inner" / "stray.json").write_bytes(b"{}")
    with pytest.raises(ValueError, match="inventory"):
        swboundary._load_bundle(tmp_path / "inner")


def test_offset_refusals():
    stations, source = wing(STRAIGHT[-3:])
    with pytest.raises(ValueError, match="above 0 mm"):
        build.build_tip_offset("t", stations, source, SETTINGS, 0.0, work_dir=None)
    outer, files, refusal = build.build_tip_offset("t", stations, source, SETTINGS, 20.0, work_dir=None)
    assert files is None and "no inner section" in refusal
    assert outer[build.MANIFEST]


@pytest.fixture(scope="module")
def tapered():
    """Swept 16.7 deg, tapered 0.3 mm per mm, flared (rise 0.002 (s + 150)^2): every skin tilts out of the plane."""
    a = 0.002
    stations, source = wing(
        (-150.0, -100.0, -60.0, -30.0, -12.0, -5.0, -2.0, 0.0), chord=lambda s: 100.0 - 0.3 * s,
        sweep=0.3, taper=-0.3, rise=lambda s: a * (s + 150) ** 2, rise1=lambda s: 2 * a * (s + 150),
        rise2=lambda s: 2 * a)
    _, context = build._build_outer("Tapered", stations, source, SETTINGS, work_dir=None)
    return context, offset.outer_model(context["law"], context["build"], context["wing_count"])


@pytest.mark.parametrize("station", [0, 3, 7, 9, 12])
def test_tapered_swept_flared_sections_hold_the_3d_wall(tapered, station):
    context, model = tapered
    wing_patch, cap, skin = model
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
    # at the seam the wing model, whose guides run on through this coarse cap's first 4.4 mm gap, and the cap
    # law it hands over to differ by up to 1e-3 mm (2e-5 mm on the flared wing's 1.3 mm gap)
    assert np.abs(wall - d).max() < (1e-3 if station == context["wing_count"] - 1 else 1e-5)
    from scipy.spatial import cKDTree

    flat = cKDTree(plane.to_2d(np.asarray(placed.points))).query(result["outline"])[0]
    assert flat.max() - d > 0.01        # a flat offset in the plane would not hold the wall
    assert any(c["where"] == "tail" for c in result["corners"])


def test_refinement_adds_a_section_where_the_blend_strays(tapered, monkeypatch):
    context, model = tapered
    wing_patch, cap, skin = model
    d = 1.5
    sections = []
    for k in (0, 1, 2):
        placed = context["build"].sections[k]
        plane = offset.Plane(placed.origin, placed.u, placed.v)
        result = offset.inner_section(wing_patch, plane, d, float(k), skin)
        sections.append({"kind": "wing", "station": k + 1, "cap_s_mm": None, "plane": plane, "start": float(k),
                         **result})
    fractions = inner._guide_layout("x", list(build.layout.SURFACE_GUIDES) + [0.475, 0.525], [0.475, 0.525],
                                    False)[:2]
    drawn = [inner.draw_section(s, *fractions) for s in sections]
    monkeypatch.setattr(inner, "REFINE_TOL", 1e-9)
    monkeypatch.setattr(inner, "REFINE_PASSES", 1)
    split = inner._refine({}, sections, drawn, d, model, fractions, lambda m: None)
    assert split and len(sections) > 3
    added = [s for s in sections if s.get("refined")]
    assert added and all(s["kind"] == "wing" for s in added)
    wall = skin.distance(np.vstack([s["points"] for s in added]))["distance"]
    assert np.abs(wall - d).max() < 1e-5


@pytest.fixture(scope="module")
def thin_nose():
    stations, source = wing((-30.0, -6.0, -2.0, 0.0), thickness=0.03)
    _, context = build._build_outer("Thin", stations, source, SETTINGS, work_dir=None)
    return context, offset.outer_model(context["law"], context["build"], context["wing_count"])


def test_a_nose_tighter_than_d_creases_and_records_its_side(thin_nose):
    context, model = thin_nose
    wing_patch, cap, skin = model
    placed = context["build"].sections[0]
    plane = offset.Plane(placed.origin, placed.u, placed.v)
    result = offset.inner_section(wing_patch, plane, 0.4, 0.0, skin)    # nose radius about 0.18 mm
    noses = [c for c in result["corners"] if c["where"] == "nose"]
    assert noses and all(c["side"] in ("upper", "lower", "upper/lower") for c in noses)
    assert max(c["turn_deg"] for c in noses) > 20
    section = {"kind": "wing", "station": 1, "cap_s_mm": None, "plane": plane, "start": 0.0, **result}
    fractions = inner._guide_layout("x", list(build.layout.SURFACE_GUIDES) + [0.475, 0.525], [0.475, 0.525],
                                    False)[:2]
    drawn = inner.draw_section(section, *fractions)
    assert drawn["cut"]["how"] == "crease"
    crease = min(noses, key=lambda c: np.linalg.norm(np.array(c["xyz"]) - drawn["nose"]))
    assert np.linalg.norm(np.array(crease["xyz"]) - drawn["nose"]) < 1e-9
    for side in ("upper", "lower"):
        dense = inner._dense(drawn[side], 16)
        assert np.abs(skin.distance(dense)["distance"] - 0.4).max() <= inner.WALL_LIMIT_MM


@pytest.fixture(scope="module")
def blunt_wing():
    stations, source = wing((-20.0, -6.0, -2.0, 0.0), strip=1.5, naca=True)
    _, context = build._build_outer("Blunt", stations, source, SETTINGS, work_dir=None)
    return stations, source, context


def test_blunt_outer_trailing_edge_gives_a_blunt_inner_strip(blunt_wing):
    _, _, context = blunt_wing
    model = offset.outer_model(context["law"], context["build"], context["wing_count"])
    wing_patch, cap, skin = model
    placed = context["build"].sections[0]
    plane = offset.Plane(placed.origin, placed.u, placed.v)
    widths = {}
    for d in (0.05, 0.25, 0.5, 1.0):
        result = offset.inner_section(wing_patch, plane, d, 0.0, skin)
        widths[d] = result["strip_mm"] if result["blunt"] else 0.0
        assert offset.te_is_sharp(wing_patch, plane, d, 0.0, skin) == (not result["blunt"])
        wall = skin.distance(result["points"])["distance"]
        assert np.abs(wall - d).max() < 1e-6
        if result["blunt"]:
            assert sum(c["side"] == "strip" for c in result["corners"]) == 2
    assert widths[0.05] > widths[0.25] > 0 and widths[1.0] == 0.0


def test_a_narrow_blunt_inner_strip_is_refused_with_the_smallest_sharp_offset():
    stations, source = wing((-6.0, -2.0, 0.0), strip=0.6, naca=True)
    outer, files, refusal = build.build_tip_offset("Narrow", stations, source, SETTINGS, 0.1, work_dir=None)
    assert files is None and "stays blunt" in refusal and "0.6 %" in refusal
    need = float(refusal.split("closes it to a point is ")[1].split(" mm")[0])
    _, context = build._build_outer("Narrow", stations, source, SETTINGS, work_dir=None)
    wing_patch, cap, skin = model = offset.outer_model(context["law"], context["build"], context["wing_count"])
    placed = context["build"].sections[0]
    plane = offset.Plane(placed.origin, placed.u, placed.v)
    assert offset.te_is_sharp(wing_patch, plane, need + 1e-4, 0.0, skin)
    assert not offset.te_is_sharp(wing_patch, plane, need - 1e-3, 0.0, skin)


@pytest.mark.slow
def test_a_wide_blunt_inner_strip_is_built(blunt_wing):
    stations, source, _ = blunt_wing
    outer, files, refusal = build.build_tip_offset("Blunt", stations, source, SETTINGS, 0.2, work_dir=None)
    assert refusal is None, refusal
    plan = _plan(files)
    report = json.loads(files[inner.OFFSET_REPORT])
    assert report["trailing_edge"]["kind"] == "blunt" and "blunt_inner_trailing_edge" in report["flags"]
    assert all(len(join["curves"]) == 3 for join in plan["joins"])
    assert plan["expected_body"] == {"faces": 4, "edges": 6, "vertices": 4}
    assert {"inner_Blunt_te_upper", "inner_Blunt_te_lower"} <= set(plan["files"])
    assert report["written_curves"]["gates"]["trailing_edge_width"]["passes"]
    seam = [s for s in report["sections"] if s["kind"] == "wing"][-1]
    assert seam["strip_mm"] >= offset.STRIP_MIN_FRACTION * seam["chord_mm"]


def test_a_wide_blunt_inner_section_is_written_with_its_strip(blunt_wing):
    """The quick counterpart of the slow full build above: one section, its three curves, the plan's body."""
    from airfoil_converter.tip import plan as tip_plan

    _, _, context = blunt_wing
    wing_patch, cap, skin = offset.outer_model(context["law"], context["build"], context["wing_count"])
    placed = context["build"].sections[context["wing_count"] - 1]
    plane = offset.Plane(placed.origin, placed.u, placed.v)
    result = offset.inner_section(wing_patch, plane, 0.2, float(context["wing_count"] - 1), skin)
    assert result["blunt"] and result["strip_mm"] > 1.0
    section = {"kind": "wing", "station": 1, "cap_s_mm": None, "plane": plane, "start": 0.0, **result}
    fractions = inner._guide_layout("x", list(build.layout.SURFACE_GUIDES) + [0.475, 0.525], [0.475, 0.525],
                                    True)[:2]
    drawn = inner.draw_section(section, *fractions)
    assert drawn["blunt"] and np.array_equal(drawn["te_line"][0], drawn["lower"][-1])
    assert np.array_equal(drawn["te_line"][1], drawn["upper"][0])
    assert np.array_equal(drawn["guides"]["te_upper"], drawn["upper"][0])
    assert np.array_equal(drawn["guides"]["te_lower"], drawn["lower"][-1])
    assert math.dist(*drawn["te_line"]) >= offset.STRIP_MIN_FRACTION * drawn["chord_mm"]
    for side in ("upper", "lower"):
        dense = inner._dense(drawn[side], 8)
        assert np.abs(skin.distance(dense)["distance"] - 0.2).max() <= inner.WALL_LIMIT_MM
    assert tip_plan.expected_body(3) == {"faces": 4, "edges": 6, "vertices": 4}
    assert tip_plan.expected_body(2) == {"faces": 3, "edges": 4, "vertices": 3}
    assert tip_plan.expected_body(0) == {"faces": 2, "edges": 1, "vertices": 1}


def test_mcp_offset_folders_refusals_and_stale_inner(straight, tmp_path, monkeypatch):
    pytest.importorskip("mcp")
    from airfoil_converter.mcp import tools_tip
    from airfoil_converter.mcp.server import Refused, ServerContext

    _, _, outer, files = straight
    calls = []

    def build_tip_offset(name, stations, source, settings, inward, *, work_dir, supported):
        calls.append(inward)
        return (outer, files, None) if inward == 1.0 else (outer, None, "refused for the test")

    monkeypatch.setattr(tools_tip, "_core", lambda: type("Core", (), {
        "build_tip_offset": staticmethod(build_tip_offset)})())
    ctx = ServerContext.create(str(tmp_path))
    for folder, inner_folder in (("tip", "tip"), ("tip", "tip/inner"), ("tip/a", "tip"), (None, "x")):
        with pytest.raises(Refused, match="folder"):
            tools_tip.build(ctx, "Test tip", {}, {}, {}, folder=folder,
                            offset={"inward_mm": 1.0, "folder": inner_folder})
    assert not any(tmp_path.iterdir()) and not calls
    result = tools_tip.build(ctx, "Test tip", {}, {}, {}, folder="tip", offset={"inward_mm": 1.0})
    assert result["offset"]["folder"] == "tip-inner"
    assert {p.name: p.read_bytes() for p in (tmp_path / "tip-inner").iterdir()} == files
    again = tools_tip.build(ctx, "Test tip", {}, {}, {}, folder="tip", offset={"inward_mm": 1.0})
    assert again["offset"]["changed_files"] == 0
    # a refused offset retires the inner bundle an earlier build left, and says the outer was published
    (tmp_path / "tip-inner" / "notes.txt").write_bytes(b"mine")
    refused = tools_tip.build(ctx, "Test tip", {}, {}, {}, folder="tip", offset={"inward_mm": 2.0})
    assert "refused for the test" in refused["offset"]["refused"]
    assert "outer bundle was published" in refused["offset"]["refused"]
    assert [p.name for p in (tmp_path / "tip-inner").iterdir()] == ["notes.txt"]
    for bad in ({"inward_mm": 0}, {"inward_mm": True}, {"folder": "x"}, {"inward_mm": 1, "extra": 1}):
        with pytest.raises(Exception, match="offset"):
            tools_tip.build(ctx, "Test tip", {}, {}, {}, folder="tip", offset=bad)
    assert calls == [1.0, 1.0, 2.0]
