"""The inward offset of a round-capped wing: its outer skin, inner sections, and the inner bundle beside the outer one."""

import json

import pytest

np = pytest.importorskip("numpy")
interpolate = pytest.importorskip("scipy.interpolate")

from airfoil_converter import writer
from airfoil_converter.tip import bodies, build, inner, law_wing, offset, outer_file, row_skin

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
    stations, source = wing(STRAIGHT, naca=True)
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


@pytest.fixture(scope="module")
def skin():
    """The straight wing's outer skin, from its own build."""
    stations, source = wing(STRAIGHT, naca=True)
    _, context = build._build_outer("Test tip", stations, source, SETTINGS, work_dir=None, supported=True)
    return context, *law_wing.outer_wing(context)


def test_the_outer_skin_runs_from_the_bundles_sections_into_its_cap_law(skin):
    context, outer, data = skin
    law, count = context["law"], len(STRAIGHT)
    assert outer.kinds == ("wing",) * count + ("cap",) * (len(outer.names) - count) and len(outer.names) > count + 20
    placed = np.array([section.points for section in context["build"].sections[:count]])
    assert np.array_equal(outer.points[:count], placed)
    assert outer.outboard.tolist() == [0, 1, 0] and outer.up.tolist() == [0, 0, 1] and outer.aft.tolist() == [1, 0, 0]
    assert np.allclose(outer.tip_point, build.guides.to_part(law, law.tip_point))
    # every row keeps its place on the profile: the rings are the law's own sections at one parameter a row
    s = outer.points[count + 5, 0, 1]
    nose = outer.nose_index
    for skin_, rows in ((law.upper, outer.points[count + 5, nose::-1]), (law.lower, outer.points[count + 5, nose:])):
        there = build.guides.to_part(law, law.evaluate(skin_, np.linspace(0.0, 1.0, 961), s)["P"])
        assert np.abs(rows[[0, -1]] - there[[0, -1]]).max() < 1e-9
        assert _curve_distance(rows, there).max() < 2e-3
    along = [(plane.to_2d(points)[:, 0] / plane.to_2d(points)[-1, 0]) for plane, points in zip(outer.planes, outer.points)]
    assert np.abs(np.diff(along[count - 1:-1], axis=0)).max() < 2e-3
    # its file says the same, and the reader refuses it only because this wing does not start in the centre plane
    document = json.loads(data)
    assert np.array_equal([section["points"] for section in document["sections"]], outer.points)
    assert document["format"] == outer_file.FORMAT and outer.sha256 == writer.sha256_hex(data)
    with pytest.raises(outer_file.OuterFileError, match="off the centre plane"):
        outer_file.parse_outer_sections(data)


def _curve_distance(points, curve):
    from scipy.spatial import cKDTree

    return cKDTree(inner._dense(curve, 40)).query(points)[0]


def test_the_wing_past_a_winglets_attachment_is_a_winglet_and_reads_back():
    stations, source = wing(STRAIGHT)
    stations["attachment_s_mm"] = -6.0
    for station in stations["stations"]:
        station["leading_edge"][1] += 60.0
    source["frame"] = stations["frame"] = {**FRAME, "origin_mm": [2.0, 60.0, -3.0]}
    _, context = build._build_outer("t", stations, source, SETTINGS, work_dir=None)
    outer, data = law_wing.outer_wing(context)
    assert outer.kinds[:6] == ("wing", "wing", "wing", "winglet", "winglet", "cap")
    again = outer_file.parse_outer_sections(data)
    assert np.array_equal(again.points, outer.points) and again.kinds == outer.kinds and again.sha256 == outer.sha256
    assert all(np.allclose([p.a, p.b, p.n], [r.a, r.b, r.n]) for p, r in zip(again.planes, outer.planes))


def test_a_port_wing_is_offset_too():
    """Seen from its own side, its lower skin comes first; the wall is the depth all the same."""
    stations, source = wing(STRAIGHT, naca=True)
    source["span"] = [0, -1, 0]
    for side in source["sides"]:
        side["coefficients"] = (np.array(side["coefficients"]) * [1, -1, 1]).tolist()
    for station in stations["stations"]:
        station["leading_edge"][1] *= -1
    _, context = build._build_outer("Port", stations, source, SETTINGS, work_dir=None)
    outer, _ = law_wing.outer_wing(context)
    assert outer.outboard.tolist() == [0, -1, 0] and outer.up.tolist() == [0, 0, -1]
    assert (outer.points[0][outer.nose_index // 2] + [0, 0, 3])[2] < -1.0                # its first skin is the lower one
    port = row_skin.OuterWing(outer)
    assert np.abs(port.skin.wall(port.station(0, 1.0)["points"]) - 1.0).max() < 1e-6


# The curves and plan of outer bundles as c420e9a wrote them, before offsets had closing caps; NumPy 2.4.6, SciPy 1.18.0.
OUTER_AS_BEFORE = {"sharp": "fac3bfbf938d99c67a8997d924aaaa649c5bc4408935f3cb9631eac16ba53423",
                   "blunt": "c5532c7868d5a3e2274864d3519793b333061f96bb09ebcb66046303b2ef0a72"}


def outer_digest(files):
    """One hash over a bundle's curves, plan and tip point."""
    kept = {leaf: writer.sha256_hex(data) for leaf, data in files.items()
            if leaf.endswith(".sldcrv") or leaf in ("boundary-plan.json", "tip-point.json")}
    return writer.sha256_hex(json.dumps(kept, sort_keys=True).encode())


@pytest.mark.parametrize("edge", OUTER_AS_BEFORE)
def test_an_outer_bundle_without_offsets_is_what_it_always_was(edge):
    if inner.environment() != {**inner.environment(), "numpy": "2.4.6", "scipy": "1.18.0"}:
        pytest.skip("the digests were taken with NumPy 2.4.6 and SciPy 1.18.0")
    strip = {"sharp": {}, "blunt": {"strip": 1.5, "naca": True}}[edge]
    files = build.build_tip("Before", *wing(STRAIGHT[-3:], **strip), SETTINGS, work_dir=None)
    assert outer_digest(files) == OUTER_AS_BEFORE[edge]


def test_outer_bundle_is_unchanged_by_the_offset(straight):
    stations, source, outer, _ = straight
    assert outer == build.build_tip("Test tip", stations, source, SETTINGS, work_dir=None, supported=True)


def test_the_inner_body_follows_the_offset_and_ends_in_its_own_cap(straight, skin):
    *_, files = straight
    wing_ = row_skin.OuterWing(skin[1])
    report = json.loads(files[inner.OFFSET_REPORT])
    plan, stations = _plan(files), json.loads(files["stations.json"])["stations"]
    cap = report["cap"]
    assert [s["region"] for s in stations].count("closing cap") == 1 and stations[-1]["region"] == "closing cap"
    # its round nose, about 0.6 mm, is read in the cap as the last section has it: taken from the guides alone it was 0.03
    # mm off and spoilt the wall in the wide gaps below, and the body was refused
    assert stations[-1]["cut"]["how"] == "offset nose"
    assert not cap["misses"] and cap["reach_mm"] == pytest.approx(0.35 * cap["chord_mm"])
    start, tip = np.array(cap["start_mm"])[1], np.array(plan["tip"])
    assert tip[1] - start == pytest.approx(cap["reach_mm"], abs=1e-6)
    # below the cap the wall is the depth, in the cap never less
    for n, join in enumerate(plan["joins"]):
        wall = wing_.skin.wall(np.vstack([inner._dense(_curve(files, name), 3) for name in join["curves"]])) - 1.0
        assert wall.min() >= -inner.WALL_LIMIT_MM
        assert wall.max() <= inner.WALL_LIMIT_MM or n == len(plan["joins"]) - 1
    for guide in plan["ops"][1]["d2"]:
        rows = _curve(files, guide["curve"])
        assert np.array_equal(rows[-1], tip)
        assert (wing_.skin.wall(inner._dense(rows, 5)) - 1.0).min() >= -inner.WALL_LIMIT_MM
    # it closes as sqrt(1 - (h / R)^3) of the section, seen where the wing is still one section all along
    le, te = (_curve(files, f"inner_Test tip_{end}")[len(stations) - 1:] for end in ("le", "te"))
    level = np.flatnonzero(le[:, 1] < -1.0)
    h = (le[level, 1] - start) / cap["reach_mm"]
    assert len(level) >= 3 and h.max() > 0.25
    assert np.allclose((te - le)[level, 0] / cap["chord_mm"], np.sqrt(1 - h**3), atol=2e-4)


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
    assert offset_report["feature_prefix"] == "inner_" and offset_report["inward_offset_mm"] == 1.0
    assert all(name.startswith("inner_Test tip_") for name in [*plan["files"], *(j["name"] for j in plan["joins"])])
    text = json.dumps([offset_report, report, plan])
    assert "in100" not in text and report["written_curves"]["passes"]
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
    assert files is None and "leaves no section in the centre plane" in refusal
    assert outer[build.MANIFEST]


def test_a_blunt_inner_trailing_edge_is_refused_and_says_why():
    stations, source = wing(STRAIGHT, strip=1.5, naca=True)
    _, files, refusal = build.build_tip_offset("Blunt", stations, source, SETTINGS, 0.2, work_dir=None,
                                               starts={0.2: {"outboard": -30.0}})
    assert files is None and "inner trailing edge would be blunt" in refusal and "It is sharp from" in refusal


@pytest.fixture(scope="module")
def tapered():
    """Swept 16.7 deg, tapered 0.3 mm per mm, flared (rise 0.002 (s + 150)^2): every skin tilts out of the plane."""
    a = 0.002
    stations, source = wing(
        (-150.0, -100.0, -60.0, -30.0, -12.0, -5.0, -2.0, 0.0), chord=lambda s: 100.0 - 0.3 * s,
        sweep=0.3, taper=-0.3, rise=lambda s: a * (s + 150) ** 2, rise1=lambda s: 2 * a * (s + 150),
        rise2=lambda s: 2 * a)
    _, context = build._build_outer("Tapered", stations, source, SETTINGS, work_dir=None)
    return row_skin.OuterWing(law_wing.outer_wing(context)[0])


@pytest.mark.parametrize("station", [0, 3, 7, 9, 20])
def test_tapered_swept_flared_sections_hold_the_3d_wall(tapered, station):
    d, plane = 1.5, tapered.planes[station]
    result = tapered.station(station, d)
    assert np.abs((result["points"] - plane.origin) @ plane.n).max() < 1e-9
    assert np.abs(tapered.skin.wall(result["points"]) - d).max() < 1e-5
    from scipy.spatial import cKDTree

    flat = cKDTree(plane.to_2d(tapered.outer.points[station])).query(result["outline"])[0]
    assert flat.max() - d > 0.01        # a flat offset in the plane would not hold the wall
    assert any(c["where"] == "tail" for c in result["corners"])


@pytest.fixture(scope="module")
def thin_nose():
    stations, source = wing((-30.0, -6.0, -2.0, 0.0), thickness=0.03)
    _, context = build._build_outer("Thin", stations, source, SETTINGS, work_dir=None)
    return row_skin.OuterWing(law_wing.outer_wing(context)[0])


def test_a_nose_tighter_than_d_creases_and_records_its_side(thin_nose):
    section = thin_nose.station(0, 0.4)                                 # nose radius about 0.18 mm
    noses = [c for c in section["corners"] if c["where"] == "nose"]
    assert noses and all(c["side"] in ("upper", "lower", "upper/lower") for c in noses)
    assert max(c["turn_deg"] for c in noses) > 20
    drawn = inner.draw_section(section, bodies.FRACTIONS, bodies.FRACTIONS)
    meeting = [c for c in noses if c["side"] == "upper/lower"]
    assert drawn["cut"]["how"] == ("crease" if meeting else "offset nose")
    if meeting:
        assert np.linalg.norm(np.array(meeting[0]["xyz"]) - drawn["nose"]) < 1e-9
    for side in ("upper", "lower"):
        dense = inner._dense(drawn[side], 16)
        assert np.abs(thin_nose.skin.wall(dense) - 0.4).max() <= inner.WALL_LIMIT_MM


@pytest.fixture(scope="module")
def blunt_wing():
    stations, source = wing((-20.0, -6.0, -2.0, 0.0), strip=1.5, naca=True)
    _, context = build._build_outer("Blunt", stations, source, SETTINGS, work_dir=None)
    return row_skin.OuterWing(law_wing.outer_wing(context)[0])


def test_blunt_outer_trailing_edge_gives_a_blunt_inner_strip(blunt_wing):
    widths = {}
    for d in (0.05, 0.25, 0.5, 1.0):
        result = blunt_wing.station(0, d)
        widths[d] = result["strip_mm"] if result["blunt"] else 0.0
        assert np.abs(blunt_wing.skin.wall(result["points"]) - d).max() < 1e-6
        if result["blunt"]:
            assert sum(c["side"] == "strip" for c in result["corners"]) == 2
    assert widths[0.05] > widths[0.25] > 0 and widths[1.0] == 0.0


def test_a_blunt_inner_section_is_drawn_with_its_strip(blunt_wing):
    from airfoil_converter.tip import plan as tip_plan

    section = blunt_wing.station(3, 0.2)
    assert section["blunt"] and section["strip_mm"] > 1.0
    drawn = inner.draw_section(section, bodies.FRACTIONS, bodies.FRACTIONS)
    assert drawn["blunt"] and np.array_equal(drawn["te_line"][0], drawn["lower"][-1])
    assert np.array_equal(drawn["te_line"][1], drawn["upper"][0])
    assert np.array_equal(drawn["guides"]["te_upper"], drawn["upper"][0])
    assert np.array_equal(drawn["guides"]["te_lower"], drawn["lower"][-1])
    for side in ("upper", "lower"):
        dense = inner._dense(drawn[side], 8)
        assert np.abs(blunt_wing.skin.wall(dense) - 0.2).max() <= inner.WALL_LIMIT_MM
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


@pytest.fixture(scope="module")
def pair_of_depths():
    """A short wing's outer bundle and a set of its inner bodies at 1.0 and 1.15 mm, a pair, and 9 mm, too deep. The caps
    are pinned, for time."""
    stations, source = wing(STRAIGHT, naca=True)
    outer, files, refusal = build.build_tip_offsets("Test tip", stations, source, SETTINGS, [1.0, 1.15, 9.0],
                                                    pairs=[(1.0, 1.15)], top_seam={"outboard": -40.0}, work_dir=None,
                                                    starts={1.0: {"outboard": -16.0}}, reaches={1.0: 33.0, 1.15: 32.5})
    assert refusal is None
    return stations, source, outer, files


def test_a_list_of_depths_gives_a_set_beside_an_unchanged_outer_bundle(pair_of_depths, straight):
    _, _, outer, files = pair_of_depths
    assert outer == straight[2]
    parent = json.loads(files["inner-bodies.json"])
    assert [body["folder"] for body in parent["bodies"]] == ["in100", "in115"] and parent["pairs"][0]["passes"]
    assert parent["refused"][0]["depth_mm"] == 9.0 and 1.15 < parent["refused"][0]["deepest_mm"] < 9.0
    assert parent["source"]["outer_manifest_sha256"] == writer.sha256_hex(outer[build.MANIFEST])
    assert parent["frame"] == FRAME and parent["outer"]["sha256"] == writer.sha256_hex(files["outer-sections.json"])
    # the same body either way, but for its names and its pair's start
    report = json.loads(files["in100/offset-report.json"])
    assert report["feature_prefix"] == "in100_" and "outer_manifest_sha256" not in report


def test_the_step_check_reads_a_set_whose_wing_starts_outboard(pair_of_depths, tmp_path):
    from airfoil_converter.tip import step_check

    *_, files = pair_of_depths
    for path, data in files.items():
        (tmp_path / path).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / path).write_bytes(data)
    with pytest.raises(outer_file.OuterFileError, match="off the centre plane"):
        outer_file.parse_outer_sections(files["outer-sections.json"])
    manifest, wing_ = step_check.read_set(tmp_path)
    planned = step_check.read_bundle(tmp_path, "in100", manifest, wing_)
    axis, origin = step_check.root_of(step_check.Surroundings(wing_, planned.base))
    assert np.allclose(axis, [0, 1, 0]) and origin[1] == pytest.approx(-60.0)


class Core:
    """tools_tip's core, answering with what is ready and recording what was asked."""

    def __init__(self, outer, **answers):
        self.outer, self.answers, self.asked = outer, answers, []

    def _answer(self, kind, inward, options):
        self.asked.append((kind, inward, options))
        found = self.answers[kind]
        return self.outer, *((None, found) if isinstance(found, str) else (found, None))

    def build_tip_offset(self, name, stations, source, settings, inward, *, work_dir, supported, **options):
        return self._answer("one", inward, options)

    def build_tip_offsets(self, name, stations, source, settings, depths, *, work_dir, supported, **options):
        return self._answer("several", depths, options)


def contents(folder):
    return {p.relative_to(folder).as_posix(): p.read_bytes() for p in folder.rglob("*") if p.is_file()}


def test_mcp_publishes_a_set_and_retires_what_it_replaces(pair_of_depths, straight, tmp_path, monkeypatch):
    pytest.importorskip("mcp")
    from airfoil_converter import swboundary
    from airfoil_converter.mcp import tools_tip
    from airfoil_converter.mcp.server import ServerContext

    *_, outer, files = pair_of_depths
    core = Core(outer, one=straight[3], several=files)
    monkeypatch.setattr(tools_tip, "_core", lambda: core)
    ctx = ServerContext.create(str(tmp_path))
    make = lambda **offset: tools_tip.build(ctx, "Test tip", {}, {}, {}, folder="tip", offset=offset)["offset"]  # noqa: E731
    target = tmp_path / "tip-inner"
    result = make(inward_mm=[1.0, 1.15, 9.0], pairs=[[1.0, 1.15]], top_seam={"outboard": -40.0}, nose_radius=0.2,
                  starts={"1.0": {"outboard": -20.0}}, reaches={"1.15": 12})
    assert core.asked[-1] == ("several", [1.0, 1.15, 9.0], {
        "pairs": [[1.0, 1.15]], "top_seam": {"outboard": -40.0}, "nose_radius": 0.2, "starts": {1.0: {"outboard": -20.0}},
        "reaches": {1.15: 12}})
    assert contents(target) == files and result["inner_bodies"] == "tip-inner/inner-bodies.json"
    assert [body["depth_mm"] for body in result["bodies"]] == [1.0, 1.15]
    assert result["bodies"][1]["folder"] == "tip-inner/in115" and result["bodies"][1]["curve_count"] > 40
    assert result["refused_depths"][0]["depth_mm"] == 9.0 and result["pairs"][0]["passes"]
    assert len(swboundary.load_set(target)) == 2                      # as published it is ready for SolidWorks
    again = make(inward_mm=[1.0, 1.15, 9.0])
    assert all(body["changed_files"] == 0 for body in again["bodies"]) and "retired_inner_files" not in again
    # another set: the body it does not have goes, and a stranger's file stays
    (target / "in115" / "notes.txt").write_bytes(b"mine")
    parent = json.loads(files["inner-bodies.json"])
    fewer = {path: data for path, data in files.items() if not path.startswith("in115/")}
    fewer["inner-bodies.json"] = json.dumps({**parent, "bodies": parent["bodies"][:1]}).encode()
    core.answers["several"] = fewer
    assert set(make(inward_mm=[1.0])["retired_inner_files"]) == {"in115"}
    assert contents(target) == {**fewer, "in115/notes.txt": b"mine"}
    (target / "in115" / "notes.txt").unlink()
    (target / "in115").rmdir()
    # one old-style depth in the same folder replaces the set, and a set replaces that
    assert make(inward_mm=1.0)["name"] == "inner_Test tip"
    assert core.asked[-1] == ("one", 1.0, {})
    assert contents(target) == straight[3] and [p for p in target.iterdir() if p.is_dir()] == []
    core.answers["several"] = files
    assert "inner_Test tip" in make(inward_mm=[1.0, 1.15])["retired_inner_files"]
    assert contents(target) == files
    # every depth refused, or none could be made: the old set goes, the outer bundle stays, and the result says why
    nothing = {"inner-bodies.json": json.dumps({**parent, "bodies": [], "refused": [{"reason": "9 mm: too deep"}]}).encode()}
    core.answers["several"] = nothing
    refused = make(inward_mm=[9.0])
    assert "9 mm: too deep" in refused["refused"] and "outer bundle was published" in refused["refused"]
    assert not contents(target) and contents(tmp_path / "tip") == outer
    core.answers["several"] = "could not be built"
    assert "could not be built" in make(inward_mm=[9.0])["refused"]


def test_mcp_a_set_that_cannot_be_published_leaves_no_manifest(pair_of_depths, tmp_path, monkeypatch):
    pytest.importorskip("mcp")
    from airfoil_converter.mcp import tools_tip
    from airfoil_converter.mcp.server import ServerContext

    *_, outer, files = pair_of_depths
    core = Core(outer, several={**files, "in115/SHA256SUMS.json": b"{}"})
    monkeypatch.setattr(tools_tip, "_core", lambda: core)
    ctx = ServerContext.create(str(tmp_path))
    make = lambda **more: tools_tip.build(ctx, "Test tip", {}, {}, {}, folder="tip", offset={"inward_mm": [1.0, 1.15]}, **more)  # noqa: E731
    assert "not published" in make()["offset"]["refused"]
    assert not contents(tmp_path / "tip-inner")                       # the body published before the bad one went too
    # a stranger's file in the way is only replaced when asked
    core.answers["several"] = files
    (tmp_path / "tip-inner" / "inner-bodies.json").write_bytes(b"mine")
    assert "did not write it" in make()["offset"]["refused"]
    assert contents(tmp_path / "tip-inner") == {"inner-bodies.json": b"mine"}
    assert len(make(overwrite=True)["offset"]["bodies"]) == 2


@pytest.mark.parametrize("offset, message", [
    ({"inward_mm": []}, "a list of different ones"), ({"inward_mm": [1.0, 1.0]}, "a list of different ones"),
    ({"inward_mm": [1.0, "2"]}, "a list of different ones"), ({"inward_mm": [1.0], "pairs": [[1.0, 2.0]]}, "both in inward_mm"),
    ({"inward_mm": [1.0], "pairs": [[1.0, 1.0]]}, "both in inward_mm"),
    ({"inward_mm": [1.0, 2.0], "pairs": [1.0, 2.0]}, "both in inward_mm"),
    ({"inward_mm": [1.0], "starts": {"2.0": "wing_s001"}}, "starts is given for 2.0"),
    ({"inward_mm": [1.0], "starts": "wing_s001"}, "starts must be an object"),
    ({"inward_mm": [1.5], "starts": {"1.5": "wing_s001", "1.50": "wing_s002"}}, "starts gives the 1.5 mm depth twice"),
    ({"inward_mm": [1.5], "reaches": {"1.5": 9, "1.50": 9}}, "reaches gives the 1.5 mm depth twice"),
    ({"inward_mm": [1.5], "nose_radius": {"1.50": 0.2, "1.5": 0.3}}, "nose_radius gives the 1.5 mm depth twice"),
    ({"inward_mm": [1.0], "nose_radius": 0}, "nose_radius must be a distance"),
    ({"inward_mm": [1.0], "seam": 3}, "with any of pairs, top_seam"),
    ({"inward_mm": [1.5, 1.65], "pairs": [[[1.5], [1.65]]]}, "two different depths"),
    ({"inward_mm": [1.5, 1.65], "pairs": [[1.5, {"a": 1}]]}, "two different depths"),
    ({"inward_mm": [1.5, 1.65], "pairs": [(1.5, 1.65)]}, "two different depths"),
    ({"inward_mm": [1.0], "top_seam": 3}, "top_seam must be"), ({"inward_mm": [1.0], "top_seam": {"up": "x"}}, "top_seam"),
    ({"inward_mm": [1.0], "top_seam": {"aft": 3}}, "top_seam"), ({"inward_mm": [1.0], "top_seam": ""}, "top_seam"),
    ({"inward_mm": [1.0], "starts": {"1.0": 80}}, "starts must give each depth"),
    ({"inward_mm": [1.0], "reaches": {"1.0": -2}}, "reaches must give each depth a distance"),
    ({"inward_mm": [1.0], "reaches": {"1.0": "9"}}, "reaches must give each depth a distance"),
    ({"inward_mm": [1.0], "nose_radius": {"1.0": [0.2]}}, "nose_radius must give each depth a distance"),
    ({"inward_mm": 1.0, "nose_radius": "0.2"}, "nose_radius must be a distance"),
])
def test_mcp_offset_requests_that_make_no_sense(tmp_path, offset, message):
    pytest.importorskip("mcp")
    from airfoil_converter.export import InputError
    from airfoil_converter.mcp import tools_tip
    from airfoil_converter.mcp.server import ServerContext

    ctx = ServerContext.create(str(tmp_path))
    with pytest.raises(InputError, match=message):
        tools_tip.build(ctx, "Test tip", {}, {}, {}, folder="tip", offset=offset)
    assert not any(tmp_path.iterdir())


def test_guide_separation_finds_coincident_rows():
    tip = [0.0, 0.0, 0.0]
    apart = {"a": np.array([[1.0, 0, 0], [0.5, 0, 0], tip]), "b": np.array([[1.0, 1, 0], [0.5, 0.5, 0], tip])}
    assert inner.guide_separation(apart)["min_mm"] == pytest.approx(0.5)
    shared = {"a": apart["a"], "b": np.array([[1.0, 1, 0], [0.5, 0, 0], tip])}
    reading = inner.guide_separation(shared)
    assert reading["min_mm"] == 0.0 and set(reading["guides"]) == {"a", "b"}


def test_any_failure_on_the_inner_path_still_returns_the_outer_bundle(monkeypatch):
    def broken(*args, **kwargs):
        raise RuntimeError("boom")

    monkeypatch.setattr(bodies, "build", broken)
    stations, source = wing(STRAIGHT[-3:])
    alone = build.build_tip("t", stations, source, SETTINGS, work_dir=None)
    for make, offsets in ((build.build_tip_offset, 1.0), (build.build_tip_offsets, [1.0, 1.2])):
        outer, files, refusal = make("t", stations, source, SETTINGS, offsets, work_dir=None)
        assert files is None and "RuntimeError: boom" in refusal
        assert outer == alone


def test_outer_bundles_still_refuse_an_injected_offset_report(straight, tmp_path):
    from hashlib import sha256

    from airfoil_converter import swboundary

    _, _, outer, files = straight

    def write(folder, bundle):
        folder.mkdir()
        for leaf, data in bundle.items():
            (folder / leaf).write_bytes(data)

    # an outer bundle that claims to be an inner one by carrying an offset report
    injected = dict(outer)
    injected[inner.OFFSET_REPORT] = files[inner.OFFSET_REPORT]
    sums = json.loads(injected[build.MANIFEST])
    sums[inner.OFFSET_REPORT] = sha256(injected[inner.OFFSET_REPORT]).hexdigest()
    injected[build.MANIFEST] = json.dumps(sums).encode()
    write(tmp_path / "injected", injected)
    with pytest.raises(ValueError):
        swboundary._load_bundle(tmp_path / "injected")
    # (three-curve joins: tests/test_swboundary.py, on a blunt outer bundle)


def test_mcp_inner_publish_failure_and_project_owned_stale_files(straight, tmp_path, monkeypatch):
    pytest.importorskip("mcp")
    from airfoil_converter import store
    from airfoil_converter.mcp import tools_tip
    from airfoil_converter.mcp.server import ServerContext

    _, _, outer, files = straight
    state = {"inner": files}

    def build_tip_offset(name, stations, source, settings, inward, *, work_dir, supported):
        return outer, state["inner"], None if state["inner"] else "refused for the test"

    monkeypatch.setattr(tools_tip, "_core", lambda: type("Core", (), {
        "build_tip_offset": staticmethod(build_tip_offset)})())
    ctx = ServerContext.create(str(tmp_path))
    assert tools_tip.build(ctx, "Test tip", {}, {}, {}, folder="tip", offset={"inward_mm": 1.0})["offset"]
    folder = tmp_path / "tip-inner"
    # an inner bundle that will not publish: the outer still does, and the result says so
    broken = dict(files)
    broken[build.MANIFEST] = b"{}"
    state["inner"] = broken
    result = tools_tip.build(ctx, "Test tip", {}, {}, {}, folder="tip", offset={"inward_mm": 1.0})
    assert "not published" in result["offset"]["refused"]
    assert "outer bundle was published" in result["offset"]["refused"]
    assert result["folder"] == "tip"
    # that failure retired the earlier inner bundle; publish it again, edit one curve, claim one for a project
    state["inner"] = files
    tools_tip.build(ctx, "Test tip", {}, {}, {}, folder="tip", offset={"inward_mm": 1.0})
    plan = json.loads(files["boundary-plan.json"])
    edited, owned = list(plan["files"].values())[:2]
    (folder / edited).write_bytes(b"edited by hand")
    part = folder / "part.SLDPRT"
    part.write_bytes(b"")
    sidecar = store.Sidecar(exports=[store.ExportRecord(
        export_id="exp-1", name_index=1, stem="x", source="x.csv", settings={},
        curves=[store.CurveRecord(role="airfoil", file=str(folder / owned), feature="unrelated")])])
    store.save(store.sidecar_path(str(part)), sidecar)
    state["inner"] = None
    refused = tools_tip.build(ctx, "Test tip", {}, {}, {}, folder="tip", offset={"inward_mm": 2.0},
                              project=str(part))
    left = {p.name for p in folder.iterdir()}
    assert edited in left and owned in left and build.MANIFEST not in left
    assert edited not in refused["offset"]["retired_inner_files"]
    assert (folder / edited).read_bytes() == b"edited by hand"


def uneven_rows(spans):
    """Rows (61 a side) of a tapered, swept NACA 0012 wing along +y with its sections at spans."""
    x = 0.5 * (1 - np.cos(np.pi * np.linspace(0.0, 1.0, 61)))
    y = np.interp(x, X, NACA)
    x, y = np.r_[x[::-1], x[1:]], np.r_[y[::-1], -y[1:]]
    return np.array([np.column_stack((x * (160 - 0.07 * s) + 0.54 * s, np.full(len(x), s), y * (160 - 0.07 * s)))
                     for s in spans])


def test_surface_evaluation_builds_only_the_rows_it_uses():
    surface = offset.RowSurface(uneven_rows((0.0, 40.0, 120.0, 121.0, 200.0)))
    rng = np.random.default_rng(1)
    sigma = np.r_[rng.uniform(-0.5, surface.K - 1, 200), 0.0, surface.K - 1]
    take = rng.integers(0, surface.M - 26, len(sigma))[:, None] + np.arange(26)
    n = np.arange(len(sigma))[:, None]
    for whole, near in zip(surface.rows_at(sigma), surface._rows_near(sigma, take)):
        assert np.array_equal(whole[n, take], near)


@pytest.mark.parametrize("flip", [False, True])
def test_the_foot_search_goes_on_along_an_edge_it_has_reached(flip):
    # a flat patch with its two directions far from square: past its edge at 0 (or 1) the nearest point is on the edge,
    # and not where the search over both parameters, cut off at the edge, leaves the other one
    A, B = np.array([1.0, 0.0, 0.0]), np.array([0.8, 0.6, 0.0])

    def evaluate(a, b):
        zero = np.zeros((len(a), 3))
        return a[:, None] * A + b[:, None] * B, np.tile(A, (len(a), 1)), np.tile(B, (len(a), 1)), zero, zero, zero

    edge = 1.0 if flip else 0.0
    points = edge * A + 0.5 * B + np.array([[side, 0.0, 0.1] for side in np.linspace(0.05, 0.3, 6)]) * [1 if flip else -1, 0, 1]
    a, b, dist, _ = offset._newton_foot(evaluate, points, np.full(6, 0.5), np.full(6, 0.5), ((0.0, 1.0), (0.0, 1.0)))
    along = (points - edge * A) @ B
    assert (a == edge).all() and np.abs(b - along).max() < 1e-9
    assert np.abs(dist - np.linalg.norm(points - edge * A - along[:, None] * B, axis=1)).max() < 1e-12
    # the same with the two parameters changed over
    swapped = lambda b, a: tuple(evaluate(a, b)[n] for n in (0, 2, 1, 3, 4, 5))  # noqa: E731
    b, a, again, _ = offset._newton_foot(swapped, points, np.full(6, 0.5), np.full(6, 0.5), ((0.0, 1.0), (0.0, 1.0)))
    assert (a == edge).all() and np.abs(again - dist).max() < 1e-12


def test_the_foot_search_crosses_a_station_between_uneven_gaps():
    # stations 80 mm and 1 mm apart either side of station 2: the plain search stops there up to half a mm short
    rows = uneven_rows((0.0, 40.0, 120.0, 121.0, 200.0, 280.0))
    patch = offset.WingPatch(rows, 60)
    surface = patch.surface

    def evaluate(t, sigma):
        e = surface.evaluate(t, sigma)
        return e["X"], e["Xt"], e["Xs"], e["Xtt"], e["Xts"], e["Xss"]

    t = np.arange(4.0, 117.0)
    sigma = np.full(len(t), 2.0 - 0.005)
    outer = patch.frame(t, sigma)
    points = outer["X"] + 1.5 * outer["N"]
    bounds = ((0.0, surface.M - 1.0), (-0.5, surface.K - 1.0))
    for seed in (-0.02, 0.02, 0.3):
        _, _, dist, _ = offset._station_foot(evaluate, points, t + 0.4, sigma + seed, bounds)
        assert np.abs(dist - 1.5).max() < 1e-6
    plain = offset._newton_foot(evaluate, points, t + 0.4, sigma + 0.02, bounds)[2]
    assert plain.max() > 1.5 + 0.1              # the case the restart is for
