"""Handoff, refusal and portable bundle regression tests."""

import json

import pytest

np = pytest.importorskip("numpy")
interpolate = pytest.importorskip("scipy.interpolate")

from airfoil_converter import writer
from airfoil_converter.tip import build
from airfoil_converter.tip import check


@pytest.fixture
def sharp_input():
    # A straight extrusion of a symmetric 100 mm section.
    u = np.linspace(0.0, 1.0, 101)
    x = 50 * (1 - np.cos(np.pi * u))
    y = 14 * np.sin(np.pi * u) * (1 - 0.7 * u)
    y[-1] = 0
    frame = {"from": "fixture XYZ", "to": "translated XYZ", "matrix": np.eye(3).tolist(),
             "origin_mm": [2.0, 0.0, -3.0]}
    law_source = {
        "format": "cap-law-source", "version": 1, "units": "mm", "frame": frame,
        "guide_parameter": "chord_cosine", "span": [0, 1, 0], "chord": [1, 0, 0],
        "sides": [], "trailing_profile": None,
    }
    for sign in (1, -1):
        jets = np.zeros((len(u), 3, 3))
        jets[:, 0, 0] = x
        jets[:, 0, 2] = sign * y
        jets[:, 1, 1] = 1
        spline = interpolate.make_interp_spline(u, jets, k=5)
        law_source["sides"].append({"kind": "spline", "degree": 5, "knots": spline.t.tolist(),
                                    "coefficients": spline.c.tolist()})
    outline = np.column_stack((np.r_[x[::-1], x[1:]], np.r_[y[::-1], -y[1:]])).tolist()
    spans = [-4, -2, 0]
    handoff = {
        "format": "wing-builder-law-stations", "version": 1, "units": "mm",
        "frame": frame, "source": {"fixture": "analytic"}, "s_mm": spans,
        "attachment_s_mm": 0,
        "stations": [
            {"leading_edge": [2, span, -3], "chord_direction": [1, 0, 0],
             "up_direction": [0, 0, 1], "chord": 100, "profile": outline}
            for span in spans
        ],
    }
    return handoff, law_source


def test_public_sharp_k_refuses_before_build_and_core_can_plan_it(sharp_input, tmp_path):
    stations, source = sharp_input
    settings = {"reach_mm": 20, "sharp_steps_short": 1}
    with pytest.raises(ValueError, match="k must be 2 or 3"):
        build.plan_tip(source, settings, supported=True)
    with pytest.raises(ValueError, match="k must be 2 or 3"):
        build.build_tip("tip", stations, source, settings, work_dir=tmp_path, supported=True)
    assert not list(tmp_path.iterdir())
    assert build.plan_tip(source, settings)["sharp_steps_short"] == 1


@pytest.mark.parametrize(("changes", "message"), [
    ({"format": "tip-stations"}, "wing-builder-law-stations"),
    ({"version": True}, "version 1"),
    ({"units": "m"}, "units must be mm"),
    ({"frame": {"matrix": []}}, "complete cap law source frame"),
    ({"source": "file"}, "source object"),
    ({"s_mm": [-4, -4, 0]}, "strictly increasing"),
    ({"s_mm": [-4, 0]}, "matching nonempty"),
    ({"s_mm": [-4, 0, float("inf")]}, "finite"),
    ({"attachment_s_mm": float("nan")}, "attachment_s_mm must be finite"),
    ({"stations": [None] * 3}, "must be an object"),
])
def test_wing_station_handoff_is_validated(sharp_input, changes, message):
    stations, source = sharp_input
    with pytest.raises(ValueError, match=message):
        build._wing_input({**stations, **changes}, source["frame"])


def test_winglet_handoff_keeps_its_inboard_attachment(sharp_input):
    stations, source = sharp_input
    stations["s_mm"] = [0, 2, 4]
    stations["on_winglet"] = [False, True, True]
    spans, records, _ = build._wing_input(stations, source["frame"])
    assert spans == [0, 2, 4]
    assert records == stations["stations"]


def test_portable_bundle_preserves_tip_and_curve_rows(sharp_input, tmp_path):
    stations, source = sharp_input
    files = build.build_tip("Test tip", stations, source, {"reach_mm": 20}, work_dir=tmp_path)
    assert not list(tmp_path.iterdir())
    manifest = json.loads(files[build.MANIFEST])
    assert manifest == {name: writer.sha256_hex(data)
                        for name, data in files.items() if name != build.MANIFEST}
    tip = json.loads(files["tip-point.json"])
    plan = json.loads(files["boundary-plan.json"])
    report = json.loads(files["tip-report.json"])
    for document in (tip, plan, report):
        assert document["frame"] == source["frame"]
        assert document["source"] == stations["source"]
        assert document["version"] == 1
        assert document["units"] == "mm"
    assert report["written_curves"]["passes"]
    assert report["wing_seam"]["forward"]["max_error_mm"] < report["wing_seam"]["forward"]["limit_mm"]
    assert any("outside what was measured" in note for note in report["notes"])
    assert all(plan["files"][name].startswith(report["name"] + "_") for name in plan["imports"])
    assert len(report["input_sha256"]["law_source"]) == 64
    for guide in plan["ops"][1]["d2"]:
        assert files[plan["files"][guide["curve"]]].split(b"\r\n")[-2] == tip["row"].encode("ascii")


def test_true_sharp_wedge_reports_accepted_smooth_edge():
    from types import SimpleNamespace

    wedge = SimpleNamespace(sharp_trailing_edge=True, te_vertical=False, reach=20, seam_chord=100)
    assert "smooth TE, accepted" in build._notes(wedge, build.layout.TipSettings(reach_mm=20))


def test_readback_failure_does_not_produce_a_bundle(sharp_input, tmp_path, monkeypatch):
    stations, source = sharp_input
    monkeypatch.setattr(check, "check_curves",
                        lambda *args, **kwargs: {"passes": False, "gates": {"counts": {"passes": False}}})
    with pytest.raises(ValueError, match="read-back failed: counts"):
        build.build_tip("tip", stations, source, {"reach_mm": 20}, work_dir=tmp_path)
    assert not list(tmp_path.iterdir())


def test_parent_ladder_uses_first_written_section_pass(monkeypatch):
    from types import SimpleNamespace

    law = SimpleNamespace(source=SimpleNamespace(guide_parameter="measured"))
    settings = build.layout.TipSettings(reach_mm=20)
    schedule = {"cap_s_mm": [1.0], "fractions": [0.25, 0.75]}
    rungs = []
    monkeypatch.setattr(build.layout, "cap_station", lambda law, span, split, samples: {"samples": samples})

    def write_candidate(records, stem, fractions, settings):
        rungs.append(records[-1]["samples"])
        return rungs[-1]

    def check_candidate(law, spans, candidate):
        return {"section": "tip_s02", "s_mm": spans[0], "value": 0.003 / candidate}

    monkeypatch.setattr(build, "_build_law", write_candidate)
    monkeypatch.setattr(build, "_parent_written_error", check_candidate)
    records, written, samples, report = build._make_stations(law, schedule, [{}], "tip", settings)
    assert report["passes"]
    assert rungs == [241, 481]
    assert samples == written == records[-1]["samples"] == 481
    assert [step["samples_per_skin"] for step in report["steps"]] == rungs


def test_close_guide_error_names_the_tip_setting_to_change(sharp_input):
    with pytest.raises(ValueError, match="given twice.*tip_rim_radius_mm"):
        build._build_law(sharp_input[0]["stations"], "tip", [0.25, 0.25], build.layout.TipSettings(reach_mm=20))


def test_shifted_wing_stations_are_refused_before_writing(sharp_input, tmp_path):
    stations, source = sharp_input
    for station in stations["stations"]:
        station["leading_edge"][1] += 100
    with pytest.raises(ValueError, match=r"misses the cap law attachment \(plane 100 mm"):
        build.build_tip("tip", stations, source, {"reach_mm": 20}, work_dir=tmp_path)
    assert not list(tmp_path.iterdir())


def test_seam_compares_interior_of_the_final_profile(sharp_input):
    stations, source = sharp_input
    station = stations["stations"][-1]
    points = [row.copy() for row in station["profile"]]
    points[50][1] += 0.25
    station["profile"] = points
    law, settings, _ = build._prepare(source, {"reach_mm": 20}, supported=True)
    with pytest.raises(ValueError, match="profile misses the cap law.*profile row 51"):
        build._check_wing_seam(station, law, settings)


def test_rotated_seam_accepts_arbitrary_sampling_in_the_part_frame(sharp_input):
    stations, source = sharp_input
    source["frame"]["matrix"] = [[0, -1, 0], [1, 0, 0], [0, 0, 1]]
    source["frame"]["origin_mm"] = [13, 21, -3]
    station = stations["stations"][-1]
    chord = np.array([0, 1, 0])
    up = np.array([0, 0, 1])
    twist = 7
    angle = np.deg2rad(twist)
    unpitched_chord = np.cos(angle) * chord + np.sin(angle) * up
    unpitched_up = -np.sin(angle) * chord + np.cos(angle) * up
    pivot = 0.25
    station["leading_edge"] = (
        source["frame"]["origin_mm"] + (chord - unpitched_chord) * pivot * station["chord"]
    ).tolist()
    station["chord_direction"] = unpitched_chord.tolist()
    station["up_direction"] = (unpitched_up + 0.1 * unpitched_chord).tolist()
    station["twist"] = twist
    station["pivot"] = pivot
    # Omit arbitrary mirrored rows. Symmetry keeps the interpolated nose
    # of the handed-off section fixed at the original nose.
    points = station["profile"]
    indices = [0, *range(3, 100, 4), 100]
    station["profile"] = [points[i] for i in indices + [200 - i for i in indices[-2::-1]]]
    law, settings, _ = build._prepare(source, {"reach_mm": 20}, supported=True)
    seam = build._check_wing_seam(station, law, settings)
    assert seam["forward"]["passes"]
    assert seam["forward"]["max_error_mm"] < seam["forward"]["limit_mm"]


def test_dense_profile_passes_both_seam_directions(sharp_input):
    stations, source = sharp_input
    law, settings, _ = build._prepare(source, {"reach_mm": 20}, supported=True)
    u = np.linspace(0.0, 1.0, 1001)
    upper = law.evaluate(law.upper, u, 0.0)["P"]
    lower = law.evaluate(law.lower, u, 0.0)["P"]
    station = stations["stations"][-1]
    station["profile"] = np.vstack((upper[::-1], lower[1:]))[:, [0, 2]].tolist()
    seam = build._check_wing_seam(station, law, settings)
    assert seam["passes"]
    assert seam["forward"]["passes"]
    assert seam["reverse"]["interior"]["passes"]
    assert seam["reverse"]["end_spans"]["passes"]


@pytest.mark.slow  # Run the complete measured-parent curve builder and checker.
def test_measured_sparse_seam_flags_drawn_contour(sharp_input, tmp_path):
    stations, source = sharp_input
    source["guide_parameter"] = "measured"
    station = stations["stations"][-1]
    station["profile"] = station["profile"][::25]
    files = build.build_tip("tip", stations, source, {"reach_mm": 20}, work_dir=tmp_path)
    report = json.loads(files["tip-report.json"])
    seam = report["wing_seam"]
    assert seam["forward"]["passes"]
    assert seam["forward"]["max_error_mm"] < 1e-6
    assert not seam["reverse"]["passes"]
    assert not seam["passes"]
    assert seam["reverse"]["worst"]["value_mm"] == pytest.approx(0.98934, abs=0.001)
    peak = seam["reverse"]["worst"]
    assert 0 < peak["law_u"] < 1
    assert 1 <= peak["from_row"] < peak["to_row"] <= len(station["profile"])
    assert seam["reverse"]["interior"]["limit_mm"] == 1e-4
    assert "drawn_sections" in report["flags"]
