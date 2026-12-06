
"""Written Boundary inputs and offline curve gates."""

import json
import math

import numpy as np
import pytest

from airfoil_converter.tip.check import (
    _PartFrame, _wing_reference, check_curves, last_station_gate, read_curve,
)
from airfoil_converter.writer import format_points


class _PlanarCap:
    """Concentric profiles with straight radial guides and a common pole."""

    upper, lower = 0, 1
    te_vertical = False
    sharp_trailing_edge = True
    reach = 1.0
    tip_point = np.zeros(3)
    span = np.array([0.0, 0.0, 1.0])
    chord = np.array([-1.0, 0.0, 0.0])
    up = np.array([0.0, 1.0, 0.0])

    def evaluate(self, side, u, span):
        angle = np.asarray(u) * math.pi
        radial = 4.0 * np.sqrt(1.0 - np.asarray(span))
        x = radial * np.cos(angle)
        y = radial * np.sin(angle) * (1 if side == self.upper else -1)
        return {"P": np.stack((x, y, np.zeros_like(x)), axis=-1)}


def _write(path, points):
    path.write_bytes(format_points(points).encode("ascii"))


@pytest.fixture
def radial_bundle(tmp_path):
    law = _PlanarCap()
    stem = "example"
    specs = {
        f"{stem}_le": ("wing_le", law.upper, 0.0, 0.0),
        f"{stem}_upper_45": ("wing_surface", law.upper, 0.25, 0.25),
        f"{stem}_upper_50": ("wing_surface", law.upper, 0.50, 0.50),
        f"{stem}_lower_50": ("wing_surface", law.lower, 0.50, 0.50),
        f"{stem}_lower_75": ("wing_surface", law.lower, 0.75, 0.75),
        f"{stem}_te": ("wing_te", law.upper, 1.0, 1.0),
    }
    pairs = [
        {"first": f"{stem}_upper_45", "second": f"{stem}_lower_75", "gated": True},
        {"first": f"{stem}_upper_50", "second": f"{stem}_lower_50", "gated": True},
    ]
    wing_s = [0.0]
    cap_s = law.reach * (1.0 - np.array([0.8, 0.5]) ** 2)
    u = np.linspace(0.0, 1.0, 129)
    # Match the guide coordinates to the written section rows, including
    # replacing sin(pi)'s round-off with the exact trailing-edge coordinate.
    for number, s in enumerate([*wing_s, *cap_s], start=1):
        upper = law.evaluate(law.upper, u, s)["P"]
        lower = law.evaluate(law.lower, u, s)["P"]
        points = np.vstack((upper[::-1], lower[1:]))
        points[-1] = points[0]
        points[0, 1] = points[-1, 1] = 0.0
        _write(tmp_path / f"{stem}_s{number:02d}.sldcrv", points)
        if number == 1:
            wing_points = points
    approach_w = [1.0 / 3.0, 1.0 / 6.0, 1.0 / 12.0, 1.0 / 24.0, 1.0 / 48.0,
                  1.0 / 96.0, 1.0 / 192.0]
    spans = np.r_[wing_s, cap_s, 1.0 - np.square(approach_w)]
    for name, (role, side, _, parameter) in specs.items():
        points = law.evaluate(side, parameter, spans)["P"]
        if role == "wing_te":
            points[:, 1] = 0.0
        _write(tmp_path / f"{name}.sldcrv", np.vstack((points, law.tip_point)))
    tip_row = format_points([law.tip_point]).removesuffix("\r\n")
    (tmp_path / "tip-point.json").write_text(json.dumps(
        {"name": "tip_point", "row": tip_row, "xyz_mm": law.tip_point.tolist()}
    ))
    # The raw TE → nose → TE profile runs opposite the synthetic law's x axis.
    stations = [{"leading_edge": [4, 0, 0], "chord_direction": [-1, 0, 0],
                 "up_direction": [0, 1, 0], "chord": 8,
                 "profile": (wing_points[:, :2] * [-1, 1]).tolist()}]

    def inspect(**options):
        return check_curves(
            tmp_path, law, stations, wing_s, cap_s, stem=stem, guide_specs=specs,
            tangent_pairs=pairs, guide_parameter_mode="chord_cosine", resolve_guide_parameter=None,
            end_move_mm=5e-4, sections_start_at_trailing_edge=True, **options
        )

    return tmp_path, inspect


def test_written_bundle_checks_real_rows(radial_bundle):
    _, inspect = radial_bundle
    result = inspect()
    assert result["passes"], {key: gate for key, gate in result["gates"].items() if not gate["passes"]}
    gates = result["gates"]
    assert gates["counts"]["counts"] == {
        "sections": 3, "trailing_edge_lines": 0, "joins": 0, "guides": 6, "curve_files": 9,
    }
    assert gates["cross_tip_pairs"]["worst"]["angle_deg"] < 1e-5
    assert gates["guide_end_tangent"]["worst"]["value"] < 1e-5
    assert gates["last_approach_move"]["worst"]["value"] < 1e-9
    assert "nose_guard_bypassed" in result["flags"]


@pytest.mark.parametrize("change,gate", [
    ("duplicate", "successive_steps"),
    ("miss_section", "guide_section_rows"),
    ("miss_tip", "guide_tip_rows"),
    ("turn", "guide_end_tangent"),
    ("move", "last_approach_move"),
])
def test_refuses_mutations_of_the_written_guide(radial_bundle, change, gate):
    folder, inspect = radial_bundle
    path = folder / "example_upper_50.sldcrv"
    if change == "duplicate":
        rows = path.read_bytes().splitlines(keepends=True)
        path.write_bytes(b"".join([*rows[:-1], rows[-2], rows[-1]]))
    else:
        points, _ = read_curve(path)
        if change == "miss_section":
            points[1, 0] += 0.001
        elif change == "miss_tip":
            points[-1, 0] += 0.001
        elif change == "turn":
            points[-2, 0] += 0.0001
        elif change == "move":
            points[-2, 1] += 0.0006
        _write(path, points)
    result = inspect()
    assert not result["passes"]
    assert not result["gates"][gate]["passes"]


def test_pair_refusal_with_both_individual_tangents_inside_bar(radial_bundle):
    folder, inspect = radial_bundle
    for name in ("example_upper_50", "example_lower_50"):
        path = folder / f"{name}.sldcrv"
        points, _ = read_curve(path)
        points[-2, 0] += 1.2e-6
        _write(path, points)
    result = inspect()
    assert not result["passes"]
    assert result["gates"]["guide_end_tangent"]["passes"]
    assert not result["gates"]["cross_tip_pairs"]["passes"]


def test_raised_allowance_applies_only_to_blunt_corners():
    specs = {
        "example_le": ("wing_le", 0, 0, 0),
        "example_te_upper": ("wing_te_upper", 0, 1, 1),
        "example_te_lower": ("wing_te_lower", 1, 1, 1),
    }
    measurements = [
        {"guide": name, "last_station": {"guide": name, "value": value}}
        for name, value in zip(specs, [4e-7, 4.75354003e-6, 4.75355695e-6])
    ]
    assert not last_station_gate(measurements, specs, 1e-6)["passes"]
    raised = last_station_gate(measurements, specs, 5e-6)
    assert raised["passes"]
    assert [row["guide"] for row in raised["allowances"]] == ["example_te_upper", "example_te_lower"]
    measurements[0]["last_station"]["value"] = 2e-6
    assert not last_station_gate(measurements, specs, 5e-6)["passes"]


def test_rejects_allowance_above_designers_limit(radial_bundle):
    _, inspect = radial_bundle
    with pytest.raises(ValueError, match="0.000005 mm"):
        inspect(last_station_limit_mm=5.001e-6)




def test_reports_a_missing_curve_file(radial_bundle):
    folder, inspect = radial_bundle
    (folder / "example_upper_50.sldcrv").unlink()
    result = inspect()
    assert not result["passes"]
    assert result["gates"]["counts"]["issues"] == [
        {"field": "curve files", "missing": ["example_upper_50.sldcrv"], "unexpected": []},
    ]


def test_reports_a_malformed_tip_point(radial_bundle):
    folder, inspect = radial_bundle
    (folder / "tip-point.json").write_text("{}")
    result = inspect()
    assert not result["passes"]
    assert not result["gates"]["guide_tip_rows"]["passes"]

@pytest.mark.parametrize("variant", ["duplicate_nose", "closed_blunt"])
def test_reference_uses_the_converter_canonical_outline(variant):
    profile = [(1, 0.025), (0.8, 0.045), (0.45, 0.10), (0.18, 0.08), (0, 0),
               (0.18, -0.08), (0.45, -0.10), (0.8, -0.045), (1, -0.025)]
    station = {"leading_edge": [0, 0, 0], "chord_direction": [1, 0, 0],
               "up_direction": [0, 1, 0], "chord": 8, "profile": profile}
    law, frame = _PlanarCap(), _PartFrame(None)
    reference, *_ = _wing_reference(station, False, law, frame, False)
    if variant == "duplicate_nose":
        supplied = profile[:5] + [profile[4]] + profile[5:]
    else:
        supplied = profile + [profile[0]]
    actual, *_ = _wing_reference({**station, "profile": supplied}, False, law, frame, False)
    assert np.array_equal(actual, reference)
    assert not np.array_equal(actual[0], actual[-1])


def test_three_row_wing_section_is_a_reported_refusal(radial_bundle):
    folder, inspect = radial_bundle
    path = folder / "example_s01.sldcrv"
    points, _ = read_curve(path)
    _write(path, points[[0, len(points) // 2, -1]])
    result = inspect()
    assert not result["passes"]
    assert result["gates"]["counts"]["issues"] == [
        {"curve": "example_s01", "file_rows": 3, "minimum_rows": 4},
    ]
