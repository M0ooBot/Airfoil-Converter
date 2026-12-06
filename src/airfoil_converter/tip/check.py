"""Check the curve files written for a single Boundary.

The measurement algorithms and bars are from Wing Builder 190794a
runs/single-loft-sweep/check_curves.py and src/planeopt/converter_tip.py.
"""

from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from ..profile import LawStation, _locate, _place
from ..writer import format_points
from .layout import distance_to_polyline_spline
from .law import MorphLaw

LAST_STATION_LIMIT_MM = 1e-6
MAX_LAST_STATION_LIMIT_MM = 5e-6
CAP_SECTION_REFERENCE = 1921
PARENT_PROFILE_NODES = 481
WINGLET_PROFILE_NODES = 241
WING_DRAWN_LIMIT_MM = 1e-4
_ROW = re.compile(rb"-?\d+\.\d{10}mm(?:\t-?\d+\.\d{10}mm){2}")


class _PartFrame:
    def __init__(self, frame):
        self.study_parent = frame is not None and "parent_axes_in_part" in frame
        self.winglet = frame is not None and "wing_builder_axes_in_part" in frame
        self.matrix = np.eye(3) if frame is None else np.asarray(frame["matrix"], float)
        self.origin = np.zeros(3) if frame is None else np.asarray(frame["origin_mm"], float)

    def points(self, values):
        return np.asarray(values, float) @ self.matrix.T + self.origin

    def direction(self, values):
        return np.asarray(values, float) @ self.matrix.T

    def native_points(self, values):
        return np.linalg.solve(self.matrix, (values - self.origin).T).T


def read_curve(path):
    raw = path.read_bytes()
    rows = raw.removesuffix(b"\r\n").split(b"\r\n")
    if not raw.endswith(b"\r\n") or len(rows) < 2:
        raise ValueError(f"{path.name}: expected at least two CRLF-terminated rows")
    for number, row in enumerate(rows, start=1):
        if not _ROW.fullmatch(row):
            raise ValueError(f"{path.name}: invalid XYZ row {number}: {row!r}")
    points = np.array([[float(field[:-2]) for field in row.split(b"\t")] for row in rows])
    if not np.isfinite(points).all():
        raise ValueError(f"{path.name}: non-finite XYZ coordinate")
    return points, rows


def _read_inputs(folder, stem, guide_specs, wing_count, section_count, sharp, curve_records):
    """Confirm the expected curve set, then parse the actual written rows."""
    sections = [f"{stem}_s{number:02d}" for number in range(1, section_count + 1)]
    wing_sections = set(sections[:wing_count])
    lines = [] if sharp else [name + "_te" for name in sections]
    roles = dict.fromkeys(sections, "section") | dict.fromkeys(lines, "section_te")
    roles.update({name: spec[0] for name, spec in guide_specs.items()})
    expected_files = {name + ".sldcrv" for name in roles}
    files = {path.name for path in folder.glob("*.sldcrv")}
    counts = {"sections": len(sections), "trailing_edge_lines": len(lines), "joins": len(lines),
              "guides": len(guide_specs), "curve_files": len(files)}
    issues = []
    if files != expected_files:
        issues.append({"field": "curve files", "missing": sorted(expected_files - files),
                       "unexpected": sorted(files - expected_files)})
    records = {} if curve_records is None else {curve.feature: curve for curve in curve_records}
    if curve_records is not None and (len(records) != len(curve_records) or records.keys() != roles.keys()):
        issues.append({"field": "curve records", "duplicates": len(curve_records) - len(records),
                       "missing": sorted(roles.keys() - records.keys()),
                       "unexpected": sorted(records.keys() - roles.keys())})
    curves = {}
    if not issues:
        for name, role in roles.items():
            filename = name + ".sldcrv"
            try:
                points, rows = read_curve(folder / filename)
            except ValueError as exc:
                issues.append({"curve": name, "error": str(exc)})
                continue
            if name in records:
                record = records[name]
                if record.filename != filename or record.role != role:
                    issues.append({"curve": name, "file": record.filename, "role": record.role})
                if len(rows) != len(record.points):
                    issues.append({"curve": name, "file_rows": len(rows), "plan_rows": len(record.points)})
            if role == "section":
                # The wing's interior-span metric excludes both end spans.
                minimum_rows = 4 if name in wing_sections else 3
                if len(rows) < minimum_rows:
                    issues.append({"curve": name, "file_rows": len(rows), "minimum_rows": minimum_rows})
            if role == "section_te" and len(rows) != 2:
                issues.append({"curve": name, "file_rows": len(rows), "expected_rows": 2})
            curves[name] = points, rows
    return sections, curves, {"passes": not issues, "counts": counts, "issues": issues}


def _record_worst(rows, field, limit, *, minimum=False, units="mm"):
    key = f"min_{units}" if minimum else f"max_{units}"
    find = min if minimum else max
    worst = find((row[field] for row in rows), key=lambda row: row["value"])
    return {
        key: limit,
        "worst": worst,
        "passes": worst["value"] >= limit if minimum else worst["value"] <= limit,
    }


def last_station_gate(guides, guide_specs, limit):
    ordinary, allowances = [], []
    for row in guides:
        role = guide_specs[row["guide"]][0]
        if limit == LAST_STATION_LIMIT_MM or role not in ("wing_te_upper", "wing_te_lower"):
            ordinary.append(row)
        else:
            measurement = row["last_station"]
            allowances.append({**measurement, "max_mm": limit, "passes": measurement["value"] <= limit})
    # Preserve the ordinary gate record and report each excepted corner with its own limit.
    gate = _record_worst(ordinary, "last_station", LAST_STATION_LIMIT_MM)
    if allowances:
        gate["allowances"] = allowances
        gate["passes"] = gate["passes"] and all(row["passes"] for row in allowances)
    return gate


def _place_wing_profile(raw_station, nose_guard_bypassed):
    """Place the unthinned profile from the law station in the part frame."""
    station = LawStation.from_dict(raw_station)
    if station.profile is None:
        raise ValueError("A tip build needs an explicit profile on every wing station.")
    canonical, _, (ox, oy), (ux, uy), true_chord = _locate(
        station.profile, sections_start_at_trailing_edge=nose_guard_bypassed
    )
    outline = [((x - ox) * ux + (y - oy) * uy, (y - oy) * ux - (x - ox) * uy)
               for x, y in canonical.points]
    placed = _place(outline, station.chord / true_chord, station.chord, station.leading_edge,
                    station.chord_direction, station.up_direction, station.twist, station.pivot)
    return placed, ux, uy


def _wing_reference(raw_station, parent, law, frame, nose_guard_bypassed):
    placed, ux, uy = _place_wing_profile(raw_station, nose_guard_bypassed)
    points = np.asarray(placed.points)
    normal = np.asarray(placed.normal)
    normal /= np.linalg.norm(normal)
    up = uy * np.asarray(placed.u) + ux * np.asarray(placed.v)
    nose = np.asarray(placed.origin)
    grid = PARENT_PROFILE_NODES
    if parent and frame.study_parent and len(points) == 2 * grid - 1:
        # Study parents hand off upper TE -> native nose -> lower TE on their
        # 481-node cosine grid. The lower nose was omitted in that handoff.
        native_u = (1.0 - np.cos(np.linspace(0.0, math.pi, grid))) / 2.0
        reference_u = np.linspace(0.0, 1.0, CAP_SECTION_REFERENCE)
        upper = CubicSpline(native_u, points[grid - 1::-1])(reference_u)
        lower = CubicSpline(native_u[1:], points[grid:])(reference_u)
        nose = 0.5 * (upper[0] + lower[0])
        points = np.vstack((upper[::-1], lower[1:]))
        normal, up = frame.direction(law.span), frame.direction(law.up)
    elif not parent and frame.winglet and len(points) == 2 * WINGLET_PROFILE_NODES - 1:
        # Wing Builder winglet profiles omit the duplicated lower nose.
        nose = points[len(points) // 2]
    return points, normal, nose, up


def cap_section_reference(law, span, frame):
    # Eight times finer than the original source grid, independent of the ladder rung.
    u = np.linspace(0.0, 1.0, CAP_SECTION_REFERENCE)
    upper = law.evaluate(law.upper, u, span)["P"]
    lower = law.evaluate(law.lower, u, span)["P"]
    return frame.points(np.vstack((upper[::-1], lower[1:])))


def _section_measurement(span, law, number, name, curve, line, wing, parent, frame):
    points, rows = curve
    line_points, line_rows = line if line is not None else (np.empty((0, 3)), [])
    is_cap = wing is None
    if is_cap:
        reference = cap_section_reference(law, span, frame)
        normal = frame.direction(law.span)
    else:
        reference, normal, _, _ = wing
    samples_per_span = 8 if is_cap or parent else 64
    bar = 5e-4 if is_cap else WING_DRAWN_LIMIT_MM
    locations = {"section": name, "station": number, "s_mm": float(span),
                 "region": "cap" if is_cap else "wing_and_winglet"}
    if is_cap:
        locations["d_mm"] = float(law.reach - span)

    written_distances = distance_to_polyline_spline(points[1:-1], reference, samples_per_span)
    worst_point = int(written_distances.argmax())
    # S0 samples fifteen times per written span and projects onto the natural reference spline.
    sampled = np.asarray(drawn_samples(points))
    drawn_distances = distance_to_polyline_spline(
        sampled.reshape(-1, 3), reference, samples_per_span
    ).reshape(sampled.shape[:2])
    corner_moves = np.linalg.norm(points[[0, -1]] - reference[[0, -1]], axis=1)
    spans = drawn_distances if is_cap else drawn_distances[1:-1]
    worst_span, worst_sample = np.unravel_index(spans.argmax(), spans.shape)
    drawn_value = float(spans[worst_span, worst_sample])
    span_index = int(worst_span) + (0 if is_cap else 1)
    end_spans = drawn_distances[[0, -1]].max(axis=1)
    # S0 allows the moved corners on the wing and winglet. The cap uses its firm bar on all spans.
    end_bar = bar + (0.0 if is_cap else float(corner_moves.max()))
    plane_offsets = np.abs((np.vstack((points, line_points)) - reference[0]) @ normal)
    off_plane_row = int(plane_offsets.argmax())
    off_plane_name = name if off_plane_row < len(rows) else name + "_te"
    off_plane_number = off_plane_row + 1 if off_plane_row < len(rows) else off_plane_row - len(rows) + 1
    record = {
        **locations,
        "rows": len(rows),
        "written": {**locations, "row": worst_point + 2, "value": float(written_distances[worst_point])},
        "drawn": {**locations, "from_row": span_index + 1, "to_row": span_index + 2,
                  "span_fraction": (int(worst_sample) + 1) / 16, "value": drawn_value},
        "te_corner_moves_mm": corner_moves.tolist(),
        "drawn_end_spans_mm": end_spans.tolist(),
        "drawn_end_spans_bar_mm": end_bar,
        "drawn_end_spans_pass": bool(end_spans.max() <= end_bar),
        "planarity": {**locations, "curve": off_plane_name, "row": off_plane_number,
                      "value": float(plane_offsets[off_plane_row])},
    }
    if line is not None:
        record.update(
            te_width={**locations, "value": float(np.linalg.norm(line_points[1] - line_points[0]))},
            te_closes_section=line_rows == [rows[-1], rows[0]],
        )
    else:
        record["closed_section"] = rows[-1] == rows[0]
        if law.te_vertical:
            spline = _curve_spline(points)
            angle = _angle(spline(0.0, 1), spline(spline.x[-1], 1))
            # A vertical round trailing edge is tangent-continuous in the law.
            record["te_turn"] = {**locations, "value": angle, "drawn_deg": angle, "law_deg": 0.0}
    return record


def _guide_point(law, skin, u, span, frame):
    return frame.points(law.evaluate(skin, u, span)["P"])


def _approach_spans(law, skin, u, s_last, tip, frame):
    w_last = math.sqrt((law.reach - s_last) / law.reach)
    w_values = [2.0 * w_last / 3.0, w_last / 3.0]
    while True:
        w = w_values[-1] / 2.0
        span = law.reach * (1.0 - w * w)
        if span >= law.reach or np.linalg.norm(_guide_point(law, skin, u, span, frame) - tip) < 0.012:
            break
        w_values.append(w)
    return law.reach * (1.0 - np.square(w_values))


def _angle(a, b):
    return math.degrees(math.atan2(np.linalg.norm(np.cross(a, b)), a @ b))


def _deviation(law, skin, u, locations, bounds, points, frame):
    start, end = bounds[:-1], bounds[1:]
    samples = (start[:, None] + (end - start)[:, None] * np.array([0.25, 0.5, 0.75])).ravel()
    distances = distance_to_polyline_spline(_guide_point(law, skin, u, samples, frame), points)
    index = int(distances.argmax())
    return {**locations, "value": float(distances[index]), "s_mm": float(samples[index]),
            "d_mm": float(law.reach - samples[index]), "from_s_mm": float(start[index // 3]),
            "to_s_mm": float(end[index // 3])}


def _curve_spline(points):
    knots = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))]
    return CubicSpline(knots, points, bc_type="natural")


def _guide_measurement(name, spec, law, cap_s, points, target, tip, section_count, parent, frame):
    _, skin, fraction, u = spec
    locations = {"guide": name, "fraction": fraction, "u": u}
    s_last = cap_s[-1]
    approach_s = _approach_spans(law, skin, u, s_last, tip, frame)
    expected_rows = section_count + len(approach_s) + 1
    if len(points) != expected_rows:
        raise ValueError(f"{name}: {len(points)} rows, expected {expected_rows} for the law approach")
    original = _guide_point(law, skin, u, approach_s, frame)
    change = points[-2] - original[-1]
    span_direction = frame.direction(law.span)
    across = np.cross(span_direction, target)
    across /= np.linalg.norm(across)
    spline = _curve_spline(points)
    tangent = spline(spline.x[-1], 1)
    tangent /= np.linalg.norm(tangent)
    # All rows define the drawn guide, including the wing and the end correction.
    return {
        **locations,
        "rows": len(points),
        "approach_rows": len(approach_s),
        "approach_s_mm": approach_s.tolist(),
        "last_station": {**locations, "row": section_count, "s_mm": float(s_last),
                         "d_mm": float(law.reach - s_last),
                         "value": float(np.linalg.norm(points[section_count - 1]
                                                      - _guide_point(law, skin, u, s_last, frame)))},
        **({} if parent else {
            "drawn_cap": _deviation(law, skin, u, locations, np.r_[0.0, cap_s], points, frame),
            "drawn_gap": _deviation(law, skin, u, locations, np.r_[s_last, approach_s, law.reach], points, frame),
        }),
        "tangent": tangent.tolist(),
        "target": target.tolist(),
        "end_angle": {**locations, "value": _angle(tangent, target)},
        "move": {**locations, "row": len(points) - 1, "s_mm": float(approach_s[-1]),
                 "d_mm": float(law.reach - approach_s[-1]), "value": float(np.linalg.norm(change)),
                 "span_mm": float(change @ span_direction), "in_plane_mm": float(change @ across),
                 "uncorrected_xyz_mm": original[-1].tolist(), "written_xyz_mm": points[-2].tolist()},
    }


def check_curves(folder, law, wing_stations, wing_s, cap_s, *, guide_specs, tangent_pairs,
                 guide_parameter_mode, resolve_guide_parameter, end_move_mm,
                 last_station_limit_mm=LAST_STATION_LIMIT_MM, sections_start_at_trailing_edge=False,
                 curves=None, frame=None, stem="tip"):
    """Read the bundle's written curves and tip point and report the offline gates.

    Wing stations are the raw profile/placement mappings, in the same order
    as wing_s. Optional curves are the final Converter Curve records.
    Station and row numbers in the report are one-based.
    """
    if not LAST_STATION_LIMIT_MM <= last_station_limit_mm <= MAX_LAST_STATION_LIMIT_MM:
        raise ValueError("The last-station limit must be between 0.000001 and 0.000005 mm.")
    if guide_parameter_mode not in ("chord_cosine", "measured"):
        raise ValueError(f"Unknown guide parameter mode {guide_parameter_mode!r}.")
    if not len(wing_s) or not len(cap_s) or len(wing_stations) != len(wing_s):
        raise ValueError("Provide matching wing stations and spans, and at least one cap span.")
    folder = Path(folder)
    frame = _PartFrame(frame)
    parent = guide_parameter_mode == "measured"
    sharp = law.sharp_trailing_edge
    wing_count = len(wing_s)
    section_count = wing_count + len(cap_s)
    report = {"passes": False, "gates": {}, "sections": [], "guides": []}
    gates = report["gates"]
    section_names, curves, gates["counts"] = _read_inputs(
        folder, stem, guide_specs, wing_count, section_count, sharp, curves
    )
    if not gates["counts"]["passes"]:
        return report

    tip = frame.points(law.tip_point)
    expected_tip_row = format_points([tip]).removesuffix("\r\n")
    expected_tip_xyz = [float(field[:-2]) for field in expected_tip_row.split("\t")]
    try:
        tip_doc = json.loads((folder / "tip-point.json").read_text(encoding="utf-8"))
        tip_row = tip_doc["row"].encode("ascii")
        tip_record_ok = (tip_doc["name"] == "tip_point" and tip_doc["row"] == expected_tip_row
                         and tip_doc["xyz_mm"] == expected_tip_xyz)
    except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
        gates["guide_tip_rows"] = {"passes": False, "error": str(exc), "expected": expected_tip_row}
        return report
    tip_misses = [
        {"guide": name, "row": len(curves[name][1]), "actual": curves[name][1][-1].decode("ascii")}
        for name in guide_specs if curves[name][1][-1] != tip_row
    ]
    gates["guide_tip_rows"] = {"passes": tip_record_ok and not tip_misses, "misses": tip_misses,
                               "tip_record_matches_law": tip_record_ok, "expected": expected_tip_row}
    section_rows = [set(curves[name][1]) for name in section_names]
    misses = []
    for name in guide_specs:
        rows = curves[name][1]
        for index, (section, candidates) in enumerate(zip(section_names, section_rows)):
            if (index >= len(rows) or rows[index] not in candidates
                    or (guide_specs[name][0] == "wing_te" and rows[index] != curves[section][1][0])):
                actual = rows[index].decode("ascii") if index < len(rows) else None
                misses.append({"guide": name, "section": section, "row": index + 1, "actual": actual})
    gates["guide_section_rows"] = {"passes": not misses, "misses": misses}

    steps = []
    for name, (points, _) in curves.items():
        distances = np.linalg.norm(np.diff(points, axis=0), axis=1)
        index = int(distances.argmin())
        steps.append({"value": float(distances[index]), "curve": name,
                      "from_row": index + 1, "to_row": index + 2})
    gates["successive_steps"] = _record_worst([{"step": step} for step in steps], "step", 0.01, minimum=True)
    gates["successive_steps"]["curves_below_minimum"] = [step for step in steps if step["value"] < 0.01]
    if not gates["successive_steps"]["passes"] or not all(
        gates[name]["passes"] for name in ("guide_tip_rows", "guide_section_rows")
    ):
        return report

    reference = [_wing_reference(station, parent, law, frame, sections_start_at_trailing_edge)
                 for station in wing_stations]
    report["wing_reference"] = "Handed-off wing station profiles before Converter thinning"
    if parent and frame.study_parent:
        report["wing_reference"] += "; 961-point study sections interpolated on their native cosine grid"
    for number, (name, span) in enumerate(zip(section_names, (*wing_s, *cap_s)), start=1):
        report["sections"].append(
            _section_measurement(span, law, number, name, curves[name], curves.get(name + "_te"),
                                 reference[number - 1] if number <= wing_count else None, parent, frame)
        )
    sections = report["sections"]
    gates["written_sections"] = _record_worst(sections, "written", 1e-5 if parent else 1e-6)
    wing_drawn = _record_worst(sections[:wing_count], "drawn", WING_DRAWN_LIMIT_MM)
    cap_drawn = _record_worst(sections[wing_count:], "drawn", 5e-4)
    bad_ends = [row["section"] for row in sections if not row["drawn_end_spans_pass"]]
    gates["drawn_sections"] = {"passes": wing_drawn["passes"] and cap_drawn["passes"] and not bad_ends,
                               "wing_and_winglet": wing_drawn, "cap": cap_drawn, "end_span_misses": bad_ends}
    gates["profile_planarity"] = _record_worst(sections, "planarity", 1e-9)
    if sharp:
        disconnected = [row["section"] for row in sections if not row["closed_section"]]
        if law.te_vertical:
            gates["round_te_turn"] = _record_worst(sections, "te_turn", 0.1, units="deg")
    else:
        gates["trailing_edge_width"] = _record_worst(sections, "te_width", 0.01, minimum=True)
        disconnected = [row["section"] for row in sections if not row["te_closes_section"]]
    gates["counts"]["disconnected_joins"] = disconnected
    gates["counts"]["passes"] = not disconnected

    pairs = [(pair["first"], pair["second"]) for pair in tangent_pairs if pair["gated"]]
    if parent:
        resolved = {}
        for name, (role, skin, fraction, u) in guide_specs.items():
            if role in ("wing_le", "wing_surface"):
                skin, u, _ = resolve_guide_parameter(
                    law, frame.native_points(curves[name][0][section_count - 1]), cap_s[-1],
                    skin=None if role == "wing_le" else skin
                )
            resolved[name] = role, skin, fraction, u
        guide_specs = resolved
    span_direction = frame.direction(law.span)
    targets = {}
    for name, (_, skin, _, u) in guide_specs.items():
        toward_tip = tip - _guide_point(law, skin, u, law.reach - 1e-7, frame)
        direction = toward_tip - (toward_tip @ span_direction) * span_direction
        targets[name] = direction / np.linalg.norm(direction)
    for upper, lower in pairs:
        targets[lower] = -targets[upper]

    approach_errors = []
    for name, spec in guide_specs.items():
        try:
            row = _guide_measurement(name, spec, law, cap_s, curves[name][0], targets[name], tip, section_count, parent, frame)
        except ValueError as exc:
            approach_errors.append({"guide": name, "error": str(exc)})
        else:
            report["guides"].append(row)
    if approach_errors:
        report["guide_measurement_errors"] = approach_errors
        return report
    guides = report["guides"]
    gates["last_station_on_law"] = last_station_gate(guides, guide_specs, last_station_limit_mm)
    if parent:
        report["guide_surface_sampling"] = _parent_guide_distances(
            law, cap_s, curves, guides, wing_count, frame
        )
    cap_deviation = _record_worst(guides, "drawn_cap", 1e-3)
    gap_deviation = _record_worst(guides, "drawn_gap", 1e-3)
    gates["drawn_guides"] = {"passes": cap_deviation["passes"] and gap_deviation["passes"],
                            "cap_profiles": cap_deviation, "last_gap": gap_deviation}
    gates["guide_end_tangent"] = _record_worst(guides, "end_angle", 0.01, units="deg")
    by_name = {row["guide"]: row for row in guides}
    angles = [
        {"upper": upper, "lower": lower,
         "angle_deg": _angle(np.asarray(by_name[upper]["tangent"]), -np.asarray(by_name[lower]["tangent"]))}
        for upper, lower in pairs
    ]
    worst_pair = max(angles, key=lambda row: row["angle_deg"])
    gates["cross_tip_pairs"] = {"passes": worst_pair["angle_deg"] <= 0.01,
                                "max_deg": 0.01, "worst": worst_pair, "pairs": angles}
    gates["last_approach_move"] = _record_worst(guides, "move", end_move_mm)
    leading = f"{stem}_le"
    trailing = [f"{stem}_te"] if sharp else [f"{stem}_te_upper", f"{stem}_te_lower"]
    report["leading_to_trailing_tip_angle_deg"] = {
        name: _angle(np.asarray(by_name[leading]["tangent"]), -np.asarray(by_name[name]["tangent"]))
        for name in trailing
    }
    report["law_leading_to_trailing_tip_angle_deg"] = {
        name: _angle(targets[leading], -targets[name]) for name in trailing
    }
    gates["leading_edge_side_changes"] = leading_edge_side_changes(
        law, reference, cap_s, curves[leading][0][:section_count], frame
    )
    upper = np.asarray(by_name[pairs[0][0]]["tangent"])
    angle = math.degrees(math.atan2(abs(upper @ frame.direction(law.up)),
                                   abs(upper @ frame.direction(law.chord))))
    gates["upper_tip_arrival_angle"] = {"passes": 44.0 <= angle <= 46.0, "angle_deg": angle,
                                        "target_deg": 45.0, "tolerance_deg": 1.0, "guide": pairs[0][0]}
    flag_names = {"drawn_sections", "drawn_guides", "leading_edge_side_changes",
                  "round_te_turn", "upper_tip_arrival_angle"} | ({"written_sections"} if parent else set())
    report["flags"] = [name for name, gate in gates.items() if name in flag_names and not gate["passes"]]
    report["flags"].extend(
        f"{row['guide']} last-section gap {row['value']:.14f} mm "
        f"(twisted-blunt allowance {row['max_mm']:.6f} mm)"
        for row in gates["last_station_on_law"].get("allowances", ())
    )
    if sections_start_at_trailing_edge:
        report["flags"].append("nose_guard_bypassed")
    report["passes"] = all(gate["passes"] for name, gate in gates.items() if name not in flag_names)
    return report


def _side_changes(offsets, threshold):
    signs = np.sign(offsets[np.abs(offsets) > threshold])
    return int(np.count_nonzero(np.diff(signs)))


def leading_edge_side_changes(law, reference, cap_s, guide_rows, frame):
    cap_noses = 0.5 * (law.evaluate(law.upper, 0.0, cap_s)["P"]
                        + law.evaluate(law.lower, 0.0, cap_s)["P"])
    up = frame.direction(law.up)
    wing_rows, cap_rows = np.split(guide_rows, [len(reference)])
    wing_offsets = np.array([float((row - nose) @ direction)
                             for row, (_, _, nose, direction) in zip(wing_rows, reference)])
    cap_offsets = (cap_rows - frame.points(cap_noses)) @ up
    threshold = 1e-4
    wing_changes = _side_changes(wing_offsets, threshold)
    cap_changes = _side_changes(cap_offsets, threshold)
    total = _side_changes(np.r_[wing_offsets, cap_offsets], threshold)
    return {"passes": total == 0, "changes": total, "wing_changes": wing_changes, "cap_changes": cap_changes,
            "seam_changes": total - wing_changes - cap_changes, "min_offset_mm": threshold,
            "wing_offsets_mm": wing_offsets.tolist(), "cap_offsets_mm": cap_offsets.tolist()}


def _surface_upper_bounds(law, points, seed_u):
    """Find a feasible witness per query with vectorized Gauss–Newton steps."""
    distances = np.linalg.norm(points - law.tip_point, axis=1)
    positions = np.broadcast_to(law.tip_point, points.shape).copy()
    parameters = np.tile([-1, np.nan, law.reach], (len(points), 1))
    plane_w = np.sqrt(np.clip(1.0 - (points - law.nose) @ law.span / law.reach, 1e-14, 1.0))
    for skin in (law.upper, law.lower):
        u, w = seed_u.copy(), plane_w.copy()
        for _ in range(5):
            spans = law.reach * (1.0 - w * w)
            jet = law.evaluate(skin, u, spans)
            residual = points - jet["P"]
            mismatch = np.linalg.norm(residual, axis=1)
            improved = mismatch < distances
            distances[improved] = mismatch[improved]
            positions[improved] = jet["P"][improved]
            parameters[improved] = np.column_stack([
                np.full(np.count_nonzero(improved), skin), u[improved], spans[improved],
            ])
            along_u = jet["Pu"]
            along_w = jet["Ps"] * (-2.0 * law.reach * w[:, None])
            uu = np.sum(along_u * along_u, axis=1)
            uw = np.sum(along_u * along_w, axis=1)
            ww = np.sum(along_w * along_w, axis=1)
            ru = np.sum(along_u * residual, axis=1)
            rw = np.sum(along_w * residual, axis=1)
            denominator = np.maximum(uu * ww - uw * uw, 1e-24)
            u = np.clip(u + np.clip((ww * ru - uw * rw) / denominator, -0.1, 0.1), 0.0, 1.0)
            w = np.clip(w + np.clip((uu * rw - uw * ru) / denominator, -0.1, 0.1), 1e-7, 1.0)
    return distances, positions, parameters


def _surface_group_maxima(law, points, seed_u, groups):
    """Refine each group's largest feasible bounds until the rest cannot win."""
    bounds, witnesses, parameters = _surface_upper_bounds(law, points, seed_u)
    if not np.isfinite(bounds).all():
        raise ValueError("A drawn guide sample has no finite surface distance bound")
    ranked = [indices[np.argsort(-bounds[indices], kind="stable")] for indices in groups]
    offset = np.zeros(len(groups), dtype=int)
    winners = np.full(len(groups), -1, dtype=int)
    maxima = np.full(len(groups), -np.inf)
    while True:
        batch = [(group, indices[i]) for group, (indices, i) in enumerate(zip(ranked, offset))
                 if i < len(indices) and bounds[indices[i]] > maxima[group]]
        if not batch:
            break
        indices = np.array([index for _, index in batch])
        d, xyz, u_s = surface_distance(law, points[indices], return_witness=True)
        if not np.isfinite(d).all():
            raise ValueError("The guide surface refinement returned a non-finite distance")
        for (group, index), distance, where, parameters_at_witness in zip(batch, d, xyz, u_s):
            offset[group] += 1
            if distance < bounds[index]:
                bounds[index] = distance
                witnesses[index] = where
                parameters[index] = parameters_at_witness
            if bounds[index] > maxima[group]:
                maxima[group] = bounds[index]
                winners[group] = index
    return [(index, maxima[group], witnesses[index], parameters[index], offset[group])
            for group, index in enumerate(winners)]


def _parent_guide_distances(law, cap_s, curves, guides, wing_count, frame):
    """Measure three drawn spline points in every cap and approach span."""
    point_groups, xy_groups, location_groups, seed_u = [], [], [], []
    fractions = (0.25, 0.5, 0.75)
    row_numbers = np.arange(wing_count, wing_count + len(cap_s))
    for guide in guides:
        points = curves[guide["guide"]][0]
        drawn = np.asarray(drawn_samples(points, per_span=4)[wing_count - 1:])
        gap_rows = np.arange(row_numbers[-1] + 1, row_numbers[-1] + 1 + len(drawn) - len(cap_s))
        for region, rows, spans in (("drawn_cap", row_numbers, drawn[:len(cap_s)]),
                                    ("drawn_gap", gap_rows, drawn[len(cap_s):])):
            if not len(rows):
                raise ValueError(f"{guide['guide']}: no written guide intervals for {region}")
            xy = spans.reshape(-1, 3)
            point_groups.append((guide, region, rows))
            xy_groups.append(xy)
            location_groups.extend((row, fraction) for row in rows for fraction in fractions)
            seed_u.extend([guide["u"]] * len(xy))
    counts = [len(xy) for xy in xy_groups]
    points = np.vstack(xy_groups)
    indices = np.split(np.arange(len(points)), np.cumsum(counts)[:-1])
    results = _surface_group_maxima(law, frame.native_points(points), np.asarray(seed_u), indices)
    coverage = {}
    for (guide, region, rows), (i, distance, projected, parameters, refined), count in zip(
        point_groups, results, counts
    ):
        row, fraction = location_groups[i]
        span = float((points[i] - frame.points(law.nose)) @ frame.direction(law.span))
        skin, u, s = parameters
        witness = {"xyz_mm": frame.points(projected).tolist(), "s_mm": float(s)}
        if skin >= 0:
            witness.update(skin="upper" if skin == law.upper else "lower", u=float(u))
        else:
            witness["skin"] = "tip"
        guide[region] = {
            "guide": guide["guide"], "fraction": guide["fraction"], "u": guide["u"], "value": float(distance),
            "s_mm": span, "d_mm": law.reach - span, "from_row": int(row), "to_row": int(row + 1),
            "span_fraction": fraction, "xyz_mm": points[i].tolist(), "surface_witness": witness,
        }
        coverage.setdefault(guide["guide"], {})[region] = {
            "spans_from_row": rows.tolist(), "samples": count, "scalar_refinements": int(refined),
        }
    return {
        "method": "Nearest point on either law skin or the tip, with feasible bounds pruning refinements",
        "sample_fractions_per_span": list(fractions), "by_guide": coverage, "sample_count": len(points),
    }


def drawn_samples(points, per_span: int = 16) -> list[np.ndarray]:
    """Points along the curve SolidWorks draws through `points` (natural cubic, chord-length
    parameter): per_span - 1 between each two written points, the midpoint among them."""
    from scipy.interpolate import CubicSpline

    points = np.asarray(points, float)
    t = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))])
    spline = CubicSpline(t, points, bc_type="natural")
    return [spline(np.linspace(a, b, per_span + 1)[1:-1]) for a, b in zip(t[:-1], t[1:])]


def surface_distance(law: MorphLaw, points: np.ndarray, *, return_witness: bool = False):
    """Approximate the distance in mm from each point to the cap's two skins and tip.

    Refine two seeds per skin: a sampled row in the point's station plane and a
    point from a grid over the whole skin. The grid clusters span samples near
    the pole in w = sqrt(1 - s / reach). Its search tree serves the whole batch.
    When requested, also return the winning world points and their (skin, u, s).
    A pole witness has skin -1 and u NaN.
    """
    from scipy.optimize import least_squares
    from scipy.spatial import cKDTree

    points = np.atleast_2d(np.asarray(points, float))
    distances = np.linalg.norm(points - law.tip_point, axis=1)
    reach = law.reach
    witnesses = np.broadcast_to(law.tip_point, points.shape).copy()
    parameters = np.tile([-1, np.nan, reach], (len(points), 1))
    if not np.any(distances):
        return (distances, witnesses, parameters) if return_witness else distances

    min_w = 1e-7  # The pole itself is already an exact distance candidate.
    bounds = ([0.0, min_w], [1.0, 1.0])
    station_w = np.sqrt(np.clip(1.0 - (points - law.nose) @ law.span / reach, min_w**2, 1.0))
    station_u = np.linspace(0.0, 1.0, 961)
    grid_w = np.unique(np.r_[np.linspace(min_w, 1.0, 65), np.geomspace(min_w, 0.1, 33)])
    grid_u, grid_w = (values.ravel() for values in np.meshgrid(np.linspace(0.0, 1.0, 65), grid_w))
    grid = np.column_stack([grid_u, grid_w])

    for skin in (law.upper, law.lower):
        grid_rows = law.evaluate(skin, grid_u, reach * (1.0 - grid_w * grid_w))["P"]
        grid_distance, grid_index = cKDTree(grid_rows).query(points)
        if return_witness:
            improved = grid_distance < distances
            nearest = grid_index[improved]
            witnesses[improved] = grid_rows[nearest]
            parameters[improved] = np.column_stack([
                np.full(len(nearest), skin), grid_u[nearest], reach * (1.0 - grid_w[nearest] ** 2),
            ])
        np.minimum(distances, grid_distance, out=distances)

        for i in np.flatnonzero(distances):
            point = points[i]
            w = station_w[i]
            station_span = reach * (1.0 - w * w)
            rows = law.evaluate(skin, station_u, np.full(len(station_u), station_span))["P"]
            row_distances = np.linalg.norm(rows - point, axis=1)
            closest = int(np.argmin(row_distances))
            station_seed = np.array([station_u[closest], w])
            if return_witness and row_distances[closest] < distances[i]:
                witnesses[i] = rows[closest]
                parameters[i] = [skin, station_seed[0], station_span]
            distances[i] = min(distances[i], row_distances[closest])

            def residual(parameters: np.ndarray) -> np.ndarray:
                u, w = parameters
                return law.evaluate(skin, u, [reach * (1.0 - w * w)])["P"][0] - point

            for seed in (station_seed, grid[grid_index[i]]):
                found = least_squares(residual, seed, bounds=bounds, ftol=1e-14, xtol=1e-14, gtol=1e-14,
                                      max_nfev=100)
                distance = np.linalg.norm(found.fun)
                if return_witness and distance < distances[i]:
                    u, w = found.x
                    witnesses[i] = point + found.fun
                    parameters[i] = [skin, u, reach * (1.0 - w * w)]
                distances[i] = min(distances[i], distance)
    return (distances, witnesses, parameters) if return_witness else distances
