"""Extend Converter guides to the morph cap's common tip point."""

from __future__ import annotations

import math
from typing import Callable

import numpy as np
from scipy.interpolate import CubicSpline

from .. import writer
from .law import MorphLaw

LAST_STATION_LIMIT_MM = 1e-6


def to_part(law, points) -> np.ndarray:
    frame = law.source.frame
    return np.asarray(points, float) @ np.asarray(frame["matrix"]).T + np.asarray(frame["origin_mm"])


def to_direction(law, vector) -> np.ndarray:
    return np.asarray(vector, float) @ np.asarray(law.source.frame["matrix"]).T


def from_part(law, points) -> np.ndarray:
    frame = law.source.frame
    offset = np.asarray(points, float) - np.asarray(frame["origin_mm"])
    return np.linalg.solve(frame["matrix"], offset.T).T


def last_station_limit_mm(settings, name, sharp, *, stem="tip"):
    """The relaxed last-row tolerance applies only to the blunt trailing-edge corners."""
    if not sharp and name in (f"{stem}_te_upper", f"{stem}_te_lower"):
        return settings.last_station_limit_mm
    return LAST_STATION_LIMIT_MM


def guide_targets(law, specs, pairs):
    targets = {name: to_direction(law, arrival_direction(law, skin, u))
               for name, (_, skin, _, u) in specs.items()}
    for pair in pairs:
        if pair["gated"]:
            targets[pair["second"]] = -targets[pair["first"]]
    return targets


def guide_approach(law: MorphLaw, skin: int, u: float, s_last: float,
                   last_step_mm: float = 0.012) -> np.ndarray:
    """Guide rows after the last profile and before the tip, in the law's world frame."""
    if not 0 <= s_last < law.reach or not math.isfinite(last_step_mm) or last_step_mm <= 0:
        raise ValueError("Approach needs a profile before the tip and a positive minimum last step")

    w_last = math.sqrt((law.reach - s_last) / law.reach)
    first_spans = law.reach * (1.0 - np.square([2.0 * w_last / 3.0, w_last / 3.0]))
    points = list(law.evaluate(skin, u, first_spans)["P"])
    tip = law.tip_point
    w = w_last / 6.0
    while (s := law.reach * (1.0 - w * w)) < law.reach:
        point = law.evaluate(skin, u, [s])["P"][0]
        if np.linalg.norm(point - tip) < last_step_mm:
            break
        points.append(point)
        w /= 2.0
    return np.asarray(points)


def arrival_direction(law: MorphLaw, skin: int, u: float) -> np.ndarray:
    """Unit vector toward the tip from 1e-7 mm inboard, projected onto the tip tangent plane."""
    toward_tip = law.tip_point - law.evaluate(skin, u, [law.reach - 1e-7])["P"][0]
    tangent = toward_tip - (toward_tip @ law.span) * law.span
    return tangent / np.linalg.norm(tangent)


def end_correction(points: np.ndarray, span: np.ndarray, target: np.ndarray, max_move_mm: float = 2e-4
                   ) -> tuple[np.ndarray, float, float, float, float]:
    """Return the corrected penultimate point, signed moves (mm), and before/after angles (deg).

    The moves are along span and span cross target, respectively. Fit a natural cubic to all
    rows using their chord lengths, including the root and the tip. Leave the input untouched.
    """
    from scipy.interpolate import CubicSpline
    from scipy.optimize import brentq

    if not math.isfinite(max_move_mm) or max_move_mm < 0:
        raise ValueError("max_move_mm must be finite and nonnegative")
    corrected = np.array(points, dtype=float, copy=True)
    base = corrected[-2].copy()
    tip_step = corrected[-1] - base
    span_gap = float(tip_step @ span)
    half_step = float(np.linalg.norm(tip_step) / 2.0)
    across = np.cross(span, target)
    across /= np.linalg.norm(across)

    def tangent(span_move: float, across_move: float) -> np.ndarray:
        corrected[-2] = base + span_move * span + across_move * across
        t = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(corrected, axis=0), axis=1))]
        velocity = CubicSpline(t, corrected, bc_type="natural")(t[-1], 1)
        return velocity / np.linalg.norm(velocity)

    def angle(direction: np.ndarray) -> float:
        return math.degrees(math.atan2(np.linalg.norm(np.cross(direction, target)), direction @ target))

    def root(component: Callable[[float], float], lo: float, hi: float, name: str) -> float:
        if lo > hi:
            raise ValueError(f"The {name} end correction root is not bracketed")
        at_lo, at_hi = component(lo), component(hi)
        if not math.isfinite(at_lo) or not math.isfinite(at_hi):
            raise ValueError(f"The {name} end correction has a non-finite bracket residual")
        if at_lo == 0.0:
            return lo
        if at_hi == 0.0:
            return hi
        if (at_lo > 0.0) == (at_hi > 0.0):
            raise ValueError(f"The {name} end correction root is not bracketed")
        return brentq(component, lo, hi, xtol=1e-15)

    before = angle(tangent(0.0, 0.0))
    across_move = 0.0
    for _ in range(8):
        span_move = root(lambda move: float(tangent(move, across_move) @ span),
                         0.0, span_gap, "span")
        across_move = root(lambda move: float(tangent(span_move, move) @ across),
                           -half_step, half_step, "in-plane")
        direction = tangent(span_move, across_move)
        if abs(direction @ span) < 1e-11 and abs(direction @ across) < 1e-11:
            break
    else:
        raise ValueError("The end correction did not settle in 8 sweeps")
    movement = math.hypot(span_move, across_move)
    if movement > max_move_mm:
        limit = "2e-4" if max_move_mm == 2e-4 else f"{max_move_mm:.6g}"
        raise ValueError(f"The end correction move is {movement:.6g} mm, above {limit} mm")
    if direction @ target <= 0.0:
        raise ValueError("The corrected end tangent points away from its target direction")
    return corrected[-2], span_move, across_move, before, angle(direction)


def xyz(row):
    return [float(field.removesuffix("mm")) for field in row.split("\t")]


def end_tangent(points):
    steps = np.linalg.norm(np.diff(points, axis=0), axis=1)
    chord_length = np.r_[0.0, np.cumsum(steps)]
    end_velocity = CubicSpline(chord_length, points, bc_type="natural")(chord_length[-1], 1)
    return end_velocity / np.linalg.norm(end_velocity)


def extend_guide(name, raw, law, skin, fraction, u, s_last, target, tip_row, section_count, *, settings, stem="tip"):
    """Return extended curve bytes and measurements while preserving the raw prefix."""
    ending = writer.LINE_ENDING
    rows = raw.decode("ascii").split(ending)
    if len(rows) != section_count + 1 or rows[-1] != "":
        raise ValueError(f"{name}: expected {section_count} CRLF-terminated Converter rows")
    rows.pop()

    approach = to_part(law, guide_approach(law, skin, u, s_last))
    approach_rows = writer.format_points(approach).splitlines()
    start = to_part(law, law.evaluate(skin, u, [s_last])["P"][0])
    seam_gap = float(np.linalg.norm(start - xyz(rows[-1])))
    limit = last_station_limit_mm(settings, name, law.sharp_trailing_edge, stem=stem)
    if seam_gap > limit:
        raise ValueError(f"{name}: last section row misses cap guide by {seam_gap:.9g} mm (limit {limit:.6g} mm)")

    points = np.array([xyz(row) for row in [*rows, *approach_rows, tip_row]])
    if np.any(np.all(np.diff(points, axis=0) == 0.0, axis=1)):
        raise ValueError(f"{name}: Successive guide rows coincide before end correction (0 mm)")
    original_approach_end = points[-2].copy()
    tangent_before = end_tangent(points)
    try:
        corrected, span_move, plane_move, before_deg, after_deg = end_correction(
            points, to_direction(law, law.span), target, max_move_mm=settings.end_move_mm
        )
    except ValueError as error:
        raise ValueError(f"{name}: {error}") from error

    corrected_row = writer.format_points([corrected]).removesuffix(ending)
    suffix = [*approach_rows[:-1], corrected_row, tip_row]
    written = raw + (ending.join(suffix) + ending).encode("ascii")
    points[-2] = xyz(corrected_row)
    steps = np.linalg.norm(np.diff(points, axis=0), axis=1)
    tangent = end_tangent(points)
    report = dict(
        fraction=fraction,
        u=u,
        last_section_gap_mm=seam_gap,
        approach_before_mm=approach.tolist(),
        target=target.tolist(),
        converter_rows_preserved=True,
        tangent_before=tangent_before.tolist(),
        tangent_after=tangent.tolist(),
        angle_before_deg=before_deg,
        angle_after_before_rounding_deg=after_deg,
        angle_after_deg=math.degrees(math.atan2(np.linalg.norm(np.cross(tangent, target)), tangent @ target)),
        approach_after_mm=points[section_count:-1].tolist(),
        steps_mm=steps.tolist(),
        minimum_step_mm=float(steps.min()),
        span_move_mm=span_move,
        in_plane_move_mm=plane_move,
        move_mm=math.hypot(span_move, plane_move),
        written_move_mm=float(np.linalg.norm(points[-2] - original_approach_end)),
    )
    return written, report
