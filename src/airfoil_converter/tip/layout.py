"""Cap sections and guide parameters from the archived single-loft sweep."""

from __future__ import annotations

import math
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from operator import index

import numpy as np

from ..profile import ProfileSplit
from ..wing import SURFACE_GUIDES, guide_tag
from .guides import LAST_STATION_LIMIT_MM, arrival_direction, from_part, to_direction, to_part
from .law import MorphLaw

RESOLUTION = 241
SAMPLE_LADDER = (241, 481, 961, 1921, 3841)
PARENT_SECTION_LIMIT_MM = 1e-5
CAP_SECTION_REFERENCE = 8 * (RESOLUTION - 1) + 1
CAP_SIGMA_STEPS_AT_ANCHOR = 24
_CAP_ANCHOR_REACH_MM = 11.370725859670907


@dataclass(frozen=True)
class TipSettings:
    """Settings shared by tip planning and building."""

    reach_mm: float
    tip_rim_radius_mm: float = 0.4
    sharp_steps_short: int = 3
    sigma_steps_at_anchor: int = CAP_SIGMA_STEPS_AT_ANCHOR
    end_move_mm: float = 5e-4
    last_station_limit_mm: float = LAST_STATION_LIMIT_MM
    sections_start_at_trailing_edge: bool = False

    def __post_init__(self):
        for name in ("reach_mm", "tip_rim_radius_mm", "end_move_mm", "last_station_limit_mm"):
            value = getattr(self, name)
            valid_type = isinstance(value, (int, float)) and not isinstance(value, bool)
            if not valid_type or not math.isfinite(value):
                raise ValueError(f"{name} must be a finite number")
        if self.reach_mm <= 0 or self.tip_rim_radius_mm <= 0:
            raise ValueError("reach_mm and tip_rim_radius_mm must be positive")
        if not 0 <= self.end_move_mm <= 5e-4:
            raise ValueError("end_move_mm must be between 0 and 5e-4 mm")
        if not LAST_STATION_LIMIT_MM <= self.last_station_limit_mm <= 5e-6:
            raise ValueError("last_station_limit_mm must be between 1e-6 and 5e-6 mm")
        for name in ("sharp_steps_short", "sigma_steps_at_anchor"):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, int) or value < 1:
                raise ValueError(f"{name} must be a positive integer")
        if not isinstance(self.sections_start_at_trailing_edge, bool):
            raise ValueError("sections_start_at_trailing_edge must be a boolean")

    @classmethod
    def from_dict(cls, document):
        if not isinstance(document, Mapping):
            raise ValueError("Tip settings must be an object")
        try:
            return cls(**document)
        except TypeError as error:
            raise ValueError(f"Invalid tip settings: {error}") from error


def cap_sigma_steps(reach_mm: float, base: int = CAP_SIGMA_STEPS_AT_ANCHOR) -> int:
    """Keep the near-tip guide spacing at or below its spacing at the anchor reach."""
    base = index(base)
    if not math.isfinite(reach_mm) or reach_mm <= 0 or base < 1:
        raise ValueError("The cap needs a positive reach and at least one sigma step")
    return max(base, math.ceil(base * math.sqrt(reach_mm / _CAP_ANCHOR_REACH_MM)))


def cap_profile_s(law: MorphLaw, strip_min_mm: float = 0.011,
                  sigma_steps: int = CAP_SIGMA_STEPS_AT_ANCHOR,
                  sharp_steps_short: int | None = None) -> tuple[float, np.ndarray]:
    """Return the last profile span and all cap profile spans, in mm from the seam."""
    from scipy.optimize import brentq

    if law.sharp_trailing_edge:
        if sharp_steps_short is None:
            raise ValueError("A sharp cap needs sharp_steps_short")
        try:
            steps = index(sigma_steps)
            short = index(sharp_steps_short)
        except TypeError as error:
            raise ValueError("A sharp cap needs integer sigma steps and sharp_steps_short") from error
        if not 1 <= short < steps:
            raise ValueError("sharp_steps_short must be at least 1 and less than sigma_steps")
        sigma = np.linspace(0.0, 1.0 - short / steps, steps - short + 1)[1:]
        spans = law.reach * sigma * (2.0 - sigma)
        return float(spans[-1]), spans
    if sharp_steps_short is not None:
        raise ValueError("A blunt cap does not take sharp_steps_short")

    if not math.isfinite(strip_min_mm) or strip_min_mm <= 0 or sigma_steps < 1:
        raise ValueError("The cap needs a positive minimum strip width and at least one sigma step")

    def strip_margin(s: float) -> float:
        if s == law.reach:
            return -strip_min_mm  # the tip is a point, not an evaluable section
        upper = law.evaluate(law.upper, 1.0, [s])["P"][0]
        lower = law.evaluate(law.lower, 1.0, [s])["P"][0]
        return float(np.linalg.norm(upper - lower)) - strip_min_mm

    if strip_margin(0.0) <= 0:
        raise ValueError("The minimum strip width must be smaller than the cap's seam strip")
    s_last = brentq(strip_margin, 0.0, law.reach)
    sigma_last = 1.0 - math.sqrt((law.reach - s_last) / law.reach)
    count = math.ceil(sigma_steps * sigma_last)
    sigma = np.linspace(0.0, sigma_last, count + 1)[1:]
    spans = law.reach * sigma * (2.0 - sigma)
    spans[-1] = s_last
    return s_last, spans


def cap_station(
    law: MorphLaw, s: float, split_profile: Callable[[list], ProfileSplit], samples: int = RESOLUTION,
) -> dict:
    """One cap section in millimetres, placed by the Converter's own nose and chord line."""
    if samples < 2:
        raise ValueError("A cap section needs at least two samples per skin")
    u = np.linspace(0.0, 1.0, samples)
    upper = law.evaluate(law.upper, u, s)["P"]
    lower = law.evaluate(law.lower, u, s)["P"]
    loop = np.vstack([upper[::-1], lower[1:]])
    outline = ((loop - law.nose) @ law.frame.T)[:, 1:].tolist()
    split = split_profile(outline)
    nose_x, nose_y = split.nose
    angle = math.radians(split.angle)
    a, b = law.chord, law.up
    origin = law.nose + s * law.span
    return {
        "leading_edge": to_part(law, origin + nose_x * a + nose_y * b).tolist(),
        "chord_direction": to_direction(law, math.cos(angle) * a + math.sin(angle) * b).tolist(),
        "up_direction": to_direction(law, -math.sin(angle) * a + math.cos(angle) * b).tolist(),
        "chord": float(split.chord),
        "twist": 0.0,
        "pivot": 0.0,
        "profile": outline,
    }


def tip_guide_fractions(law: MorphLaw) -> tuple[float, float]:
    """Return the diagonal upper guide's chord fraction and its opposite lower partner's."""
    from scipy.optimize import minimize_scalar

    theta = math.atan(math.sqrt(law.tip_plan_radius / law.rho))
    upper = round((1.0 - math.cos(theta)) / 2.0, 4)
    target = arrival_direction(law, law.upper, math.acos(1.0 - 2.0 * upper) / math.pi)
    lower = minimize_scalar(
        lambda u: float(arrival_direction(law, law.lower, u) @ target),
        bounds=(0.3, 0.7), method="bounded", options={"xatol": 1e-10},
    )
    if not lower.success:
        raise ValueError(f"Could not find the opposite lower tip guide: {lower.message}")
    return upper, round((1.0 - math.cos(math.pi * lower.x)) / 2.0, 6)


def guide_parameter(law: MorphLaw, row: np.ndarray, s: float, *,
                    skin: int | None = None) -> tuple[int, float, float]:
    """Return the closest skin, its section parameter u and the distance in mm to the guide row.

    Search both skins for the leading edge. Pass skin for a guide on a known side.
    """
    from scipy.optimize import minimize_scalar

    coarse = np.linspace(0.0, 1.0, 4001)
    spans = np.full(len(coarse), s)
    candidates = []
    for side in (law.upper, law.lower) if skin is None else (skin,):
        distances = np.linalg.norm(law.evaluate(side, coarse, spans)["P"] - row, axis=1)
        nearest = int(np.argmin(distances))
        seed = coarse[nearest]
        lo = coarse[max(nearest - 1, 0)] - seed
        hi = coarse[min(nearest + 1, len(coarse) - 1)] - seed

        def miss(offset: float) -> float:
            point = law.evaluate(side, seed + offset, [s])["P"][0]
            return float(np.linalg.norm(point - row))

        # Center the interval at the seed so the solver's relative tolerance is in the offset.
        found = minimize_scalar(miss, bounds=(lo, hi), method="bounded", options={"xatol": 1e-13})
        candidates.extend([(side, float(seed), float(distances[nearest])),
                           (side, float(seed + found.x), float(found.fun))])
    return min(candidates, key=lambda candidate: candidate[2])


def tip_guide_fractions_on_section(law: MorphLaw, s: float) -> tuple[float, float]:
    """Return the opposite tip guides' chord fractions on the reference section at s."""
    from scipy.optimize import brentq, minimize_scalar

    nose = law.evaluate(law.upper, 0.0, [s])["P"][0]
    tail = 0.5 * (law.evaluate(law.upper, 1.0, [s])["P"][0] + law.evaluate(law.lower, 1.0, [s])["P"][0])
    line = tail - nose
    line_squared = line @ line

    def chord_fraction(skin: int, u: float) -> float:
        point = law.evaluate(skin, u, [s])["P"][0]
        return float((point - nose) @ line / line_squared)

    theta = math.atan(math.sqrt(law.tip_plan_radius / law.rho))
    upper = round((1.0 - math.cos(theta)) / 2.0, 4)
    u_upper = brentq(lambda u: chord_fraction(law.upper, u) - upper, 1e-6, 1 - 1e-6, xtol=1e-13)
    target = arrival_direction(law, law.upper, u_upper)
    lower = minimize_scalar(
        lambda u: float(arrival_direction(law, law.lower, u) @ target),
        bounds=(0.2, 0.8), method="bounded", options={"xatol": 1e-10},
    )
    if not lower.success:
        raise ValueError(f"Could not find the opposite lower tip guide: {lower.message}")
    return upper, round(chord_fraction(law.lower, lower.x), 6)


def guide_specs_for_law(law, fractions, tip_fractions, *, stem="tip"):
    upper_tip, lower_tip = tip_fractions
    if sorted(fractions) != sorted((*SURFACE_GUIDES, upper_tip, lower_tip)):
        raise ValueError("Expected the Converter surface fractions and both tip fractions")
    specs = {f"{stem}_le": ("wing_le", law.upper, 0.0, 0.0)}
    for side, skin, unused in (("upper", law.upper, lower_tip), ("lower", law.lower, upper_tip)):
        for fraction in sorted(fractions):
            if fraction != unused:
                name = f"{stem}_" + guide_tag(side, fraction)
                u = math.acos(1.0 - 2.0 * fraction) / math.pi
                specs[name] = ("wing_surface", skin, fraction, u)
    if law.sharp_trailing_edge:
        specs[f"{stem}_te"] = ("wing_te", law.upper, 1.0, 1.0)
        return specs
    specs[f"{stem}_te_upper"] = ("wing_te_upper", law.upper, 1.0, 1.0)
    specs[f"{stem}_te_lower"] = ("wing_te_lower", law.lower, 1.0, 1.0)
    return specs


def tangent_pairs(tip_fractions, sharp, *, stem="tip"):
    upper, lower = tip_fractions
    return [
        {"first": f"{stem}_" + guide_tag("upper", upper),
         "second": f"{stem}_" + guide_tag("lower", lower), "gated": True},
        {"first": f"{stem}_upper_50", "second": f"{stem}_lower_50", "gated": True},
        {"first": f"{stem}_le", "second": f"{stem}_te" if sharp else f"{stem}_te_upper", "gated": False},
    ]


def resolve_guide_specs(law, guide_specs, last_rows, s_last, parent=None, *, stem="tip"):
    """Use measured parameters for the study parents, with guide rows in part coordinates."""
    if parent is None:
        parent = law.source.guide_parameter == "measured"
    if not parent:
        return guide_specs
    resolved = {}
    for name, (role, skin, fraction, u) in guide_specs.items():
        if role not in ("wing_te", "wing_te_upper", "wing_te_lower"):
            row = from_part(law, last_rows[name])
            skin, u, _ = guide_parameter(law, row, s_last, skin=None if name == f"{stem}_le" else skin)
        resolved[name] = role, skin, fraction, u
    return resolved


def plan_layout(law: MorphLaw, settings: TipSettings) -> dict:
    """Calculate the section schedule and chord fractions without writing files."""
    steps = cap_sigma_steps(law.reach, base=settings.sigma_steps_at_anchor)
    short = settings.sharp_steps_short if law.sharp_trailing_edge else None
    s_last, spans = cap_profile_s(law, sigma_steps=steps, sharp_steps_short=short)
    tip_fractions = list(tip_guide_fractions_on_section(law, s_last)
                         if law.source.guide_parameter == "measured" else tip_guide_fractions(law))
    return {
        "cap_sigma_steps": steps,
        "cap_s_mm": spans.tolist(),
        "cap_sigma": (1.0 - np.sqrt(1.0 - spans / law.reach)).tolist(),
        "reach_mm": law.reach,
        "s_L_mm": s_last,
        "first_cap_gap_mm": float(spans[0]),
        "fractions": [*SURFACE_GUIDES, *tip_fractions],
        "tip_fractions": tip_fractions,
        **({"sharp_steps_short": short} if short is not None else {}),
        "law": {
            "te_vertical": bool(law.te_vertical),
            "validation_notes": law.validation_notes,
            "bead_onset": law._bead_onset,
            "bead_outlet": law._bead_outlet,
        },
    }


def cap_section_reference(law, span):
    # Eight times finer than the original source grid, independent of the ladder rung.
    u = np.linspace(0.0, 1.0, CAP_SECTION_REFERENCE)
    upper = law.evaluate(law.upper, u, span)["P"]
    lower = law.evaluate(law.lower, u, span)["P"]
    return to_part(law, np.vstack((upper[::-1], lower[1:])))


def distance_to_polyline_spline(points, curve: np.ndarray, samples_per_span: int = 64, *, with_spans=False):
    """Each point's distance to the natural cubic spline through `curve` parametrised by chord
    length (the curve SolidWorks draws through a Curve Through XYZ Points), in mm.

    Closest points start from the nearest of a dense sampling and are refined by Newton steps on
    the spline, all points at once. With with_spans, also return each closest
    point's zero-based span on the input curve."""
    from scipy.interpolate import CubicSpline
    from scipy.spatial import cKDTree

    curve = np.asarray(curve, float)
    points = np.atleast_2d(np.asarray(points, float))
    t = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(curve, axis=0), axis=1))])
    spline = CubicSpline(t, curve, bc_type="natural")
    d1, d2 = spline.derivative(1), spline.derivative(2)
    dense_t = np.concatenate([np.linspace(a, b, samples_per_span, endpoint=False)
                              for a, b in zip(t[:-1], t[1:])] + [t[-1:]])
    def refine(targets, seeds):
        u = seeds.copy()
        for _ in range(50):
            r = spline(u) - targets
            g1, g2 = d1(u), d2(u)
            grad = np.einsum("ij,ij->i", r, g1)
            hess = np.einsum("ij,ij->i", g1, g1) + np.einsum("ij,ij->i", r, g2)
            step = np.where(hess > 0, grad / np.where(hess > 0, hess, 1.0), 0.0)
            u = np.clip(u - step, t[0], t[-1])
            if np.abs(step).max() < 1e-14 * t[-1]:
                break
        return u, np.linalg.norm(spline(u) - targets, axis=1)

    _, nearest = cKDTree(spline(dense_t)).query(points)
    seeds = dense_t[nearest]
    u, distances = refine(points, seeds)
    if with_spans:
        # For a closed profile either end can win the sampling tie at the
        # trailing edge. Refine from both ends before assigning these spans.
        ends = np.flatnonzero((seeds <= t[1]) | (seeds >= t[-2]))
        if len(ends) and np.linalg.norm(curve[0] - curve[-1]) <= 1e-9:
            for start in (t[0], t[-1]):
                trial_u, trial_distances = refine(points[ends], np.full(len(ends), start))
                better = trial_distances < distances[ends]
                u[ends[better]] = trial_u[better]
                distances[ends[better]] = trial_distances[better]
        spans = np.clip(np.searchsorted(t, u, side="right") - 1, 0, len(t) - 2)
        return distances, spans
    return distances
