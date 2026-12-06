# Copied from Wing Builder 190794a, src/planeopt/phase0_rounded_cap.py.
# MIT License
#
# Copyright (c) 2026 MoZ200701
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

"""The rounded cap rim and its G2 controls."""

import math

import numpy as np
from scipy.optimize import brentq

ATTACHMENT_TOLERANCE_MM = 2e-5


def _sample_jets(sides, parameters, span):
    return np.array([
        side.sample_jets(parameters, span) if hasattr(side, "sample_jets")
        else [side.jets(u, span) for u in parameters]
        for side in sides
    ])


def _rim_end_derivatives(evaluate):
    # Five-point one-sided differences keep the endpoint check meaningful
    # on gently curved outlines and at shallow slopes.
    step = 1e-5
    offset = step * np.arange(5)
    weights = np.array([-25, 48, -36, 16, -3]) / (12 * step)
    return np.array([weights @ evaluate(offset), -weights @ evaluate(1 - offset)])


def _smoothstep(values):
    return values**3 * (10 - 15 * values + 6 * values**2)


def _rim_tangent_angles(derivatives, references, context):
    angles = {}
    for i, name in enumerate(("leading_edge", "trailing_edge")):
        tangent = derivatives[i] * (1 - 2 * i)
        reference = references[i]
        angle = math.degrees(math.atan2(np.linalg.norm(np.cross(tangent, reference)), tangent @ reference))
        if np.linalg.norm(tangent) <= 1e-9 or angle > 0.1:
            raise ValueError(f"{context} outline tangent at the {name.replace('_', ' ')} "
                             f"differs from the parent by {angle:.4g}°")
        angles[name] = angle
    return angles

# Fraction of the corner control span at which the G2 half-oval's first inner
# control sits on the parent edge tangent (the cap-seam study's value).
G2_CORNER_P = 0.6


def _bernstein(parameters, degree):
    parameters = np.asarray(parameters, dtype=float)
    return np.column_stack([math.comb(degree, k) * parameters**k * (1 - parameters)**(degree - k)
                            for k in range(degree + 1)])


def _g2_controls(anchors, slopes, accelerations, span, chord, reach, trailing_reach, p):
    """Quintic half-oval controls with the parent's 2-jet at both plan corners.

    Q1 = A0 + p H s0 and Q2 = A0 + H s0 + 1.25 p^2 H^2 a0, with s0 and a0 the
    edge slope and plan acceleration per mm of span. Mirrored at the tail with
    H - b, where b is the blunt end-roll reach. The 1.25 p^2 factor makes the
    end curvature equal the edge's. H is solved so that the exact span peak of
    the outline, a root of its quartic span derivative, equals reach.
    """
    normal = np.cross(span, chord)
    plan = accelerations - np.outer(accelerations @ normal, normal) - np.outer(accelerations @ span, span)

    def controls(height):
        tail = height - trailing_reach
        return np.array([
            anchors[0], anchors[0] + p * height * slopes[0],
            anchors[0] + height * slopes[0] + 1.25 * p**2 * height**2 * plan[0],
            anchors[1] + tail * slopes[1] + 1.25 * p**2 * tail**2 * plan[1],
            anchors[1] + p * tail * slopes[1], anchors[1],
        ])

    def peak(height):
        # Bernstein to power basis, then the largest value at a critical point or an end.
        weights = (controls(height) - anchors[0]) @ span
        coefficients = np.zeros(6)
        for k, weight in enumerate(weights):
            term = np.polynomial.polynomial.polypow([1.0, -1.0], 5 - k)
            coefficients[k:] += weight * math.comb(5, k) * term
        polynomial = np.polynomial.Polynomial(coefficients)
        roots = polynomial.deriv().roots()
        candidates = [0.0, 1.0, *(r.real for r in roots if abs(r.imag) < 1e-9 and 0 < r.real < 1)]
        return max(float(polynomial(u)) for u in candidates)

    height = brentq(lambda h: peak(h) - reach, max(trailing_reach, 1e-6) * 1.0001, 4 * reach, xtol=1e-14)
    result = controls(height)
    if (result[3] - result[2]) @ chord <= 0:
        raise ValueError("The requested reach crosses the parent edge tangent rays at the G2 oval's inner controls. "
                         "Use a shorter reach.")
    return result


def _outline_design(sides, trailing_profile, span, chord, reach, outline, *, follow_trailing_edge=False,
                    corners="g1", corner_p=G2_CORNER_P):
    """Return a parametric rim with the same 3D endpoint tangents as the parent.

    With corners="g1" the default planform is the cubic half-oval. corners="g2"
    uses a quintic half-oval whose plan curvature at both corners also matches
    the parent's leading and trailing edges (see _g2_controls); corner_p sets
    how far along the edge tangent its first inner control sits. The section
    morph (phase0_cap_morph.MorphLaw) uses corners="g2" with
    follow_trailing_edge=True and no supplied outline; the cubic half-oval and
    a supplied outline remain for the outline studies and their tests.
    """
    if corners not in ("g1", "g2"):
        raise ValueError('corners must be "g1" or "g2"')
    if corners == "g2" and not (math.isfinite(corner_p) and 0 < corner_p < 1):
        raise ValueError("corner_p must be between 0 and 1")
    ends = _sample_jets(sides, [0, 1], span)
    points, slopes, _ = ends.transpose(2, 0, 1, 3)
    endpoint_slopes = slopes.mean(axis=0)
    terminal_displacement = np.zeros(3)
    trailing_reach = 0.0
    rear_direction = None
    if trailing_profile is not None:
        thickness = points[0, -1] - points[1, -1]
        separation = np.linalg.norm(thickness)
        thickness_direction = thickness / separation
        _, rear_direction, _ = trailing_profile.jets(0.5, span)
        rear_direction -= (rear_direction @ thickness_direction) * thickness_direction
        rear_direction /= np.linalg.norm(rear_direction)
        terminal_displacement = 0.5 * separation * rear_direction
        trailing_reach = float(terminal_displacement @ span)
        # Leave the end roll along the parent's trailing-edge line. That line lies in
        # the blunt closure's plane (it is rear_direction plus a component along the
        # thickness), so the roll stays planar, and the outline keeps the wing's
        # dihedral instead of starting level and kinking at the cut.
        if follow_trailing_edge:
            endpoint_slopes[-1] = endpoint_slopes[-1] / (endpoint_slopes[-1] @ span)
        else:
            endpoint_slopes[-1] = rear_direction / (rear_direction @ span)
        if trailing_reach >= reach:
            raise ValueError("reach_mm must exceed the projected blunt trailing-edge end roll")

    anchors = points.mean(axis=0) + np.array([np.zeros(3), terminal_displacement])

    normal = np.cross(span, chord)
    if outline is None and corners == "g2":
        controls = _g2_controls(anchors, endpoint_slopes, ends[:, :, 2].mean(axis=0), span, chord, reach,
                                trailing_reach, corner_p)

        def oval(parameters):
            return _bernstein(parameters, 5) @ controls

        leading_slope = 5 * (controls[1] - controls[0]) @ normal
        trailing_slope = 5 * (controls[5] - controls[4]) @ normal
    elif outline is None:
        # A single half-oval controls the projected outline. The inner
        # control points lie on the parent edge tangent rays, so sweep is
        # included throughout the guide instead of corrected near its ends.
        def peak_span(control_span):
            # Differentiate 3 h u (1-u) + b u**3, where h is the shared
            # control station and b is the blunt end roll's reach.
            peak_parameter = 1 / (1 + math.sqrt(1 - trailing_reach / control_span))
            return (3 * control_span * peak_parameter * (1 - peak_parameter)
                    + trailing_reach * peak_parameter**3)

        control_span = 4 * reach / 3
        if trailing_reach:
            control_span = brentq(lambda height: peak_span(height) - reach, trailing_reach, control_span)
        controls = np.array([
            anchors[0], anchors[0] + control_span * endpoint_slopes[0],
            anchors[1] + (control_span - trailing_reach) * endpoint_slopes[1], anchors[1],
        ])
        if (controls[2] - controls[1]) @ chord <= 0:
            raise ValueError("The requested reach crosses the parent edge tangent rays at the oval's control station. "
                             "Use a shorter reach.")

        def oval(parameters):
            t = 1 - parameters
            return np.column_stack((t**3, 3 * t**2 * parameters,
                                    3 * t * parameters**2, parameters**3)) @ controls

        leading_slope = 3 * (controls[1] - controls[0]) @ normal
        trailing_slope = 3 * (controls[3] - controls[2]) @ normal
    if outline is None:
        tail_height_correction = 0.0
        if rear_direction is not None:
            tail_seed = trailing_reach * ends[:, 1, 1].mean(axis=0)
            tail_seed += 0.5 * trailing_reach**2 * ends[:, 1, 2].mean(axis=0)
            tail_height_correction = (terminal_displacement - tail_seed) @ normal

        def continuation_height(parameters, jets, extent):
            points, slopes, accelerations = jets.transpose(2, 0, 1, 3)
            continued = (points.mean(axis=0) + extent[:, None] * slopes.mean(axis=0)
                         + 0.5 * extent[:, None]**2 * accelerations.mean(axis=0))
            tail_blend = _smoothstep(np.clip(2 * parameters - 1, 0, 1))
            return continued @ normal + tail_blend * tail_height_correction

        def native_height(parameters, rim, jets=None):
            if jets is None:
                jets = _sample_jets(sides, parameters, span)
            return continuation_height(parameters, jets, (rim - anchors[0]) @ span)

        # Match the leading-edge tangent by correcting the slope of the
        # native height field itself. Mixing the cubic and native height
        # over the nose forces the surface to catch up, creating a shoulder.
        native_leading_slope, native_trailing_slope = _rim_end_derivatives(
            lambda u: native_height(u, oval(u))
        )
        leading_slope_delta = leading_slope - native_leading_slope
        trailing_slope_delta = trailing_slope - native_trailing_slope

        def evaluate(parameters, jets=None):
            rim = oval(parameters)
            height = native_height(parameters, rim, jets)
            leading_weight = 1 - _smoothstep(np.clip(5 * parameters, 0, 1))
            height += leading_slope_delta * parameters * leading_weight
            tail_parameter = 1 - parameters
            if rear_direction is None:
                trailing_blend = _smoothstep(np.clip(5 * tail_parameter, 0, 1))
                height = rim @ normal + trailing_blend * (height - rim @ normal)
            else:
                # Ease only the slope mismatch into the rear-face tangent.
                # Blending two height fields delays the rise and makes the
                # rim steepen abruptly as it rejoins the native continuation.
                trailing_weight = np.clip(1 - 5 * tail_parameter, 0, 1)**4
                height -= trailing_slope_delta * tail_parameter * trailing_weight
            return rim + (height - rim @ normal)[:, None] * normal

    else:
        def evaluate(parameters, jets=None):
            rim = np.asarray(outline(parameters), dtype=float)
            if rim.shape != (len(parameters), 3) or not np.isfinite(rim).all():
                raise ValueError("outline must return one finite XYZ point per guide parameter")
            return rim

    if np.linalg.norm(evaluate(np.array([0., 1.])) - anchors, axis=1).max() > ATTACHMENT_TOLERANCE_MM:
        raise ValueError("Outline endpoints must meet the attachment nose and sharp point or blunt end roll")
    derivatives = _rim_end_derivatives(evaluate)
    tangent_angles = _rim_tangent_angles(derivatives, endpoint_slopes, "Design")
    return evaluate, rear_direction, derivatives, endpoint_slopes, tangent_angles
