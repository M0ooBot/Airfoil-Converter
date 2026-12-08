"""Read the version 1 cap-law source record without a CAD dependency.

_project_jets, _LawSide and _TrailingFace are copied from Wing Builder
c3773358c3b535c0dc16207fa78055560c585415, src/planeopt/phase0_cap_law_source.py.
"""

from __future__ import annotations

from collections.abc import Mapping
from copy import deepcopy
from dataclasses import dataclass

import numpy as np
from scipy.interpolate import BSpline


def _project_jets(native, span, *, project_together=False):
    point, first, second = np.moveaxis(native, -2, 0)
    if project_together:
        speed, acceleration = np.moveaxis(native[..., 1:, :] @ span, -1, 0)
    else:
        speed, acceleration = first @ span, second @ span
    if np.any(np.abs(speed) < 1e-10):
        raise ValueError("Parent skin has no span derivative at the attachment")
    speed = speed[..., None]
    slope = first / speed
    curvature = (second - slope * acceleration[..., None]) / speed**2
    return np.stack((point, slope, curvature), axis=-2)


@dataclass(frozen=True)
class _LawSide:
    native: BSpline

    def jets(self, parameter, span):
        return self.sample_jets(parameter, span)

    def sample_jets(self, parameters, span):
        """Point and first and second span derivatives at each cosine-grid parameter."""
        native = self.native(parameters)
        # Project both derivative rows together for a single parameter so NumPy
        # uses the same matrix-vector arithmetic as a batch of parameters.
        single = native.ndim == 2 or native.shape[-3] == 1
        return _project_jets(native, span, project_together=single)


@dataclass(frozen=True)
class _TrailingFace:
    endpoints: np.ndarray

    def jets(self, parameter, span):
        lower, upper = self.endpoints
        return _project_jets((1 - parameter) * lower + parameter * upper, span)


class MissingRecordedParameter(ValueError):
    """The law asked for a parameter absent from the source record."""


@dataclass(frozen=True)
class _RecordedProfile:
    _lookup: dict[float, np.ndarray]

    def jets(self, parameter, span):
        try:
            return self._lookup[float(parameter)].copy()
        except KeyError as exc:
            raise MissingRecordedParameter(f"No recorded jet for profile parameter {float(parameter)!r}") from exc


@dataclass(frozen=True)
class _RecordedSide(_RecordedProfile):
    nodes: np.ndarray
    node_refinement: dict | None


@dataclass(frozen=True)
class CapLawSource:
    """The two nose-to-tail profiles in their original order, in source coordinates."""

    sides: tuple[_LawSide | _RecordedSide, _LawSide | _RecordedSide]
    trailing_profile: _TrailingFace | _RecordedProfile | None
    span: np.ndarray
    chord: np.ndarray
    frame: dict
    guide_parameter: str


def _array(value, name, shape=None):
    try:
        raw = np.asarray(value)
        if raw.dtype.kind not in "iuf":
            raise ValueError
        values = raw.astype(float)
        if not np.all(np.isfinite(values)):
            raise ValueError
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{name} must contain finite numbers") from exc
    if shape is not None and values.shape != shape:
        raise ValueError(f"{name} must have shape {shape}")
    return values


def _parameters(record, name):
    values = _array(record.get(name), name)
    if values.ndim != 1 or not len(values) or np.any((values < 0) | (values > 1)):
        raise ValueError(f"{name} must be a nonempty list of profile parameters in [0, 1]")
    return values


def _recorded_jets(record, parameters):
    jets = _array(record.get("jets"), "jets", (len(parameters), 3, 3))
    lookup = dict(zip(parameters, jets))
    if len(lookup) != len(parameters):
        raise ValueError("Recorded profile parameters must be unique")
    return lookup


def _read_refinement(record, node_count):
    if not isinstance(record, Mapping):
        raise ValueError("node_refinement must be an object")
    if type(record.get("reached_target")) is not bool:
        raise ValueError("node_refinement reached_target must be a boolean")
    nodes_after = record.get("nodes_after")
    if type(nodes_after) is not int or nodes_after != node_count:
        raise ValueError("node_refinement nodes_after must equal the recorded node count")
    if "nodes_before" in record:
        nodes_before = record["nodes_before"]
        if type(nodes_before) is not int or not 6 <= nodes_before <= nodes_after:
            raise ValueError("node_refinement nodes_before must be between six and nodes_after")
    if "reason" in record and not isinstance(record["reason"], str):
        raise ValueError("node_refinement reason must be a string")
    for name in ("tangent_before_deg", "nose_curvature_before", "tangent_after_deg", "nose_curvature_after"):
        if name in record or (not record["reached_target"] and "_after" in name):
            if _array(record.get(name), f"node_refinement {name}", ()) < 0:
                raise ValueError(f"node_refinement {name} must be nonnegative")
    return deepcopy(dict(record))


def _read_side(record, kind):
    if kind == "recorded":
        nodes = _parameters(record, "nodes")
        if len(nodes) < 6 or nodes[0] != 0 or nodes[-1] != 1 or np.any(np.diff(nodes) <= 0):
            raise ValueError("Recorded nodes must contain at least six increasing parameters from 0 to 1")
        parameters = _parameters(record, "parameters")
        lookup = _recorded_jets(record, parameters)
        if any(node not in lookup for node in nodes):
            raise ValueError("Recorded parameters must include every recorded node")
        refinement = _read_refinement(record["node_refinement"], len(nodes)) if "node_refinement" in record else None
        return _RecordedSide(lookup, nodes, refinement)

    knots = _array(record.get("knots"), "knots")
    degree = record.get("degree")
    if type(degree) is not int or degree != 5:
        raise ValueError("Spline sides must have degree 5")
    if knots.ndim != 1 or len(knots) < 2 * degree + 2 or np.any(np.diff(knots) < 0):
        raise ValueError("Spline knots must be a nondecreasing list with at least twelve entries")
    n = len(knots) - degree - 1
    if knots[degree] != 0 or knots[n] != 1:
        raise ValueError("Spline knot domain must run from 0 to 1")
    coefficients = _array(record.get("coefficients"), "coefficients", (n, 3, 3))
    return _LawSide(BSpline(knots, coefficients, degree))


def _read_trailing(record, kind, tails, native_gap=None):
    # Wing Builder's section-law closure and STEP sewing thresholds respectively.
    gap_limit = 1e-9 if kind == "spline" else 1e-4
    gap = native_gap if native_gap is not None else np.linalg.norm(tails[0] - tails[1])
    if record is None:
        if gap > gap_limit:
            raise ValueError("An open trailing edge requires a trailing profile")
        return None
    if not isinstance(record, Mapping) or record.get("kind") != kind:
        raise ValueError("Trailing profile must have the same kind as its sides")
    if (kind == "spline" and gap <= gap_limit) or (kind == "recorded" and gap < gap_limit):
        raise ValueError("A sharp trailing edge cannot have a trailing profile")
    if kind == "recorded":
        parameters = _parameters(record, "parameters")
        if parameters.tolist() != [0.5]:
            raise ValueError("Recorded trailing profile must contain only parameter 0.5")
        return _RecordedProfile(_recorded_jets(record, parameters))

    endpoints = _array(record.get("endpoints"), "trailing endpoints", (2, 3, 3))
    # The native section law stores the trailing profile in lower-to-upper order.
    if not np.all(np.linalg.norm(endpoints[:, 0] - tails[::-1], axis=1) <= gap_limit):
        raise ValueError("Spline trailing endpoints must connect the sides in reverse order")
    return _TrailingFace(endpoints)


def read_source(document):
    """Validate a decoded cap-law-source JSON object and return its law source."""
    if not isinstance(document, Mapping) or document.get("format") != "cap-law-source":
        raise ValueError("Expected a cap-law-source document")
    version = document.get("version")
    if type(version) is not int or version != 1:
        raise ValueError("Expected cap-law-source version 1")
    if document.get("units") != "mm":
        raise ValueError("Cap law source units must be mm")
    frame = document.get("frame")
    if not isinstance(frame, Mapping) or any(
        not isinstance(frame.get(key), str) or not frame[key] for key in ("from", "to")
    ):
        raise ValueError("Frame must give its from and to coordinates")
    matrix = _array(frame.get("matrix"), "frame matrix", (3, 3))
    # A rigid frame preserves the millimetre lengths used by the guide gates.
    if np.any(np.abs(matrix) > 1.0 + 1e-8) or not np.allclose(
        matrix @ matrix.T, np.eye(3), rtol=0.0, atol=1e-8
    ):
        raise ValueError("Frame matrix must have orthonormal axes")
    _array(frame.get("origin_mm"), "frame origin_mm", (3,))
    span = _array(document.get("span"), "span", (3,))
    chord = _array(document.get("chord"), "chord", (3,))
    if any(abs(np.linalg.norm(axis) - 1) > 1e-8 for axis in (span, chord)):
        raise ValueError("Span and chord must be unit vectors")
    if abs(span @ chord) > 1e-8:
        raise ValueError("Span and chord must be perpendicular")
    guide_parameter = document.get("guide_parameter")
    if guide_parameter not in ("chord_cosine", "measured"):
        raise ValueError("Unknown guide_parameter")
    records = document.get("sides")
    if not isinstance(records, (list, tuple)) or len(records) != 2 or not all(
        isinstance(record, Mapping) for record in records
    ):
        raise ValueError("Cap law source must have two sides")
    kind = records[0].get("kind")
    if kind not in ("spline", "recorded") or kind != records[1].get("kind"):
        raise ValueError("Sides must both be spline or both be recorded")
    sides = tuple(_read_side(record, kind) for record in records)
    if kind == "recorded":
        tails = np.array([side.jets(1., span)[0] for side in sides])
    else:
        tails = np.array([side.native(1.)[0] for side in sides])
    if "trailing_profile" not in document:
        raise ValueError("Cap law source requires a trailing_profile field")
    native_gap = None
    if "trailing_edge_gap_mm" in document:
        if kind != "recorded":
            raise ValueError("trailing_edge_gap_mm applies only to recorded sources")
        native_gap = float(_array(document["trailing_edge_gap_mm"], "trailing_edge_gap_mm", ()))
        if native_gap < 0:
            raise ValueError("trailing_edge_gap_mm must be nonnegative")
    trailing = _read_trailing(document["trailing_profile"], kind, tails, native_gap)
    return CapLawSource(sides, trailing, span, chord, deepcopy(dict(frame)), guide_parameter)
