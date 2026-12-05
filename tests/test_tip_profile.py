"""Explicit trailing-edge starts for symmetric tip sections."""

import math

import pytest

from airfoil_converter import profile, writer
from airfoil_converter.geometry import GeometryError


NOSE_GUARD = (
    "The outline must start and end at the trailing edge, running round the nose "
    "between. This one stands thicker near its ends than near the point furthest "
    "from them, so it seems to start somewhere else — at its nose, perhaps."
)


@pytest.fixture
def ellipse():
    """A symmetric ellipse, closed at the point chosen as its trailing edge."""
    # Nonuniform sampling keeps the spline's thickness comparison away from a tie.
    angles = [i * math.tau / 34 for i in range(1, 34)]
    angles = [angle - 0.8 * math.sin(angle) for angle in angles]
    return (
        (1.0, 0.0),
        *((0.5 + 0.5 * math.cos(angle), 0.1 * math.sin(angle)) for angle in angles),
        (1.0, 0.0),
    )


def test_ellipse_splits_with_an_explicit_trailing_edge_start(ellipse):
    with pytest.raises(GeometryError) as caught:
        profile.split_profile(ellipse)
    assert str(caught.value) == NOSE_GUARD

    shape = profile.split_profile(ellipse, sections_start_at_trailing_edge=True)
    assert shape.sharp
    assert shape.camber == pytest.approx([0.0] * len(shape.x), abs=1e-12)
    assert shape.thickness == pytest.approx(
        [0.2 * math.sqrt(x * (1.0 - x)) for x in shape.x], abs=0.002
    )


def test_explicit_trailing_edge_start_keeps_outline_validation():
    with pytest.raises(GeometryError, match="at least five"):
        profile.split_profile([(1.0, 0.0)], sections_start_at_trailing_edge=True)


def test_ellipse_law_matches_the_sweep_patch(ellipse, monkeypatch):
    stations = [
        profile.LawStation((0, 0, 0), (1, 0, 0), (0, 1, 0), 40, profile=ellipse),
        profile.LawStation((1, 0, 10), (1, 0, 0), (0, 1, 0), 30, weight=0.5),
    ]
    inputs = {"first": ellipse, "second": ellipse, "te_thickness": 0.4}
    with pytest.raises(GeometryError) as caught:
        profile.build_law(stations, "fin", **inputs)
    assert str(caught.value) == NOSE_GUARD
    explicit = profile.build_law(stations, "fin", **inputs, sections_start_at_trailing_edge=True)

    # The sweep temporarily replaced _locate with this one-argument function.
    def locate(points):
        outline = profile._Outline(points)
        nose = outline.nose()
        origin, u, chord = profile._frame(outline, nose)
        return outline, nose, origin, u, chord

    monkeypatch.setattr(profile, "_locate", locate)
    patched = profile.build_law(stations, "fin", **inputs)

    assert explicit.shapes == patched.shapes
    assert explicit.joins == patched.joins
    assert explicit.plan == patched.plan
    assert {c.filename: writer.curve_bytes(c.points) for c in explicit.curves} == {
        c.filename: writer.curve_bytes(c.points) for c in patched.curves
    }
