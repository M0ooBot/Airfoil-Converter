import ast
import copy
from hashlib import sha256
import json
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("scipy")

from airfoil_converter.tip.source import MissingRecordedParameter, read_source


def _spline(z):
    coefficients = [[[2 * u, 0, z * u], [3, 6, 9], [4, 11, 20]] for u in np.linspace(0, 1, 6)]
    return {"kind": "spline", "knots": [0] * 6 + [1] * 6,
            "coefficients": coefficients, "degree": 5}


def _recorded(z):
    nodes = [0, 0.2, 0.4, 0.6, 0.8, 1]
    parameters = [*nodes, 0.5]
    jets = [[[2 * u, 0, z * u], [1, 2, 3], [0, 1, 2]] for u in parameters]
    return {"kind": "recorded", "nodes": nodes, "parameters": parameters, "jets": jets}


def _document(kind="recorded", blunt=True):
    half_gap = 0.5 if blunt else 0
    if kind == "recorded":
        sides = [_recorded(half_gap), _recorded(-half_gap)]
        trailing = {"kind": kind, "parameters": [0.5], "jets": [[[2, 0, 0], [1, 2, 3], [0, 1, 2]]]}
    else:
        sides = [_spline(half_gap), _spline(-half_gap)]
        trailing = {"kind": kind, "endpoints": [side["coefficients"][-1] for side in reversed(sides)]}
    record = {
        "format": "cap-law-source", "version": 1, "units": "mm",
        "frame": {"from": "source", "to": "part", "matrix": np.eye(3).tolist(),
                  "origin_mm": [0, 0, 0], "span_axis": "x"},
        "span": [1, 0, 0], "chord": [0, 1, 0], "guide_parameter": "measured",
        "sides": sides, "trailing_profile": trailing if blunt else None,
    }
    return json.loads(json.dumps(record))


def test_spline_source_reconstructs_native_and_projects_jets():
    document = _document("spline")
    document["guide_parameter"] = "chord_cosine"
    source = read_source(document)
    assert source.guide_parameter == "chord_cosine"
    assert source.frame == document["frame"]
    assert source.frame is not document["frame"]
    side = source.sides[0]
    np.testing.assert_array_equal(side.native.c, document["sides"][0]["coefficients"])
    np.testing.assert_array_equal(side.native.t, document["sides"][0]["knots"])
    assert side.native.k == 5
    expected = [[1, 0, 0.25], [1, 2, 3], [0, 3 / 9, 8 / 9]]
    np.testing.assert_allclose(side.jets(0.5, source.span), expected)
    np.testing.assert_allclose(side.sample_jets([0.5], source.span), [expected])
    np.testing.assert_allclose(source.trailing_profile.jets(0.25, source.span),
                               [[2, 0, -0.25], *expected[1:]])


def test_canted_spline_source_has_identical_scalar_and_batched_jets():
    document = _document("spline", blunt=False)
    angle = np.pi / 7
    document["span"] = [np.sin(angle), np.cos(angle), 0]
    document["chord"] = [0, 0, 1]
    for side in document["sides"]:
        for coefficients in side["coefficients"]:
            coefficients[1] = [np.pi, np.e, 0.37]
            coefficients[2] = [1.1, 1.2, 1.3]
    source = read_source(document)
    parameters = np.array([0.0, 0.002731, 0.391, 0.99913, 1.0])
    for side in source.sides:
        batch = side.sample_jets(parameters, source.span)
        np.testing.assert_array_equal([side.jets(u, source.span) for u in parameters], batch)
        np.testing.assert_array_equal(side.sample_jets(parameters[:, None], source.span)[:, 0], batch)


def test_copied_projection_helpers_match_the_wing_builder_d4_digest():
    path = Path(__file__).resolve().parents[1] / "src/airfoil_converter/tip/source.py"
    text = path.read_text(encoding="utf-8")
    lines = text.splitlines(keepends=True)
    statements = {node.name: node for node in ast.parse(text).body
                  if isinstance(node, (ast.FunctionDef, ast.ClassDef))}
    helpers = []
    for name in ("_project_jets", "_LawSide", "_TrailingFace"):
        node = statements[name]
        start = min((item.lineno for item in node.decorator_list), default=node.lineno)
        helpers.extend(lines[start - 1:node.end_lineno])
    # Matches Wing Builder's test_converter_boundary_port_drift.py (D4).
    assert sha256("".join(helpers).encode("utf-8")).hexdigest() == (
        "b0ad2932a073c5e92cc5e31813039e32e1235164892148352d25cbd53d0a77a4"
    )


def test_recorded_source_replays_exact_floats_and_copies_results():
    document = _document()
    source = read_source(document)
    side = source.sides[0]
    np.testing.assert_array_equal(side.nodes, document["sides"][0]["nodes"])
    expect = document["sides"][0]["jets"][-1]
    jet = side.jets(0.5, source.span)
    np.testing.assert_array_equal(jet, expect)
    jet[:] = 99
    np.testing.assert_array_equal(side.jets(0.5, source.span), expect)
    with pytest.raises(MissingRecordedParameter, match="0.5000000000000001"):
        side.jets(np.nextafter(0.5, 1.), source.span)
    te = source.trailing_profile
    np.testing.assert_array_equal(te.jets(0.5, source.span), document["trailing_profile"]["jets"][0])
    with pytest.raises(MissingRecordedParameter, match="0.75"):
        te.jets(0.75, source.span)


@pytest.mark.parametrize("kind", ["spline", "recorded"])
def test_sharp_source_has_no_trailing_profile(kind):
    assert read_source(_document(kind, blunt=False)).trailing_profile is None


@pytest.mark.parametrize("kind", ["spline", "recorded"])
def test_missing_blunt_trailing_profile(kind):
    document = _document(kind)
    document["trailing_profile"] = None
    with pytest.raises(ValueError, match="open trailing edge"):
        read_source(document)


@pytest.mark.parametrize(("key", "value", "message"), [
    ("format", "other", "cap-law-source"),
    ("version", True, "version 1"),
    ("units", "m", "units must be mm"),
    ("frame", {}, "Frame"),
    ("frame", {"from": "a", "to": "b", "matrix": [1], "origin_mm": [0, 0, 0]}, "frame matrix"),
    ("span", [1, 0], "shape"),
    ("span", [float("inf"), 0, 0], "finite"),
    ("span", ["1", 0, 0], "finite"),
    ("span", [2, 0, 0], "unit vectors"),
    ("chord", [1, 0, 0], "perpendicular"),
    ("guide_parameter", "unknown", "guide_parameter"),
    ("sides", [], "two sides"),
    ("sides", [_recorded(0.5), _spline(-0.5)], "both"),
    ("trailing_profile", {"kind": "spline"}, "same kind"),
    ("trailing_profile", {"kind": "recorded", "parameters": [1]}, "0.5"),
])
def test_rejects_bad_source_fields(key, value, message):
    document = _document()
    document[key] = value
    with pytest.raises(ValueError, match=message):
        read_source(document)


@pytest.mark.parametrize(("kind", "key", "value", "message"), [
    ("recorded", "nodes", [0, 0.4, 0.2, 0.6, 0.8, 1], "increasing"),
    ("recorded", "nodes", [0, 0.2, 0.4, 0.7, 0.8, 1], "every recorded node"),
    ("recorded", "parameters", [0, 0.2, 0.4, 0.6, 0.8, 1, 1], "unique"),
    ("recorded", "parameters", [0, 0.2, 0.4, 0.6, 0.8, 1, 2], "profile parameters"),
    ("recorded", "jets", [[[0, 0, 0]]], "shape"),
    ("recorded", "jets", [float("nan")], "finite"),
    ("spline", "degree", 3, "degree 5"),
    ("spline", "knots", [0] * 6 + [1] * 5, "at least twelve"),
    ("spline", "knots", [0] * 6 + [2] * 6, "domain"),
    ("spline", "coefficients", [], "shape"),
])
def test_rejects_bad_side_fields(kind, key, value, message):
    document = _document(kind)
    document["sides"][0][key] = value
    with pytest.raises(ValueError, match=message):
        read_source(document)


def test_rejects_inconsistent_trailing_profiles():
    sharp = _document("spline", blunt=False)
    blunt = _document("spline")
    sharp["trailing_profile"] = copy.deepcopy(blunt["trailing_profile"])
    with pytest.raises(ValueError, match="sharp trailing edge"):
        read_source(sharp)
    blunt["trailing_profile"]["endpoints"].reverse()
    with pytest.raises(ValueError, match="connect the sides"):
        read_source(blunt)
    del sharp["trailing_profile"]
    with pytest.raises(ValueError, match="trailing_profile field"):
        read_source(sharp)


@pytest.mark.parametrize("native_gap", [np.nextafter(1e-4, 0), 1e-4])
def test_native_gap_can_confirm_a_sharp_recorded_source(native_gap):
    document = _document()
    document["trailing_profile"] = None
    document["trailing_edge_gap_mm"] = native_gap
    # The source's integrated jets may not give the native STEP edge endpoint.
    assert read_source(document).trailing_profile is None


@pytest.mark.parametrize("native_gap", [1e-4, np.nextafter(1e-4, 1)])
def test_native_gap_can_confirm_a_blunt_recorded_source(native_gap):
    document = _document()
    document["sides"][0]["jets"][5][0] = document["sides"][1]["jets"][5][0]
    document["trailing_edge_gap_mm"] = native_gap
    assert read_source(document).trailing_profile is not None


@pytest.mark.parametrize(("native_gap", "blunt", "message"), [
    (np.nextafter(1e-4, 1), False, "open trailing edge"),
    (np.nextafter(1e-4, 0), True, "sharp trailing edge"),
    (-1e-4, False, "nonnegative"),
    (float("nan"), False, "finite"),
])
def test_rejects_a_conflicting_or_invalid_native_gap(native_gap, blunt, message):
    document = _document(blunt=blunt)
    document["trailing_edge_gap_mm"] = native_gap
    with pytest.raises(ValueError, match=message):
        read_source(document)


def _refinement_report():
    return {
        "nodes_before": 6, "nodes_after": 7, "reached_target": False,
        "tangent_before_deg": 1.23, "nose_curvature_before": 0.45,
        "tangent_after_deg": 0.9, "nose_curvature_after": 0.21,
    }


def _recorded_with_refinement():
    document = _document()
    side = document["sides"][0]
    side["nodes"].insert(3, 0.5)
    side["node_refinement"] = _refinement_report()
    return document


def test_native_node_diagnostics_are_preserved():
    document = _recorded_with_refinement()
    side, bare_side = read_source(document).sides
    assert side.node_refinement == _refinement_report()
    document["sides"][0]["node_refinement"]["nodes_before"] = 99
    assert side.node_refinement == _refinement_report()
    assert bare_side.node_refinement is None


@pytest.mark.parametrize(("key", "value"), [
    ("nodes_after", 8),
    ("nodes_before", 8),
    ("reached_target", 1),
    ("tangent_after_deg", float("inf")),
    ("nose_curvature_after", -0.21),
    ("reason", 42),
])
def test_rejects_invalid_node_diagnostics(key, value):
    document = _recorded_with_refinement()
    document["sides"][0]["node_refinement"][key] = value
    with pytest.raises(ValueError, match=key):
        read_source(document)


def test_failed_node_refinement_requires_measurements():
    document = _recorded_with_refinement()
    del document["sides"][0]["node_refinement"]["tangent_after_deg"]
    with pytest.raises(ValueError, match="tangent_after_deg"):
        read_source(document)


@pytest.mark.parametrize("matrix", [
    [[1, 0.2, 0], [0, 1, 0], [0, 0, 1]],
    [[2, 0, 0], [0, 1, 0], [0, 0, 1]],
    [[1, 0, 0], [0, 1, 0], [0, 0, 0]],
])
def test_source_rejects_nonrigid_frame(matrix):
    document = _document()
    document["frame"]["matrix"] = matrix
    with pytest.raises(ValueError, match="orthonormal axes"):
        read_source(document)


@pytest.mark.parametrize("direction", [1, -1])
def test_source_preserves_rigid_frame_with_either_handedness(direction):
    document = _document()
    document["frame"]["matrix"] = [[0, -1, 0], [1, 0, 0], [0, 0, direction]]
    document["frame"]["origin_mm"] = [1, 2, 3]
    assert read_source(document).frame == document["frame"]
