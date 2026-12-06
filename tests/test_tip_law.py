"""Known values from Wing Builder 190794a on an analytic section fixture."""

from types import SimpleNamespace

import pytest

np = pytest.importorskip("numpy")
interpolate = pytest.importorskip("scipy.interpolate")

from airfoil_converter.tip.law import MorphLaw
from airfoil_converter.tip.outline import _outline_design


class _SplineSide:
    def __init__(self, sign):
        u = np.linspace(0, 1, 13)
        jets = np.zeros((len(u), 3, 3))
        jets[:, 0, 0] = 100 * u**2
        jets[:, 0, 2] = sign * 14 * u * (1 - u**2)
        jets[:, 1, 1] = 1
        self.native = interpolate.make_interp_spline(u, jets, k=5)

    def sample_jets(self, u, span):
        return self.native(u)


@pytest.fixture
def source():
    return SimpleNamespace(
        span=np.array([0., 1., 0.]),
        chord=np.array([1., 0., 0.]),
        sides=[_SplineSide(1), _SplineSide(-1)],
        trailing_profile=None,
    )


def test_g2_outline(source):
    evaluate, _, _, _, angles = _outline_design(
        source.sides, source.trailing_profile, source.span, source.chord, 20, None,
        follow_trailing_edge=True, corners="g2",
    )
    points = evaluate(np.array([0., 0.25, 0.5, 1.]))
    np.testing.assert_allclose(
        points,
        [[0., 0., 0.], [10.3515625, 14.71153846153846, 0.], [50., 20., 0.], [100., 0., 0.]],
        rtol=0, atol=1e-10,
    )
    assert max(angles.values()) < 1e-7


def test_morph_law_known_values(source):
    law = MorphLaw.from_source(source, 20)
    assert law.reach == pytest.approx(20, rel=0, abs=1e-10)
    np.testing.assert_allclose(law.tip_point, [50., 20., 0.], rtol=0, atol=2e-7)
    assert law.tip_plan_radius == pytest.approx(204.03180803571377, rel=1e-8)
    assert not law.te_vertical
    assert law.validation_notes == []

    expected = {
        "P": [25.695918201285348, 8.0, 4.82839685762278],
        "Pu": [97.21632719485731, 0.0, 3.2192433705501333],
        "Ps": [0.272902276304426, 1.0, -0.14364757409477286],
        "Puu": [194.43265438971505, 0.0, -38.62552584335462],
        "Pus": [-1.0916091052176338, 0.0, -0.0954174815038438],
        "Pss": [0.07573328959852438, 0.0, -0.029552216845934204],
    }
    sample = law.evaluate(0, 0.5, 8.0)
    assert sample.keys() == expected.keys()
    for name, value in expected.items():
        np.testing.assert_allclose(sample[name], value, rtol=1e-10, atol=1e-10)


@pytest.mark.parametrize("warn", [True, False])
def test_recorded_nodes_are_used_directly(source, warn):
    class RecordedSide:
        def __init__(self, nodes, sample_jets):
            self.nodes = nodes
            self.sample_jets = sample_jets

    spline = MorphLaw.from_source(source, 20)
    nodes = [np.unique(np.r_[side_nodes, 0.25]) for side_nodes in spline.nodes]
    recorded_source = SimpleNamespace(
        span=source.span,
        chord=source.chord,
        sides=[RecordedSide(side_nodes, side.sample_jets) for side_nodes, side in zip(nodes, source.sides)],
        trailing_profile=None,
    )
    if warn:
        diagnostics = {
            "nodes_before": len(spline.nodes[0]), "nodes_after": len(nodes[0]),
            "reached_target": False, "tangent_after_deg": 0.45, "nose_curvature_after": 0.22,
        }
        recorded_source.sides[0].node_refinement = diagnostics
    recorded = MorphLaw.from_source(recorded_source, 20)
    if warn:
        assert recorded.node_refinement[0] == diagnostics
        note, = recorded.validation_notes
        assert note.startswith("profile nodes of skin 0: the refinement stopped after ")
        assert "(tangent 0.45 deg against " in note
        assert "nose curvature 0.22 against " in note
    else:
        assert recorded.validation_notes == []
    for actual, expected in zip(recorded.nodes, nodes):
        np.testing.assert_array_equal(actual, expected)
