"""Cap layout regression values from runs/single-loft-sweep/cases/*/report.json."""

from types import SimpleNamespace

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("scipy")

from airfoil_converter import wing
from airfoil_converter.tip import layout
from airfoil_converter.tip.guides import to_part


@pytest.mark.parametrize(("reach", "steps"), [
    (5.660499999999996, 24), (11.370725859670896, 24),
    (22.691799999999972, 34), (25.52209999999995, 36), (59.9999999999999, 56),
])
def test_reported_sigma_step_counts(reach, steps):
    assert layout.cap_sigma_steps(reach) == steps


@pytest.mark.parametrize(("short", "count", "last"), [
    (1, 23, 11.350985016164522), (2, 22, 11.291762485645405), (3, 21, 11.193058268113539),
])
def test_anchor_sharp_layout(short, count, last):
    law = SimpleNamespace(reach=11.370725859670896, sharp_trailing_edge=True)
    s_last, spans = layout.cap_profile_s(law, sharp_steps_short=short)
    assert len(spans) == count
    assert s_last == last
    assert spans[0] == pytest.approx(0.9278196447995348, rel=0, abs=1e-15)
    assert np.all(np.diff(spans) > 0)


class _MeasuredLaw:
    upper = 0
    lower = 1
    reach = 11.370725859670896
    sharp_trailing_edge = False
    archived_last = 11.168844686194785
    source = SimpleNamespace(
        guide_parameter="measured",
        frame={"matrix": [[0, -1, 0], [1, 0, 0], [0, 0, 1]], "origin_mm": [2, -3, 5]},
    )

    def evaluate(self, skin, u, s):
        # Linear strip model crossing the archived wb-blunt-229 gate at archived_last.
        u, s = np.broadcast_arrays(u, s)
        gap = 0.011 * (self.reach - s) / (self.reach - self.archived_last)
        y = (1 - 2 * skin) * gap / 2
        return {"P": np.stack((u**2, s, y), axis=-1)}


def test_anchor_blunt_spacing_and_refusals():
    law = _MeasuredLaw()
    s_last, spans = layout.cap_profile_s(law)
    assert s_last == pytest.approx(law.archived_last, rel=0, abs=1e-12)
    assert len(spans) == 21
    assert spans[0] == pytest.approx(0.919260273170207, rel=0, abs=1e-12)
    with pytest.raises(ValueError, match="minimum strip width"):
        layout.cap_profile_s(law, strip_min_mm=1)
    with pytest.raises(ValueError, match="blunt cap does not take"):
        layout.cap_profile_s(law, sharp_steps_short=3)
    law.sharp_trailing_edge = True
    with pytest.raises(ValueError, match="less than sigma_steps"):
        layout.cap_profile_s(law, sharp_steps_short=24)
    with pytest.raises(ValueError, match="needs sharp_steps_short"):
        layout.cap_profile_s(law)


def test_archive_guide_fractions_define_stem_aware_specs_and_pairs():
    law = _MeasuredLaw()
    diagonal = [0.4583, 0.541669]  # twisted-blunt
    fractions = [*wing.SURFACE_GUIDES, *diagonal]
    specs = layout.guide_specs_for_law(law, fractions, diagonal, stem="cap")
    pairs = layout.tangent_pairs(diagonal, law.sharp_trailing_edge, stem="cap")
    assert len(specs) == 37
    first, second = pairs[0]["first"], pairs[0]["second"]
    assert specs[first][:3] == ("wing_surface", law.upper, diagonal[0])
    assert specs[second][:3] == ("wing_surface", law.lower, diagonal[1])
    assert pairs[-1] == {"first": "cap_le", "second": "cap_te_upper", "gated": False}
    s = 10.0
    known = 0.612345
    row = to_part(law, law.evaluate(law.lower, known, s)["P"])
    subset = {"cap_le": specs["cap_le"], "cap_te_lower": specs["cap_te_lower"]}
    resolved = layout.resolve_guide_specs(law, subset, {"cap_le": row}, s, stem="cap")
    assert resolved["cap_le"][1:3] == (law.lower, 0.0)
    assert resolved["cap_le"][-1] == pytest.approx(known, abs=1e-11, rel=0)
    assert resolved["cap_te_lower"] == specs["cap_te_lower"]
    law.source = SimpleNamespace(guide_parameter="chord_cosine")
    assert layout.resolve_guide_specs(law, specs, {}, s, stem="cap") is specs


@pytest.mark.parametrize(("name", "value"), [
    ("reach_mm", float("nan")), ("reach_mm", True), ("tip_rim_radius_mm", 0),
    ("end_move_mm", 0.0006), ("last_station_limit_mm", 6e-6),
    ("sections_start_at_trailing_edge", 1), ("sharp_steps_short", 0),
    ("sigma_steps_at_anchor", 2.0),
])
def test_tip_settings_refuse_invalid_values(name, value):
    with pytest.raises(ValueError, match=name):
        layout.TipSettings.from_dict({"reach_mm": 11.37, name: value})
