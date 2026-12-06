"""Approach bytes and the sweep's natural cubic end correction."""

from types import SimpleNamespace

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("scipy")

from airfoil_converter import writer
from airfoil_converter.tip.guides import arrival_direction, end_correction, extend_guide, guide_approach
from airfoil_converter.tip.layout import TipSettings


def test_known_leading_edge_end_correction():
    # Final rows of the wb-sharp-229-k3 leading-edge guide before end correction.
    points = np.array([
        [-597.1766099510, 120.5309506215, -139.1290616503],
        [-597.1910982592, 120.7927524169, -140.8320052034],
        [-597.1935187795, 121.0169133161, -142.5595713847],
        [-597.1841536286, 121.2033577263, -144.3033827371],
        [-597.1632972850, 121.3520067422, -146.0547328241],
        [-597.1312540210, 121.4627788342, -147.8046609459],
        [-597.0883354531, 121.5355905050, -149.5440234085],
        [-597.0628967353, 121.5577347077, -150.4068520396],
        [-597.0491999393, 121.5652367328, -150.8360447275],
        [-597.0421093667, 121.5680946409, -151.0500220024],
        [-597.0385038100, 121.5693002457, -151.1568479136],
        [-597.0366859983, 121.5698472015, -151.2102191929],
        [-597.0357733383, 121.5701067167, -151.2368942891],
        [-597.0353160704, 121.5702329835, -151.2502291858],
        [-597.0348581776, 121.5703569229, -151.2635623009],
    ])
    span = np.array([-0.2588190451025203, 0.9659258262890684, 0.0])
    target = np.array([0.03434584515574591, 0.009202941472846487, -0.9993676344512988])
    corrected, span_move, plane_move, before, after = end_correction(points, span, target)
    np.testing.assert_allclose(corrected, [-597.0353161913, 121.5702334117, -151.2502291860],
                               rtol=0, atol=1e-9)
    assert span_move == pytest.approx(4.449342969417598e-7, abs=1e-9, rel=0)
    assert plane_move == pytest.approx(5.99723143156107e-9, abs=1e-9, rel=0)
    assert before == pytest.approx(0.0029990821346377794, abs=5e-6, rel=0)
    assert after < 1e-8
    assert points[-2, 0] == -597.0353160704
    with pytest.raises(ValueError, match="move is .* above"):
        end_correction(points, span, target, max_move_mm=1e-9)
    with pytest.raises(ValueError, match="span end correction root is not bracketed"):
        end_correction(points[::-1], span, target)


class _ParabolicGuide:
    reach = 10.0
    span = np.array([0.0, 1.0, 0.0])
    tip_point = np.array([0.0, reach, 0.0])
    source = SimpleNamespace(frame={"matrix": np.eye(3), "origin_mm": [0, 0, 0]})
    sharp_trailing_edge = False

    def evaluate(self, skin, u, s):
        s = np.asarray(s)
        return {"P": np.column_stack((-np.sqrt(self.reach - s), s, np.zeros_like(s)))}


def test_extension_keeps_prefix_and_tip_row_verbatim():
    law = _ParabolicGuide()
    settings = TipSettings(law.reach)
    spans = np.array([8, 9, 9.5, 9.75, 9.9])
    rows = law.evaluate(0, 1, spans)["P"]
    raw = writer.curve_bytes(rows.tolist()).replace(b"0.0000000000mm\r\n", b"-0.0000000000mm\r\n")
    tip_row = writer.format_points([law.tip_point]).strip()
    target = arrival_direction(law, 0, 1)
    args = (law, 0, 1, 1, spans[-1], target, tip_row, len(rows))
    written, detail = extend_guide("cap_te_upper", raw, *args, settings=settings, stem="cap")
    assert written.startswith(raw)
    assert written.splitlines()[-1].decode("ascii") == tip_row
    approach = writer.format_points(guide_approach(law, 0, 1, spans[-1])).encode("ascii")
    assert written[len(raw):].splitlines()[:-2] == approach.splitlines()[:-1]
    assert detail["converter_rows_preserved"]
    assert detail["angle_after_deg"] < 0.01

    with pytest.raises(ValueError, match="CRLF-terminated Converter rows"):
        extend_guide("cap_te_upper", raw[:-1], *args, settings=settings, stem="cap")
    duplicate = writer.curve_bytes([rows[1].tolist(), *rows[1:].tolist()])
    with pytest.raises(ValueError, match="Successive guide rows coincide"):
        extend_guide("cap_te_upper", duplicate, *args, settings=settings, stem="cap")
    rows[-1, 2] = 3e-6
    shifted = writer.curve_bytes(rows.tolist())
    allowance = TipSettings(law.reach, last_station_limit_mm=5e-6)
    with pytest.raises(ValueError, match="last section row misses cap guide"):
        extend_guide("cap_le", shifted, *args, settings=allowance, stem="cap")
    _, detail = extend_guide("cap_te_upper", shifted, *args, settings=allowance, stem="cap")
    assert detail["last_section_gap_mm"] == pytest.approx(3e-6, rel=0, abs=1e-10)
    law.sharp_trailing_edge = True
    with pytest.raises(ValueError, match="last section row misses cap guide"):
        extend_guide("cap_te_upper", shifted, *args, settings=allowance, stem="cap")
