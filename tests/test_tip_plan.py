"""Boundary recipe tests driven by Converter law records and written rows."""

import json

import pytest

from airfoil_converter import profile, writer
from airfoil_converter.tip.plan import boundary_plan


@pytest.fixture(params=[True, False], ids=["sharp", "blunt"])
def bundle(request):
    return bundle_data(request.param)


def bundle_data(sharp, base="Trial 7"):
    section = tuple(profile.naca4("0012", 41, closed_te=sharp))
    stations = [
        profile.LawStation((0, 0, z), (1, 0, 0), (0, 1, 0), 60, profile=section)
        for z in (0, 45)
    ]
    build = profile.build_law(stations, base, fractions=(0.25, 0.5, 0.75))
    tip = {
        "name": "tip_point",
        "row": "18.0100000000mm\t0.0000000000mm\t58.2000000000mm",
        "xyz_mm": [18.01, 0.0, 58.2],
        "frame": {"span_axis": "z"},
        "source": {"recipe": "test wing"},
    }
    last_row = (tip["row"] + "\r\n").encode("ascii")
    # The sweep retains only one of the two extra fractions on each side.
    omitted = {base + "_upper_75", base + "_lower_25"}
    files = {
        curve.filename: writer.curve_bytes(curve.points)
        + (last_row if curve.feature in build.plan.guides else b"")
        for curve in reversed(build.curves) if curve.feature not in omitted
    }
    pairs = [
        {"first": base + "_upper_25", "second": base + "_lower_75", "gated": True},
        {"first": base + "_upper_50", "second": base + "_lower_50", "gated": True},
        {"first": base + "_le", "second": base + ("_te" if sharp else "_te_upper"), "gated": False},
    ]
    guides = [base + "_" + suffix for suffix in ("le", "upper_25", "upper_50", "lower_50", "lower_75")]
    guides += [base + "_te"] if sharp else [base + "_te_upper", base + "_te_lower"]
    return sharp, build, files, tip, pairs, guides


def test_boundary_job_matches_sweep_recipe(bundle):
    sharp, build, files, tip, pairs, guides = bundle
    plan = json.loads(json.dumps(boundary_plan(build, files, tip, pairs, guide_names=guides)))
    sections = ["Trial 7_s01", "Trial 7_s02"]
    profiles = sections if sharp else [name + "_joined" for name in sections]
    imports = sections if sharp else [
        "Trial 7_s01", "Trial 7_s01_te", "Trial 7_s02", "Trial 7_s02_te",
    ]
    assert plan["imports"] == imports + guides
    assert plan["files"] == {name: name + ".sldcrv" for name in imports + guides}
    assert plan["joins"] == ([] if sharp else [
        {"name": "Trial 7_s01_joined", "curves": ["Trial 7_s01", "Trial 7_s01_te"]},
        {"name": "Trial 7_s02_joined", "curves": ["Trial 7_s02", "Trial 7_s02_te"]},
    ])
    assert plan["picks"] == (dict(zip(sections, ([60.0, 0.0, 0.0], [60.0, 0.0, 45.0]))) if sharp else {})
    assert plan["tip"] == [18.01, 0.0, 58.2]
    assert plan["tip_row"] == tip["row"]
    assert plan["tipCoincident"] is True
    assert (plan["format"], plan["version"], plan["units"]) == ("airfoil-converter-boundary-plan", 1, "mm")
    assert (plan["frame"], plan["source"]) == (tip["frame"], tip["source"])
    assert plan["expected_body"] == (
        {"faces": 2, "edges": 1, "vertices": 1} if sharp else {"faces": 3, "edges": 4, "vertices": 3}
    )
    assert plan["ops"] == [
        {"op": "tangents", "name": "tangents", "pairs": pairs},
        {"op": "boundary", "name": "tip_boundary",
         "d1": [{"curve": name} for name in profiles] + [{"point": True}],
         "d2": [{"curve": name} for name in guides], "type": 1, "solid": True,
         "merge": False, "marks": "indexed", "d1Tan": []},
        {"op": "export", "name": "export", "leaf": "boundary.STEP"},
        {"op": "save", "name": "save", "leaf": "boundary.SLDPRT"},
        {"op": "rebuild", "name": "rebuild", "leaf": "boundary-rebuilt.SLDPRT"},
    ]
    settings = plan["settings"]
    assert settings["selection"] == {
        "index_base": 1, "direction_offsets": [1, 2], "index_stride": 8192,
        "point_method": "Select4", "read_back_name_and_mark": True,
    }
    assert settings["tip_constraint"]["vertex_selection"] == "entity"
    assert settings["tip_constraint"]["tolerance_mm"] == 1e-5
    assert settings["tip_constraint"]["constrained_status"] == 3
    assert settings["composite_selection_mark"] == 1
    assert settings["boundary_readback"] == {
        "features_added": 1, "feature_type": "NetBlend", "error_code": 0,
        "curve_influence": [32, 32], "merge_result": False,
    }
    assert settings["SetNetBlendCurveData"] == {
        "direction_indices": [0, 1],
        "curve_index_base": 0,
        "arguments_after_indices": [0, 0, 1, True],
    }
    assert settings["SetNetBlendDirectionData"] == [[0, 32, 0, False, False], [1, 32, 0, False, False]]
    assert settings["InsertNetBlend2"] == [
        1, 3, 6 if sharp else 7, False, 0.0001, True, False, True, True, False,
        -1, -1, False, -1, False, False, -1, False, -1, False, False,
    ]
    assert settings["ForceRebuild3"] == [False]


def test_boundary_checks_the_written_tip_row(bundle):
    _, build, files, tip, pairs, guides = bundle
    guide = "Trial 7_le.sldcrv"
    files[guide] = files[guide].replace(b"18.0100000000mm", b"18.0100000001mm")
    with pytest.raises(ValueError, match="does not end at the written tip row"):
        boundary_plan(build, files, tip, pairs, guide_names=guides)


def test_closed_pick_reads_first_written_row_without_round_trip(bundle):
    sharp, build, files, tip, pairs, guides = bundle
    if not sharp:
        return
    leaf = "Trial 7_s01.sldcrv"
    rows = files[leaf].splitlines()
    # This decimal changes by an ulp when converted to metres and back.
    coordinate = 0.0000000147
    assert coordinate / 1000 * 1000 != coordinate
    rows[0] = rows[-1] = b"0.0000000147mm\t0.0000000000mm\t0.0000000000mm"
    files[leaf] = b"\r\n".join(rows) + b"\r\n"
    assert boundary_plan(build, files, tip, pairs, guide_names=guides)["picks"]["Trial 7_s01"] == [coordinate, 0.0, 0.0]


def test_boundary_requires_unpaired_guides():
    _, build, files, tip, pairs, guides = bundle_data(False)
    # Lower TE is intentionally absent from the blunt build's tangent pairs.
    del files["Trial 7_te_lower.sldcrv"]
    with pytest.raises(ValueError, match="every section and retained guide"):
        boundary_plan(build, files, tip, pairs, guide_names=guides)


@pytest.mark.parametrize("stem", ["CON.test", "Hi\x01Wing", "Hi\x7fWing", "LPT1.test"])
def test_boundary_refuses_nonportable_law_curve_filename(stem):
    _, build, files, tip, pairs, guides = bundle_data(True, stem)
    with pytest.raises(ValueError, match="portable .sldcrv leaf"):
        boundary_plan(build, files, tip, pairs, guide_names=guides)


@pytest.mark.parametrize("mutation", ["reordered", "duplicate"])
def test_boundary_refuses_invalid_guide_order(bundle, mutation):
    _, build, files, tip, pairs, guides = bundle
    if mutation == "reordered":
        guides[0], guides[1] = guides[1], guides[0]
    else:
        guides.append(guides[-1])
    with pytest.raises(ValueError, match="distinct law guides in their original order"):
        boundary_plan(build, files, tip, pairs, guide_names=guides)
