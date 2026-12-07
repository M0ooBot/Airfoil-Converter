"""The portable construction plan for the single SolidWorks Boundary."""

from __future__ import annotations

import math
from copy import deepcopy
from typing import Any, Mapping, Sequence

from ..export import ROLE_SECTION, ROLE_SECTION_LOWER, ROLE_SECTION_TE, ROLE_SECTION_UPPER
from ..profile import LawBuild

PLAN_FORMAT = "airfoil-converter-boundary-plan"
_WINDOWS_DEVICES = {
    "CON", "PRN", "AUX", "NUL", "CONIN$", "CONOUT$",
    *(prefix + digit for prefix in ("COM", "LPT") for digit in "123456789¹²³"),
}


def _portable_leaf(name: str, leaf: str) -> bool:
    device = leaf.split(".", 1)[0].rstrip(" ").upper()
    return (
        leaf == name + ".sldcrv"
        and device not in _WINDOWS_DEVICES
        and all(char not in '<>:"/\\|?*' and ord(char) >= 32 and ord(char) != 127 for char in leaf)
    )


def _mm_row(row: bytes) -> list[float]:
    columns = row.split(b"\t")
    values = [float(column[:-2]) for column in columns if column.endswith(b"mm")]
    if len(columns) != 3 or len(values) != 3 or not all(math.isfinite(v) for v in values):
        raise ValueError("Expected a three-coordinate curve row in millimetres.")
    return values


def _settings(d1_count: int, d2_count: int, prefix: str = "") -> dict:
    return {
        "composite_selection_mark": 1,
        "tip_constraint": {
            "name": prefix + "tip_point",
            "sketch_dimension": 3,
            "relation": "sgCOINCIDENT",
            "vertex_selection": "entity",
            # No fallback: three driving dimensions failed their SolidWorks proof
            # (2026-12-06), so a missed vertex pick stops the build instead.
            "fallback": None,
            "tolerance_mm": 1e-5,
            "constrained_status": 3,
        },
        "selection": {
            "index_base": 1,
            "direction_offsets": [1, 2],
            "index_stride": 8192,
            "point_method": "Select4",
            "read_back_name_and_mark": True,
        },
        # Each curve call takes the direction index and zero-based curve index
        # followed by this direction's four fixed arguments.
        "SetNetBlendCurveData": {
            "direction_indices": [0, 1],
            "curve_index_base": 0,
            "arguments_after_indices": [0, 0, 1, True],
        },
        "SetNetBlendDirectionData": [
            [0, 32, 0, False, False],
            [1, 32, 0, False, False],
        ],
        "InsertNetBlend2": [
            1, d1_count, d2_count, False, 0.0001, True, False, True, True, False,
            -1, -1, False, -1, False, False, -1, False, -1, False, False,
        ],
        "boundary_readback": {
            "features_added": 1,
            "feature_type": "NetBlend",
            "error_code": 0,
            "curve_influence": [32, 32],
            "merge_result": False,
        },
        "ForceRebuild3": [False],
    }


def expected_body(pieces: int) -> dict:
    """The solid a Boundary through profiles joined from n curves makes: n skin faces and the root face, n root
    edges and n seams, n corners and the tip; (3, 4, 3) for a blunt section and its trailing-edge line. A single
    closed profile (pieces 0) gives the skin and the root, the root loop and its one vertex."""
    if not pieces:
        return {"faces": 2, "edges": 1, "vertices": 1}
    return {"faces": pieces + 1, "edges": 2 * pieces, "vertices": pieces + 1}


def boundary_plan(
    build: LawBuild,
    curve_files: Mapping[str, bytes],
    tip: Mapping[str, Any],
    tangent_pairs: Sequence[Mapping[str, Any]],
    *,
    guide_names: Sequence[str],
    prefix: str = "",
) -> dict:
    """Make a JSON-ready plan from the bytes selected for the final bundle.

    The file keys are leaf filenames from the law build. Pass the complete
    ordered list of retained guide features from the guide specs, a tip
    record, and tangent pairs named with the law build's actual features.
    The retained guides must appear in law build order. A prefix (the inner
    body's "inner_") goes on the tip point and the Boundary feature, so two
    bundles can be built in one part; its sections may come in halves
    (upper and lower) joined like a blunt section and its trailing-edge line.
    """
    tip_row = tip["row"].encode("ascii")
    xyz = _mm_row(tip_row)
    tip_name = prefix + "tip_point"
    if tip["name"] != tip_name or list(tip["xyz_mm"]) != xyz:
        raise ValueError("The tip point record must agree with its millimetre row.")

    sections = [curve for curve in build.curves
                if curve.role in (ROLE_SECTION, ROLE_SECTION_TE, ROLE_SECTION_UPPER, ROLE_SECTION_LOWER)]
    curve_by_name = {curve.feature: curve for curve in build.curves}
    guides = list(guide_names)
    retained = set(guides)
    if (not guides or len(retained) != len(guides)
            or guides != [name for name in build.plan.guides if name in retained]):
        raise ValueError("Retained guides must be distinct law guides in their original order.")
    imports = [curve.feature for curve in sections] + guides
    files = {name: curve_by_name[name].filename for name in imports}
    if not sections or set(files.values()) != set(curve_files):
        raise ValueError("The written files must contain every section and retained guide.")
    if any(not _portable_leaf(name, leaf) for name, leaf in files.items()):
        raise ValueError("Each curve file must be a portable .sldcrv leaf named for its feature.")

    joins = [{"name": name, "curves": list(parts)} for parts, name in build.joins]
    profiles = list(build.plan.profiles)
    names = [*imports, tip_name, *(join["name"] for join in joins)]
    if len({name.casefold() for name in names}) != len(names):
        raise ValueError("Boundary input feature names must be distinct.")
    if joins and profiles != [join["name"] for join in joins]:
        raise ValueError("Blunt Boundary profiles must be the joined sections in station order.")

    picks = {}
    for name, leaf in files.items():
        rows = curve_files[leaf].splitlines()
        if len(rows) < 2:
            raise ValueError(f"Expected at least two rows for {name}.")
        if name in guides and rows[-1] != tip_row:
            raise ValueError(f"Guide {name} does not end at the written tip row.")
        if not joins and name in profiles:
            if rows[0] != rows[-1]:
                raise ValueError(f"Closed profile endpoints differ for {name}.")
            picks[name] = _mm_row(rows[0])

    pairs = [dict(pair) for pair in tangent_pairs]
    if ([pair["gated"] for pair in pairs] != [True, True, False]
            or any(type(pair["gated"]) is not bool or pair["first"] == pair["second"]
                   or not {pair["first"], pair["second"]} <= set(guides) for pair in pairs)):
        raise ValueError("Expected two gated tangent pairs and one measured pair on retained guides.")

    direction1 = [{"curve": name} for name in profiles] + [{"point": True}]
    direction2 = [{"curve": name} for name in guides]
    faces, edges, vertices = expected_body(len(joins[0]["curves"]) if joins else 0).values()
    return {
        "format": PLAN_FORMAT,
        "version": 1,
        "units": "mm",
        "frame": deepcopy(tip["frame"]),
        "source": deepcopy(tip["source"]),
        "imports": imports,
        "files": files,
        "joins": joins,
        "tip": xyz,
        "tip_row": tip["row"],
        "tipCoincident": True,
        "picks": picks,
        "ops": [
            {"op": "tangents", "name": "tangents", "pairs": pairs},
            {"op": "boundary", "name": prefix + "tip_boundary", "d1": direction1, "d2": direction2,
             "type": 1, "solid": True, "merge": False, "marks": "indexed", "d1Tan": []},
            {"op": "export", "name": "export", "leaf": "boundary.STEP"},
            {"op": "save", "name": "save", "leaf": "boundary.SLDPRT"},
            {"op": "rebuild", "name": "rebuild", "leaf": "boundary-rebuilt.SLDPRT"},
        ],
        "settings": _settings(len(direction1), len(direction2), prefix),
        "expected_body": {"faces": faces, "edges": edges, "vertices": vertices},
    }
