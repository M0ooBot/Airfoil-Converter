"""The inner body's bundle: every section of the outer tip bundle offset inward by d, as its own Boundary.

The geometry is tip.offset's. This module writes it in today's bundle format with every name prefixed "inner_",
measures what was written against the outer skin model, and reports it in offset-report.json.
"""

from __future__ import annotations

import math

import numpy as np

from .. import export, profile, swloft, writer
from .. import geometry as g
from ..export import ROLE_SECTION, ROLE_SECTION_JOINED, ROLE_SECTION_LOWER, ROLE_SECTION_UPPER, Curve
from ..wing import guide_tag
from . import layout, offset, plan
from .build import MANIFEST, _json_bytes, _record
from .guides import xyz

PREFIX = "inner_"
OFFSET_REPORT = "offset-report.json"
OFFSET_FORMAT = "airfoil-converter-tip-offset-report"
# The written inner sections must hold the wall to d within this (spec acceptance).
WALL_LIMIT_MM = 0.005
# A written point this close to a corner the trimming left is in its trim zone, where the wall may run thick.
TRIM_ZONE_MM = 0.25
# The Wing tab's offset wing starts its surface guides at 2 % (wing.OFFSET_GUIDES_FROM); these keep the outer's.
NOTES = (
    "The inner sections are the outer bundle's sections offset by the true 3D distance d to the outer skin model "
    "(wing: sections and dense guides as drawn; cap: the cap law) and trimmed where the offsets cross.",
    "Every inner section is written in two halves cut at its foremost point and joined, as the Wing tab writes an "
    "offset wing; the Boundary takes the joined curves.",
    "The inner guides keep the outer bundle's chord fractions, 1 % included; the Wing tab starts an offset wing's "
    "guides at 2 % because SolidWorks would not loft through all of them near a creased nose.",
    "Whether SolidWorks' Boundary accepts the creased inner sections and the closing inner end is untested.",
)


def _station_record(plane, outline):
    split = profile.split_profile(outline.tolist(), sections_start_at_trailing_edge=True)
    nose_x, nose_y = split.nose
    angle = math.radians(split.angle)
    a, b = plane.a, plane.b
    return {
        "leading_edge": (plane.origin + nose_x * a + nose_y * b).tolist(),
        "chord_direction": (math.cos(angle) * a + math.sin(angle) * b).tolist(),
        "up_direction": (-math.sin(angle) * a + math.cos(angle) * b).tolist(),
        "chord": float(split.chord),
        "twist": 0.0,
        "pivot": 0.0,
        "profile": outline.tolist(),
    }


def _guide_names(stem, fractions, tip_fractions):
    upper_tip, lower_tip = tip_fractions
    names = [f"{stem}_le"]
    for side, unused in (("upper", lower_tip), ("lower", upper_tip)):
        names += [f"{stem}_" + guide_tag(side, f) for f in sorted(fractions) if f != unused]
    return names + [f"{stem}_te"]


def _halves(build, stem):
    """The law build with every closed section cut at its foremost point into upper and lower halves."""
    nose_at = (len(build.sections[0].points) - 1) // 2
    sections = [curve for curve in build.curves if curve.role == ROLE_SECTION]
    curves, joins = [], []
    for number, (curve, placed) in enumerate(zip(sections, build.sections), start=1):
        nose = tuple(placed.points[nose_at])
        body = list(curve.points)
        cut = body.index(nose)
        names = [export.wing_feature_name(stem, role, 1, number) for role in (ROLE_SECTION_UPPER, ROLE_SECTION_LOWER)]
        curves.append(Curve(ROLE_SECTION_UPPER, body[:cut + 1], False, names[0], names[0] + ".sldcrv"))
        curves.append(Curve(ROLE_SECTION_LOWER, body[cut:], False, names[1], names[1] + ".sldcrv"))
        joins.append((tuple(names), export.wing_feature_name(stem, ROLE_SECTION_JOINED, 1, number)))
    guides = [curve for curve in build.curves if curve.role != ROLE_SECTION]
    loft = swloft.LoftPlan(name=build.plan.name, profiles=tuple(name for _, name in joins), guides=build.plan.guides)
    return profile.LawBuild(curves=curves + guides, joins=joins, plan=loft, sections=build.sections,
                            shapes=build.shapes)


def _rows(data):
    return np.array([xyz(row) for row in data.decode("ascii").splitlines()])


def _stats(values, where):
    values = np.asarray(values, float)
    lo, hi = int(np.argmin(values)), int(np.argmax(values))
    return {
        "min_mm": float(values[lo]), "max_mm": float(values[hi]),
        "p1_mm": float(np.percentile(values, 1)), "p99_mm": float(np.percentile(values, 99)),
        "count": int(len(values)), "min_at": where(lo), "max_at": where(hi),
    }


class InnerModel:
    """The inner body as drawn, sections and dense guides, for the between-section readings."""

    def __init__(self, build):
        points = np.array([section.points for section in build.sections])
        self.surface = offset.RowSurface(points)
        self.nose_at = (points.shape[1] - 1) // 2
        self.x = np.asarray(build.shapes[0].x)
        from scipy.spatial import cKDTree

        sigmas = np.concatenate([k + np.arange(8) / 8 for k in range(self.surface.K - 1)] + [[self.surface.K - 1]])
        rows = np.arange(self.surface.M, dtype=float)
        self.cloud = np.vstack([self.surface.sample(s, rows) for s in sigmas])
        self.labels = np.vstack([np.column_stack([rows, np.full(len(rows), s)]) for s in sigmas])
        self.tree = cKDTree(self.cloud)

    def describe(self, t, sigma):
        t = float(t)
        side = "upper" if t <= self.nose_at else "lower"
        i = int(round(self.nose_at - t)) if side == "upper" else int(round(t - self.nose_at))
        return {"side": side, "chord_fraction": float(self.x[min(max(i, 0), len(self.x) - 1)]),
                "sigma": float(sigma)}

    def distance(self, points, seeds=4):
        points = np.atleast_2d(points)
        gaps, near = self.tree.query(points, k=16)
        best = np.full(len(points), np.inf)
        where = np.zeros((len(points), 2))
        bounds = ((0.0, self.surface.M - 1.0), (0.0, self.surface.K - 1.0))

        def evaluate(t, s):
            e = self.surface.evaluate(t, s)
            return e["X"], e["Xt"], e["Xs"], e["Xtt"], e["Xts"], e["Xss"]

        for rank in range(min(seeds, near.shape[1])):
            pick = rank * 4
            seed = self.labels[near[:, pick]]
            for lo in range(0, len(points), 1024):
                sl = slice(lo, lo + 1024)
                a, b, dist, _ = offset._newton_foot(evaluate, points[sl], seed[sl, 0], seed[sl, 1], bounds)
                better = dist < best[sl]
                best[sl] = np.where(better, dist, best[sl])
                where[sl] = np.where(better[:, None], np.column_stack([a, b]), where[sl])
        return best, where


def _sections_where(geometry):
    def at(index):
        section = geometry["sections"][index]
        return {"section": index + 1, "kind": section["kind"], "outer_station": section["station"],
                "cap_s_mm": section["cap_s_mm"]}
    return at


def _readings(geometry, build, files, joins, d, progress):
    """Wall at every written inner section point and between sections, both directions."""
    skin = geometry["skin"]
    note = progress or (lambda message: None)
    # every written section point, per section
    written, owner = [], []
    for number, (parts, _) in enumerate(joins):
        rows = np.vstack([_rows(files[name + ".sldcrv"]) for name in parts])
        written.append(rows)
        owner += [number] * len(rows)
    written = np.vstack(written)
    owner = np.array(owner)
    measured = skin.distance(written)
    wall = measured["distance"]
    corners = np.array([section["plane"].to_3d(np.array(c["xy"]))
                        for section in geometry["sections"] for c in section["corners"]]
                       or np.zeros((0, 3)))
    corner_owner = np.array([n for n, section in enumerate(geometry["sections"]) for _ in section["corners"]])
    in_zone = np.zeros(len(written), bool)
    for n in range(len(geometry["sections"])):
        here = owner == n
        mine = corners[corner_owner == n] if len(corners) else corners
        if len(mine):
            gap = np.linalg.norm(written[here][:, None, :] - mine[None], axis=2).min(axis=1)
            in_zone[here] = gap <= TRIM_ZONE_MM
    error = wall - d
    outside = np.abs(error) <= WALL_LIMIT_MM
    inside = error >= -WALL_LIMIT_MM
    ok = np.where(in_zone, inside, outside)
    section_at = _sections_where(geometry)

    def written_at(i):
        return {**section_at(int(owner[i])), "xyz_mm": written[i].tolist(), "trim_zone": bool(in_zone[i])}

    per_section = []
    for n in range(len(geometry["sections"])):
        here = (owner == n) & ~in_zone
        per_section.append({"worst_mm": float(np.abs(error[here]).max()) if here.any() else 0.0,
                            "passes": bool(ok[owner == n].all())})
    at_sections = {
        **_stats(wall, written_at),
        "per_section": per_section,
        "limit_mm": WALL_LIMIT_MM,
        "trim_zone_mm": TRIM_ZONE_MM,
        "points_in_trim_zones": int(in_zone.sum()),
        "worst_outside_trim_zones_mm": float(np.abs(error[~in_zone]).max()) if (~in_zone).any() else None,
        "failing_points": int((~ok).sum()),
        "passes": bool(ok.all()),
    }
    note("wall at the written sections")
    # between sections: the inner model halfway between each pair of inner sections, every row
    model = InnerModel(build)
    rows = np.arange(model.surface.M, dtype=float)
    mids = np.vstack([model.surface.sample(k + 0.5, rows) for k in range(model.surface.K - 1)])
    mid_owner = np.repeat(np.arange(model.surface.K - 1), len(rows))
    mid_rows = np.tile(rows, model.surface.K - 1)
    forward = skin.distance(mids)["distance"]

    def mid_at(i):
        k = int(mid_owner[i])
        return {"between_sections": [k + 1, k + 2], **_sections_where(geometry)(k),
                **model.describe(mid_rows[i], k + 0.5)}

    between = _stats(forward, mid_at)
    note("wall between the inner sections")
    # reverse: the outer skin, wing model halfway between its stations and the cap law, to the inner model
    wing = geometry["wing"]
    outer_rows = np.arange(wing.surface.M, dtype=float)
    seam = int(round(skin.seam_sigma))
    outer_wing = np.vstack([wing.surface.sample(k + 0.5, outer_rows[::2]) for k in range(seam)])
    cap = geometry["cap"]
    u = np.linspace(0.0, 1.0, 121)
    ss = np.linspace(0.0, geometry["tip"]["s_mm"], 41)
    U, S = np.meshgrid(u, ss)
    outer_cap = np.vstack([cap.evaluate(side, U.ravel(), S.ravel())["X"] for side in (0, 1)])
    reverse_wing, rw_where = model.distance(outer_wing)
    reverse_cap, rc_where = model.distance(outer_cap)

    def rev_wing_at(i):
        k = i // len(outer_rows[::2])
        return {"outer_stations": [k + 1, k + 2], **model.describe(*rw_where[i])}

    def rev_cap_at(i):
        side, j = divmod(i, U.size)
        return {"outer_cap_skin": ("upper", "lower")[side], "u": float(U.ravel()[j]), "cap_s_mm": float(S.ravel()[j]),
                **model.describe(*rc_where[i])}

    note("wall from the outer skin")
    touches = float(min(wall.min(), forward.min()))
    return {
        "at_written_sections": at_sections,
        "between_sections": {**between, "model": "inner sections and dense guides, halfway between sections"},
        "from_outer_wing": {**_stats(reverse_wing, rev_wing_at),
                            "note": "outer wing model halfway between its stations to the inner model; thick in the "
                                    "trailing-edge and nose trim zones by construction"},
        "from_outer_cap": {**_stats(reverse_cap, rev_cap_at),
                           "note": "outer cap law out to the inner tip's span to the inner model"},
        "touches_or_crosses": bool(touches <= 0.0),
        "least_wall_mm": touches,
    }


def _check_written(files, halves, guides, tip_row, geometry):
    checks = {}
    planarity = []
    for (parts, name), section in zip(halves.joins, geometry["sections"]):
        rows = np.vstack([_rows(files[p + ".sldcrv"]) for p in parts])
        planarity.append(float(np.abs((rows - section["plane"].origin) @ section["plane"].n).max()))
        upper, lower = (files[p + ".sldcrv"].splitlines() for p in parts)
        if upper[-1] != lower[0] or upper[0] != lower[-1]:
            raise offset.OffsetRefusal(f"The halves of {name} do not meet at the nose and trailing edge")
    checks["profile_planarity_mm"] = max(planarity)
    steps = []
    for name in guides:
        rows = files[name + ".sldcrv"].splitlines()
        if rows[-1] != tip_row.encode("ascii") or len(rows) != len(halves.joins) + 1:
            raise offset.OffsetRefusal(f"Guide {name} does not run through every inner section to the tip")
        pts = _rows(files[name + ".sldcrv"])
        steps.append(float(np.linalg.norm(np.diff(pts, axis=0), axis=1).min()))
    checks["guide_min_step_mm"] = min(steps)
    checks["min_step_limit_mm"] = g.MIN_STEP
    checks["passes"] = checks["guide_min_step_mm"] >= g.MIN_STEP
    return checks


def _seam_reading(readings, geometry):
    """The wall at the written points of the last wing section and the first cap section, where the skin model
    hands over from the wing model to the cap law."""
    kinds = [s["kind"] for s in geometry["sections"]]
    seam = kinds.index("cap")
    worst = readings["at_written_sections"]["per_section"]
    pair = [worst[seam - 1], worst[seam]]
    return {"sections": [seam, seam + 1], "worst_mm": max(p["worst_mm"] for p in pair),
            "limit_mm": WALL_LIMIT_MM, "passes": all(p["passes"] for p in pair),
            "note": "largest |wall - d| outside trim zones at the written points of the seam section (wing model) and "
                    "the first cap section (cap law), each measured on the whole outer skin"}


def build_inner(context, outer_files, d, *, progress=None):
    """Files of the inner bundle (leaf name to bytes), or OffsetRefusal saying why there is none."""
    d = float(d)
    law, schedule, outer = context["law"], context["schedule"], context["build"]
    frame, provenance = context["frame"], context["provenance"]
    stem = export.wing_base(PREFIX + context["name"])
    geometry = offset.inner_geometry(law, schedule, outer, context["wing_count"], d, progress=progress)
    fractions = list(schedule["fractions"])
    tip_fractions = list(schedule["tip_fractions"])
    tip3 = geometry["tip"]["xyz_mm"]
    tip_row = writer.format_points([tuple(tip3)]).removesuffix(writer.LINE_ENDING)
    dropped_end = []
    while True:
        records = [_station_record(section["plane"], section["outline"]) for section in geometry["sections"]]
        try:
            build = profile.build_law([profile.LawStation.from_dict(r) for r in records], stem=stem,
                                      fractions=fractions, resolution=layout.RESOLUTION,
                                      sections_start_at_trailing_edge=True)
        except profile.GeometryError as error:
            if geometry["sections"][-1]["kind"] != "end":
                raise offset.OffsetRefusal(f"The inner sections cannot be written: {error}") from error
            dropped_end.append({"cap_s_mm": geometry["sections"].pop()["cap_s_mm"], "reason": str(error)})
            continue
        if not all(shape.sharp for shape in build.shapes):
            raise offset.OffsetRefusal("An inner section came out with a blunt trailing edge")
        guides = _guide_names(stem, fractions, tip_fractions)
        by_name = {curve.feature: curve for curve in build.curves}
        tail = [np.linalg.norm(np.array(by_name[n].points[-1]) - tip3) for n in guides]
        if min(tail) < g.MIN_STEP and geometry["sections"][-1]["kind"] == "end":
            dropped_end.append({"cap_s_mm": geometry["sections"].pop()["cap_s_mm"],
                                "reason": f"a guide row {min(tail):.4g} mm from the tip point"})
            continue
        if min(tail) < g.MIN_STEP:
            raise offset.OffsetRefusal("The last inner section lies within MIN_STEP of the inner tip point")
        break
    halves = _halves(build, stem)
    files = {}
    for curve in halves.curves:
        if curve.role in (ROLE_SECTION_UPPER, ROLE_SECTION_LOWER):
            files[curve.filename] = writer.curve_bytes(curve.points)
        elif curve.feature in guides:
            files[curve.filename] = writer.curve_bytes(list(curve.points) + [tuple(tip3)])
    tip = {**_record("tip-point", frame, provenance), "name": PREFIX + "tip_point", "row": tip_row,
           "xyz_mm": xyz(tip_row)}
    pairs = layout.tangent_pairs(tip_fractions, True, stem=stem)
    boundary = plan.boundary_plan(halves, files, tip, pairs, guide_names=guides, prefix=PREFIX)
    files["tip-point.json"] = _json_bytes(tip)
    checks = _check_written(files, halves, guides, tip_row, geometry)
    readings = _readings(geometry, build, files, halves.joins, d, progress)
    if readings["touches_or_crosses"]:
        raise offset.OffsetRefusal(
            f"The inner body touches or crosses the outer skin (least wall {readings['least_wall_mm']:.6g} mm)")
    seam = _seam_reading(readings, geometry)
    creases = [
        {"section": n + 1, "kind": s["kind"], "outer_station": s["station"], "cap_s_mm": s["cap_s_mm"],
         "where": c["where"], "turn_deg": c["turn_deg"], "xyz_mm": s["plane"].to_3d(np.array(c["xy"])).tolist()}
        for n, s in enumerate(geometry["sections"]) for c in s["corners"] if c["where"] != "tail"
    ]
    tails = [c["turn_deg"] for s in geometry["sections"] for c in s["corners"] if c["where"] == "tail"]
    flags = []
    if creases:
        flags.append("creased_nose")
    if any(sum(c["where"] == "nose" for c in s["corners"]) > 1 for s in geometry["sections"]):
        flags.append("double_nose_crease")
    if not readings["at_written_sections"]["passes"]:
        flags.append("written_wall")
    if not checks["passes"]:
        flags.append("guide_min_step")
    sections_table = [
        {"section": n + 1, "kind": s["kind"], "outer_station": s["station"], "cap_s_mm": s["cap_s_mm"],
         "chord_mm": records[n]["chord"], "corners": [{k: c[k] for k in ("where", "turn_deg")} for c in s["corners"]],
         "foot_span": list(s["foot_span"])}
        for n, s in enumerate(geometry["sections"])
    ]
    outer_manifest = writer.sha256_hex(outer_files[MANIFEST])
    offset_report = {
        **_record("tip-offset-report", frame, provenance),
        "format": OFFSET_FORMAT,
        "name": stem,
        "inward_offset_mm": d,
        "outer_manifest_sha256": outer_manifest,
        "outer_name": context["name"],
        "model": {
            "wing": "outer sections as written plus a natural cubic through every point index along the span "
                    "(dense guides, chord length); sections at a common station parameter are natural cubics "
                    "by chord length",
            "cap": "the outer cap law (MorphLaw.evaluate)",
            "strip": "straight lines between the blunt trailing-edge corners" if not law.sharp_trailing_edge
                     else None,
            "valid_tolerance_mm": offset.VALID_TOLERANCE_MM,
            "cross_model_tolerance_mm": offset.CROSS_MODEL_TOLERANCE_MM,
        },
        "sections": sections_table,
        "section_count": len(geometry["sections"]),
        "dropped": geometry["dropped"] + [{"kind": "end", **x} for x in dropped_end],
        "creases": creases,
        "trailing_edge": {"kind": "sharp", "turn_deg_range": [min(tails), max(tails)] if tails else None},
        "tip": {**{k: v for k, v in geometry["tip"].items() if k != "xyz_mm"}, "xyz_mm": xyz(tip_row),
                "found": "bisection along the cap span for the last plane holding an inner section; the tip is "
                         "the middle of that plane's section"},
        "wall": readings,
        "seam": seam,
        "written_curves": checks,
        "flags": flags,
        "refusals": [],
        "notes": list(NOTES),
    }
    report = {
        **_record("tip-report", frame, provenance),
        "name": stem,
        "passes": True,
        "outcome": "ready",
        "input_sha256": context["input_sha256"],
        "settings": {"inward_offset_mm": d},
        "geometry": {"section_count": len(geometry["sections"]), "fractions": fractions,
                     "tip_fractions": tip_fractions, "build_law_resolution": layout.RESOLUTION},
        "notes": list(NOTES),
        "flags": flags,
        "written_curves": checks,
        "offset_report": OFFSET_REPORT,
        "outer_manifest_sha256": outer_manifest,
    }
    files["stations.json"] = _json_bytes({**_record("tip-stations", frame, provenance),
                                          "inward_offset_mm": d, "stations": records})
    files["boundary-plan.json"] = _json_bytes(boundary)
    files["tip-report.json"] = _json_bytes(report)
    files[OFFSET_REPORT] = _json_bytes(offset_report)
    files[MANIFEST] = _json_bytes({leaf: writer.sha256_hex(data) for leaf, data in files.items()})
    return files
