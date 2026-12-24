"""Build the portable curve bundle for one rounded-tip Boundary."""

from __future__ import annotations

import json
from collections.abc import Mapping
from dataclasses import asdict
from functools import partial
from math import isclose, isfinite
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .. import export, profile, writer
from . import guides, layout, plan
from .law import MorphLaw
from .source import read_source

MANIFEST = "SHA256SUMS.json"
# The sweep compared geometric seam proximity at this limit. Its stricter
# winglet comparison used identical native parameters, unavailable in a
# generic LawStation, whose supplied nodes can be spaced arbitrarily.
SEAM_LIMIT_MM = 1e-5


def _json_bytes(document):
    return (json.dumps(document, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("utf-8")


def _digest_document(document):
    return writer.sha256_hex(_json_bytes(document))


def _record(kind, frame, source):
    return {"format": f"airfoil-converter-{kind}", "version": 1, "units": "mm",
            "frame": frame, "source": source}


def _prepare(law_source, settings, supported):
    if not isinstance(settings, layout.TipSettings):
        settings = layout.TipSettings.from_dict(settings)
    source = read_source(law_source)
    law = MorphLaw.from_source(source, settings.reach_mm, settings.tip_rim_radius_mm)
    if supported and law.sharp_trailing_edge and settings.sharp_steps_short not in (2, 3):
        raise ValueError("k must be 2 or 3; SolidWorks refuses a last profile one step from the tip")
    schedule = layout.plan_layout(law, settings)
    return law, settings, schedule


def plan_tip(law_source, settings, *, supported=False):
    """Calculate the cap schedule and guide fractions without writing files.

    Public tools enable supported to enforce the SolidWorks sharp-tip k rule.
    """
    law, _, schedule = _prepare(law_source, settings, supported)
    return {
        **_record("tip-layout", law.source.frame, law_source.get("source", {})),
        **schedule,
    }


def _wing_input(document, frame):
    if not isinstance(document, Mapping) or document.get("format") != "wing-builder-law-stations":
        raise ValueError("Expected a wing-builder-law-stations document")
    if type(document.get("version")) is not int or document["version"] != 1:
        raise ValueError("Expected wing-builder-law-stations version 1")
    if document.get("units") != "mm":
        raise ValueError("Wing station units must be mm")
    if document.get("frame") != frame:
        raise ValueError("Wing station frame must match the complete cap law source frame")
    source = document.get("source")
    if not isinstance(source, Mapping):
        raise ValueError("Wing stations must carry a source object")
    spans, stations = document.get("s_mm"), document.get("stations")
    if (not isinstance(spans, (list, tuple)) or not isinstance(stations, (list, tuple))
            or len(spans) != len(stations) or not spans):
        raise ValueError("Wing stations need matching nonempty s_mm and stations lists")
    if (any(type(span) not in (int, float) or not isfinite(span) for span in spans)
            or any(b <= a for a, b in zip(spans, spans[1:]))):
        raise ValueError("Wing station s_mm must be finite and strictly increasing from root to tip")
    if "attachment_s_mm" in document:
        attachment = document["attachment_s_mm"]
        # Wing Builder uses this for the winglet-to-wing seam, inboard of the cap.
        if type(attachment) not in (int, float) or not isfinite(attachment):
            raise ValueError("Wing station attachment_s_mm must be finite")
    if any(not isinstance(station, Mapping) for station in stations):
        raise ValueError("Each wing station must be an object")
    return list(spans), list(stations), source


def _drawn_seam(points, skins, parameters, tail_error):
    """Measure each cap skin back to the whole drawn wing spline."""
    from .check import WING_DRAWN_LIMIT_MM

    targets = np.vstack(skins)
    distances, spans = layout.distance_to_polyline_spline(targets, points, with_spans=True)
    if not np.isfinite(distances).all():
        raise ValueError("Could not measure the drawn profile at the cap attachment")
    end_spans = (spans == 0) | (spans == len(points) - 2)

    def worst(indices):
        if not len(indices):
            return None
        index = int(indices[np.argmax(distances[indices])])
        skin, parameter = divmod(index, len(parameters))
        return {
            "value_mm": float(distances[index]),
            "skin": ("upper", "lower")[skin],
            "law_u": float(parameters[parameter]),
            "law_xyz_mm": targets[index].tolist(),
            "from_row": int(spans[index]) + 1,
            "to_row": int(spans[index]) + 2,
        }

    def gate(mask, bar):
        witness = worst(np.flatnonzero(mask))
        return {"worst": witness, "limit_mm": bar,
                "passes": witness is None or witness["value_mm"] <= bar}

    interior = gate(~end_spans, WING_DRAWN_LIMIT_MM)
    # The written section check gives the first and last spans their own
    # tolerance, adding the measured corner displacement to the drawn bar.
    ends = gate(end_spans, WING_DRAWN_LIMIT_MM + tail_error)
    return {
        "worst": worst(np.arange(len(distances))),
        "interior": interior,
        "end_spans": ends,
        "passes": interior["passes"] and ends["passes"],
    }


def _check_wing_seam(raw_station, law, settings):
    """Compare the final placed wing profile with the cap at its s=0 plane."""
    from .check import _place_wing_profile

    placed, _, _ = _place_wing_profile(raw_station, settings.sections_start_at_trailing_edge)
    points = np.array(placed.points)
    origin = guides.to_part(law, law.nose)
    normal = guides.to_direction(law, law.span)
    plane_gaps = np.abs((points - origin) @ normal)
    plane_row = int(np.argmax(plane_gaps))
    plane_error = float(plane_gaps[plane_row])

    u = np.linspace(0.0, 1.0, layout.CAP_SECTION_REFERENCE)
    skins = [guides.to_part(law, law.evaluate(skin, u, 0.0)["P"]) for skin in (law.upper, law.lower)]
    tails = np.array([side[-1] for side in skins])
    wing_tails = points[[0, -1]]
    # Profiles may arrive in either tracing direction. Each of the two
    # actual corners must match a different law endpoint.
    tail_gaps = min((np.linalg.norm(wing_tails - order, axis=1) for order in (tails, tails[::-1])),
                    key=np.max)
    tail_corner = int(np.argmax(tail_gaps))
    tail_error = float(tail_gaps[tail_corner])
    if max(plane_error, tail_error) > SEAM_LIMIT_MM:
        raise ValueError(
            f"The final wing station misses the cap law attachment (plane {plane_error:.9g} mm, "
            f"trailing edge {tail_error:.9g} mm, limit {SEAM_LIMIT_MM:.9g} mm). "
            "Use the wing station and cap law source from the same attachment and part frame."
        )

    distances = np.minimum(*(layout.distance_to_polyline_spline(points, side, 8) for side in skins))
    largest = int(np.argmax(distances))
    contour_error = float(distances[largest])
    if not isfinite(contour_error) or contour_error > SEAM_LIMIT_MM:
        raise ValueError(
            f"The final wing station profile misses the cap law by {contour_error:.9g} mm at profile "
            f"row {largest + 1} (limit {SEAM_LIMIT_MM:.9g} mm). "
            "Use the wing station profile from the same attachment as the cap law source."
        )
    # Extra samples near both ends locate a miss within the shorter spans
    # of cosine-sampled parent profiles.
    end_samples = np.geomspace(1e-9, 0.05, 128)
    drawn_u = np.unique(np.r_[u, end_samples, 1.0 - end_samples])
    drawn_skins = [
        guides.to_part(law, law.evaluate(skin, drawn_u, 0.0)["P"]) for skin in (law.upper, law.lower)
    ]
    reverse = _drawn_seam(points, drawn_skins, drawn_u, tail_error)
    return {
        "forward": {
            "max_error_mm": max(plane_error, tail_error, contour_error),
            "attachment_plane": {"gap_mm": plane_error, "row": plane_row + 1},
            "trailing_edge": {"gap_mm": tail_error, "row": (1, len(points))[tail_corner]},
            "contour": {"gap_mm": contour_error, "row": largest + 1},
            "limit_mm": SEAM_LIMIT_MM,
            "passes": True,
        },
        "reverse": reverse,
        "passes": reverse["passes"],
    }


def _build_law(records, stem, fractions, settings):
    try:
        return profile.build_law(
            [profile.LawStation.from_dict(record) for record in records],
            stem=stem, fractions=fractions, resolution=layout.RESOLUTION,
            sections_start_at_trailing_edge=settings.sections_start_at_trailing_edge,
        )
    except profile.GeometryError as error:
        message = str(error)
        if message.startswith("The guide fraction ") or message.startswith("Guide fractions ") or (
            "successive guide or edge points" in message
        ):
            raise ValueError(f"{message} Try a different tip_rim_radius_mm to move the tip guides.") from error
        raise


def _parent_written_error(law, cap_s, build):
    sections = [curve for curve in build.curves if curve.role == export.ROLE_SECTION][-len(cap_s):]
    errors = []
    for span, section in zip(cap_s, sections):
        rows = writer.curve_bytes(section.points).decode("ascii").splitlines()
        written = np.array([guides.xyz(row) for row in rows[1:-1]])
        reference = layout.cap_section_reference(law, span)
        distances = layout.distance_to_polyline_spline(written, reference, 8)
        errors.append({"s_mm": span, "value": float(distances.max()), "section": section.feature})
    return max(errors, key=lambda error: error["value"])


def _make_stations(law, schedule, wing_records, stem, settings):
    split = partial(profile.split_profile, sections_start_at_trailing_edge=settings.sections_start_at_trailing_edge)
    parent = law.source.guide_parameter == "measured"
    ladder = layout.SAMPLE_LADDER if parent else (layout.RESOLUTION,)
    checks = []
    for samples in ladder:
        cap_records = [layout.cap_station(law, s, split, samples=samples) for s in schedule["cap_s_mm"]]
        records = [*wing_records, *cap_records]
        build = _build_law(records, stem, schedule["fractions"], settings)
        if not parent:
            break
        error = _parent_written_error(law, schedule["cap_s_mm"], build)
        checks.append({"samples_per_skin": samples, "worst": error})
        if error["value"] <= layout.PARENT_SECTION_LIMIT_MM:
            break
    ladder_report = dict(
        steps=checks, max_mm=layout.PARENT_SECTION_LIMIT_MM,
        passes=checks[-1]["worst"]["value"] <= layout.PARENT_SECTION_LIMIT_MM,
    ) if parent else None
    return records, build, samples, ladder_report


def _curve_files(law, build, schedule, specs, pairs, tip_row, settings, stem, section_count):
    raw = {curve.feature: writer.curve_bytes(curve.points) for curve in build.curves}
    last_rows = {
        name: np.array(guides.xyz(raw[name].decode("ascii").splitlines()[-1])) for name in specs
    }
    specs = layout.resolve_guide_specs(law, specs, last_rows, schedule["s_L_mm"], stem=stem)
    targets = guides.guide_targets(law, specs, pairs)
    files, extensions = {}, {}
    for curve in build.curves:
        name = curve.feature
        if name in specs:
            _, skin, fraction, u = specs[name]
            files[curve.filename], extensions[name] = guides.extend_guide(
                name, raw[name], law, skin, fraction, u, schedule["s_L_mm"], targets[name],
                tip_row, section_count, settings=settings, stem=stem,
            )
        elif curve.role in (export.ROLE_SECTION, export.ROLE_SECTION_TE):
            files[curve.filename] = raw[name]
    return files, extensions, specs


def _notes(law, settings):
    notes = []
    if not law.sharp_trailing_edge and law.reach / law.seam_chord < 0.114 - 1e-9:
        notes.append("This blunt cap is shorter than any blunt cap that has built "
                     "(reach below 0.114 of the attachment chord).")
    if law.sharp_trailing_edge and not law.te_vertical:
        notes.append("smooth TE, accepted")
        notes.append("The Boundary can be about 0.01 mm off the written sharp profile.")
    notes.append("This wing and its settings are outside what was measured unless they match a sweep case. "
                 "The sweep covered specific combinations of wing geometry, reach, rim radius and strip width.")
    if (not isclose(settings.tip_rim_radius_mm, 0.4, rel_tol=0, abs_tol=1e-10)
            or not 0.114 - 1e-9 <= law.reach / law.seam_chord <= 0.514 + 1e-9
            or (not law.sharp_trailing_edge and not isclose(law.te_thickness, 0.4, rel_tol=0, abs_tol=1e-5))
            or settings.sigma_steps_at_anchor != layout.CAP_SIGMA_STEPS_AT_ANCHOR):
        notes.append("This build uses geometry or settings outside the measured Wing B range.")
    return notes


def _check_bundle(files, work_dir, law, wing_records, wing_s, schedule, specs, pairs, settings, stem):
    from .check import check_curves

    with TemporaryDirectory(prefix="tip-", dir=work_dir) as temp:
        folder = Path(temp)
        for leaf, data in files.items():
            (folder / leaf).write_bytes(data)
        measured = check_curves(
            folder, law, wing_records, wing_s, schedule["cap_s_mm"],
            guide_specs=specs, tangent_pairs=pairs, guide_parameter_mode=law.source.guide_parameter,
            resolve_guide_parameter=layout.guide_parameter, end_move_mm=settings.end_move_mm,
            last_station_limit_mm=settings.last_station_limit_mm,
            sections_start_at_trailing_edge=settings.sections_start_at_trailing_edge,
            frame=law.source.frame, stem=stem,
        )
    if measured["passes"]:
        return measured
    gates = measured["gates"]
    errors = measured.get("guide_measurement_errors", ())
    if errors:
        reasons = ", ".join(f"{entry['guide']}: {entry['error']}" for entry in errors)
        raise ValueError("Written curve guide measurement failed: " + reasons)
    setup_names = ("counts", "guide_tip_rows", "guide_section_rows")
    setup = [name for name in setup_names if name in gates and not gates[name]["passes"]]
    if setup:
        raise ValueError("Written curve read-back failed: " + ", ".join(setup))
    failures = [name for name, gate in gates.items()
                if not gate["passes"] and name not in measured.get("flags", ())]
    if "successive_steps" in failures:
        raise ValueError("Written curve rows are too close for SolidWorks. "
                         "Try a different reach_mm or tip_rim_radius_mm.")
    if failures:
        raise ValueError("Written curve geometry failed: " + ", ".join(failures) +
                         ". Check the wing station geometry and the tip settings.")
    raise ValueError("Written curve checks did not complete")


def build_tip(name, wing_stations, law_source, settings, *, work_dir, supported=False):
    """Return portable leaf filenames and bytes after checking a scratch write.

    The caller supplies an existing scratch directory and owns publication.
    The returned stations.json combines the original wing stations with the
    generated cap stations for measurement. It is distinct from the input
    wing-builder-law-stations document, which ends at the attachment.
    """
    return _build_outer(name, wing_stations, law_source, settings, work_dir=work_dir, supported=supported)[0]


def _depths_above_0(depths):
    if not depths or any(isinstance(d, bool) or not isinstance(d, (int, float)) or not isfinite(d) or d <= 0
                         for d in depths):
        raise ValueError("inward_offset_mm must be a finite distance above 0 mm")


def build_tip_offset(name, wing_stations, law_source, settings, inward_offset_mm, *, work_dir, supported=False,
                     progress=None, **options):
    """The outer bundle exactly as build_tip writes it, and the bundle of its inner body offset inward by
    inward_offset_mm and ended in its own round closing cap (every curve and feature named "inner_...", plus
    offset-report.json). It is built beside the outer body, in the same part.

    options are bodies.build's: top_seam, starts and reaches (by depth) and nose_radius. Returns (outer files, inner
    files, refusal). A refused offset gives inner files None and the reason; the outer bundle is unaffected. An outer
    bundle that cannot be built raises as build_tip does.
    """
    _depths_above_0([inward_offset_mm])
    files, context = _build_outer(name, wing_stations, law_source, settings, work_dir=work_dir, supported=supported)
    try:
        inner, refusal = _inner_beside(context, files, float(inward_offset_mm), options, progress)
    except Exception as error:   # whatever goes wrong on the inner path leaves the outer bundle standing
        return files, None, f"The inner bundle could not be built: {type(error).__name__}: {error}"
    return files, inner, refusal


def _inner_beside(context, outer_files, d, options, progress):
    from . import bodies, inner_bundle, law_wing, row_skin

    outer, _ = law_wing.outer_wing(context)
    wing = row_skin.OuterWing(outer)
    result = bodies.build(wing, [d], progress=progress, **options)
    if d in result.refused:
        return None, result.refused[d]
    return inner_bundle.body_files(
        wing, result.bodies[d], frame=context["frame"], source=context["provenance"],
        stem=export.wing_base("inner_" + context["name"]), prefix="inner_",
        outer={"outer_manifest_sha256": writer.sha256_hex(outer_files[MANIFEST]), "outer_name": context["name"]}), None


def build_tip_offsets(name, wing_stations, law_source, settings, depths, *, work_dir, supported=False, progress=None,
                      **options):
    """The outer bundle exactly as build_tip writes it, and the set of its inner bodies at depths: a parent manifest and
    a bundle per depth, each built alone in its own part (inner_bundle).

    options are bodies.build's: pairs, top_seam, starts, reaches and nose_radius. Returns (outer files, set files,
    refusal); a refused depth is in the set's manifest, and refusal is why there is no set at all."""
    depths = list(depths)
    _depths_above_0(depths)
    files, context = _build_outer(name, wing_stations, law_source, settings, work_dir=work_dir, supported=supported)
    from . import inner_bundle, law_wing, row_skin

    try:
        outer, data = law_wing.outer_wing(context)
        source = {**context["provenance"], "outer_manifest_sha256": writer.sha256_hex(files[MANIFEST])}
        return files, inner_bundle.build_set(row_skin.OuterWing(outer), data, depths, frame=context["frame"],
                                             source=source, progress=progress, **options), None
    except Exception as error:
        return files, None, f"The inner bodies could not be built: {type(error).__name__}: {error}"


def _build_outer(name, wing_stations, law_source, settings, *, work_dir, supported=False):
    law, settings, schedule = _prepare(law_source, settings, supported)
    frame = law.source.frame
    wing_s, wing_records, provenance = _wing_input(wing_stations, frame)
    if not isinstance(name, str) or not name.strip():
        raise ValueError("Tip name must be a nonempty string")
    stem = export.wing_base(name)
    sharp = law.sharp_trailing_edge
    seam = _check_wing_seam(wing_records[-1], law, settings)
    records, build, samples, ladder = _make_stations(law, schedule, wing_records, stem, settings)
    if any(shape.sharp != sharp for shape in build.shapes):
        raise ValueError("The written sections and cap law disagree about the trailing edge. "
                         "Check the last wing station profile and the cap law source.")

    tip_row = writer.format_points([guides.to_part(law, law.tip_point)]).removesuffix(writer.LINE_ENDING)
    tip = {**_record("tip-point", frame, provenance), "name": "tip_point",
           "row": tip_row, "xyz_mm": guides.xyz(tip_row)}
    specs = layout.guide_specs_for_law(law, schedule["fractions"], schedule["tip_fractions"], stem=stem)
    pairs = layout.tangent_pairs(schedule["tip_fractions"], sharp, stem=stem)
    files, extensions, specs = _curve_files(law, build, schedule, specs, pairs, tip_row,
                                               settings, stem, len(records))
    boundary = plan.boundary_plan(build, files, tip, pairs, guide_names=list(specs))
    files["tip-point.json"] = _json_bytes(tip)
    measured = _check_bundle(files, work_dir, law, wing_records, wing_s, schedule, specs, pairs, settings, stem)

    geometry = {
        **schedule,
        "wing_s_mm": wing_s,
        "build_law_resolution": layout.RESOLUTION,
        "cap_samples_per_skin": samples,
    }
    flags = measured["flags"].copy()
    if not seam["reverse"]["passes"] and "drawn_sections" not in flags:
        flags.append("drawn_sections")
    if ladder and not ladder["passes"]:
        flags.append("parent_section_ladder")
    if settings.last_station_limit_mm > guides.LAST_STATION_LIMIT_MM and not any(
        "allowance" in flag for flag in flags
    ):
        flags.append(f"last_station_limit_mm raised to {settings.last_station_limit_mm:.6g} mm")
    report = {
        **_record("tip-report", frame, provenance),
        "name": stem,
        "passes": True,
        "outcome": "ready",
        "input_sha256": {
            "wing_stations": _digest_document(wing_stations),
            "law_source": _digest_document(law_source),
            "settings": _digest_document(asdict(settings)),
        },
        "settings": asdict(settings),
        "geometry": geometry,
        "law": schedule["law"],
        "notes": _notes(law, settings),
        "flags": flags,
        "guide_extensions": extensions,
        "written_curves": measured,
        "wing_seam": seam,
    }
    if ladder is not None:
        report["parent_section_ladder"] = ladder
    if "station_model" in wing_stations:
        report["station_model"] = wing_stations["station_model"]
    files["stations.json"] = _json_bytes({
        **_record("tip-stations", frame, provenance), **geometry, "stations": records,
    })
    files["boundary-plan.json"] = _json_bytes(boundary)
    files["tip-report.json"] = _json_bytes(report)
    files[MANIFEST] = _json_bytes({leaf: writer.sha256_hex(data) for leaf, data in files.items()})
    context = {
        "name": stem, "law": law, "settings": settings, "schedule": schedule, "build": build,
        "wing_count": len(wing_records), "wing_s": wing_s, "frame": frame, "provenance": provenance,
        "input_sha256": report["input_sha256"], "attachment_s_mm": wing_stations.get("attachment_s_mm"),
    }
    return files, context
