"""Step 0 of design/INNER-BODIES.md: one S3F inner body as a bundle swboundary can build alone in a new part.

The body is the starboard half from the centreline: the true offset of every outer section, then the round closing
cap (the true offset section at each height, shrunk inside itself by k = sqrt(1 - (h / R)^3) about 50 % chord), its
guides ending on one tip point. Everything about the wing is read from the FW-v1 repo, which is never written to.

    python design/inner-bodies/spike/build_spike.py <FW-v1 repo> in250 --out <new folder>

Needs numpy and scipy. No SolidWorks is called.
"""

from __future__ import annotations

import argparse
import contextlib
import json
import math
import sys
import tempfile
import time
from hashlib import sha256
from pathlib import Path
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "src"))

from airfoil_converter import export, geometry, profile, swboundary, swloft, writer  # noqa: E402
from airfoil_converter.export import (ROLE_SECTION_JOINED, ROLE_SECTION_LOWER, ROLE_SECTION_UPPER,  # noqa: E402
                                      Curve)
from airfoil_converter.tip import inner, offset, plan  # noqa: E402
from airfoil_converter.tip.build import MANIFEST, _json_bytes, _record  # noqa: E402

STUDY = "designs/flying-wing-1/studies/s3f"
MASTER = "cad/master/s3f"
NOSE = 240                        # S3F profiles are 2 x 241 points, upper trailing edge to nose to lower trailing edge
# Guide fractions on each skin: S3F's own, with 47.5 and 50 % moved to 45 and 55 %. The cap closes at 50 %, and a
# guide there would run up the crest and turn square into the tip within a hundredth of a millimetre.
FRACTIONS = (0.01, 0.02, 0.035, 0.05, 0.075, 0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.45, 0.55, 0.60, 0.75, 0.90, 0.95)
STEP_MM = 0.011                   # no two written rows closer than this (the outer S3F curves' own limit)
WALL_MM = 0.005
STATION_GAP_MM = 2.5              # sections between the last outer station used and the cap start
# Heights in the cap at s = sqrt(1 - h / R), about 1 mm apart: every guide has a row at each. Only those up to the
# setting cap_sections_up_to (a fraction of the reach) also get a section. Above that the guides alone shape the cap:
# SolidWorks refused in250 with five or more of these nine sections beside the 36 guides, and built it with three.
CAP_LEVELS = np.array([0.95, 0.90, 0.84, 0.78, 0.71, 0.64, 0.56, 0.46, 0.34])
REFINE_PASSES = 4
FRAME = {"from": "FW-v1 S3F (-X starboard, +Y up, +Z forward, mm)",
         "to": "part (SolidWorks XYZ, mm; Front plane = XY, Top = XZ, Right = YZ)",
         "matrix": np.eye(3).tolist(), "origin_mm": [0.0, 0.0, 0.0]}


# ---------------------------------------------------------------- the outer wing
class RowSkin(offset.OuterSkin):
    """OuterSkin of a wing given only as rows, its cap included: one wing patch and its blunt strip, no cap law."""

    def __init__(self, wing):
        from scipy.spatial import cKDTree

        surface = wing.surface
        self.wing, self.blunt = wing, True
        self.seam_sigma, self.root_sigma = surface.K - 1.0, -0.5
        self.cap = SimpleNamespace(reach=1.0, chord=np.array([0.0, 0.0, -1.0]))     # aft, for the strip's inside
        sigmas = [np.array([-0.5, -0.25])]
        for k in range(surface.K - 1):
            gap = np.linalg.norm(surface.points[k + 1, wing.nose_at] - surface.points[k, wing.nose_at])
            n = max(2, math.ceil(gap / 0.5))
            sigmas.append(k + np.arange(n) / n)
        sigmas = np.concatenate([*sigmas, [surface.K - 1.0]])
        rows = np.arange(surface.M, dtype=float)
        kind = np.where(rows <= wing.nose_at, self.WING_UPPER, self.WING_LOWER)
        clouds = [surface.sample(s, rows) for s in sigmas]
        labels = [np.column_stack([kind, rows, np.full(surface.M, s)]) for s in sigmas]
        corners = surface.rows_at(sigmas, which=[0, surface.M - 1])[0]
        for lam in np.linspace(0.0, 1.0, 9):
            clouds.append((1 - lam) * corners[:, 0] + lam * corners[:, 1])
            labels.append(np.column_stack([np.full(len(sigmas), self.WING_STRIP), np.full(len(sigmas), lam), sigmas]))
        self.cloud, self.labels = np.vstack(clouds), np.vstack(labels)
        self.tree = cKDTree(self.cloud)


class Wing:
    """S3F's starboard half: the stations its master Boundary was built from, then every archived cap ring."""

    def __init__(self, repo, settings):
        self.repo, self.pinned, self.sources = repo, settings["fw_v1_sha256"], {}
        profiles = json.loads(self.read(f"{MASTER}/curve-plan.json"))["profiles"]
        sections, rings = (json.loads(self.read(f"{STUDY}/{leaf}")) for leaf in ("sections.json", "caprings.json"))
        end_station = settings["end_station"]
        rows, self.planes, self.names = [], [], []

        def add(name, row):
            xy = np.asarray(row["profile"]) * row["chord_mm"]
            nose, a, b = (np.asarray(row[key], float) for key in ("le_mm", "chord_axis", "up_axis"))
            rows.append(nose + np.outer(xy[:, 0], a) + np.outer(xy[:, 1], b))
            self.planes.append(offset.Plane(nose, a, b))
            self.names.append(name)

        for name in profiles:
            family, number = name.split("_s")
            if family != "cap":
                add(name, sections["wing" if family == "wing" else "fin_right"][int(number)][1])
        for n, (_, ring) in enumerate(rings):
            if ring["chord_mm"] > 6.0:                  # the last rings shrink to nothing; the bodies end far below
                add(f"ring_{n:02d}", ring)
        self.patch = offset.WingPatch(np.array(rows), NOSE)
        self.skin = RowSkin(self.patch)
        # The straight winglet: every plane from end_station out is parallel; heights run square to them.
        self.last = self.names.index(end_station)
        base = self.planes[self.last]
        outboard = self.planes[-1].origin - base.origin
        self.up = base.n if base.n @ outboard > 0 else -base.n
        self.origin = base.origin
        self.heights = np.array([(p.origin - base.origin) @ self.up for p in self.planes[self.last:]])
        tilt = max(offset._angle(p.n, base.n) for p in self.planes[self.last:])
        if tilt > 1e-6:
            raise ValueError(f"The winglet's planes past {end_station} are not parallel ({tilt:.3g} deg)")

    def read(self, path):
        """A file of the FW-v1 repo, refused unless it is the one spike.json pins."""
        data = (self.repo / path).read_bytes()
        found = self.sources[path] = sha256(data).hexdigest()
        if found != self.pinned.get(path):
            raise ValueError(f"{path} is not the file spike.json pins (SHA-256 {found}, pinned "
                             f"{self.pinned.get(path)}). If S3F changed on purpose, the cap starts and reaches need "
                             "working out again before the new hashes go in.")
        return data

    def station(self, k, d):
        return self._offset(self.planes[k], float(k), d, name=self.names[k])

    def at_height(self, h, d):
        """The true inner section on the plane h above the end station."""
        sigma = float(np.interp(h, self.heights, np.arange(len(self.heights)))) + self.last
        k = min(int(sigma), len(self.planes) - 2)
        p, q, f = self.planes[k], self.planes[k + 1], sigma - k
        origin = (1 - f) * p.origin + f * q.origin
        origin = origin + (h - (origin - self.origin) @ self.up) * self.up
        a = (1 - f) * p.a + f * q.a
        a = a - (a @ self.up) * self.up
        normal = self.planes[self.last].n
        return self._offset(offset.Plane(origin, a, np.cross(normal, a)), sigma, d, height=h)

    def between(self, first, second, d):
        plane, _, start = offset_between(first, second)
        return self._offset(plane, start, d, refined=True)

    def _offset(self, plane, start, d, **tags):
        result = offset.inner_section(self.patch, plane, d, start, self.skin)
        if result is None:
            raise offset.OffsetRefusal(f"No inner section at {tags} with an offset of {d:g} mm")
        if result["blunt"]:
            raise offset.OffsetRefusal(f"The inner trailing edge stays blunt at {tags}")
        return {"kind": "wing", "station": None, "cap_s_mm": None, "plane": plane, "start": start, **tags, **result}


def offset_between(first, second):
    return inner._interpolated_plane({**first, "kind": "wing"}, {**second, "kind": "wing"}, None)


# ---------------------------------------------------------------- the closing cap
class Cap:
    def __init__(self, wing, d, start_y, reach, close_at):
        self.wing, self.d, self.reach, self.close_at = wing, d, reach, close_at
        self.start = (start_y - wing.origin[1]) / wing.up[1]
        self._true = {}

    def true(self, s):
        """The true inner section and its frame at s = sqrt(1 - h / R): 1 at the start plane, 0 at the tip."""
        if s not in self._true:
            section = self.wing.at_height(self.start + self.reach * (1 - s * s), self.d)
            self._true[s] = section, inner._section_frame(section)
        return self._true[s]

    def factor(self, s):
        return math.sqrt(max(0.0, 1 - (1 - s * s) ** 3))

    def centre(self, s):
        """The point the section shrinks about: on the camber line at close_at of the chord."""
        points, _ = inner._lens_points(self.true(s)[0], {"u": ("upper", self.close_at), "l": ("lower", self.close_at)})
        return 0.5 * (points["u"] + points["l"])

    def section(self, s):
        section = dict(self.true(s)[0])
        k, centre, plane = self.factor(s), self.centre(s), section["plane"]
        section["points"] = centre + k * (np.asarray(section["points"]) - centre)
        section["outline"] = plane.to_2d(section["points"])
        section["corners"] = [{**c, "xyz": (centre + k * (np.asarray(c["xyz"]) - centre)).tolist()}
                              for c in section["corners"]]
        for corner in section["corners"]:
            corner["xy"] = plane.to_2d(np.array(corner["xyz"])).tolist()
        section.update(kind="cap", cap_s_mm=self.reach * (1 - s * s), closing_factor=k)
        return section

    def guide_rows(self, s, keys):
        """Where each guide crosses the cap at s."""
        section, frame = self.true(s)
        points, _ = inner._lens_points(section, {key: key for key in keys if isinstance(key, tuple)})
        points["le"], points["te"] = frame["nose"], frame["P"][0]
        k, centre = self.factor(s), self.centre(s)
        return {key: centre + k * (points[key] - centre) for key in keys}

    @property
    def tip(self):
        return self.centre(0.0)


# ---------------------------------------------------------------- the body
def wall_at(skin, points, d):
    return np.concatenate([skin.distance(points[i:i + 20000])["distance"] for i in range(0, len(points), 20000)]) - d


def between_walls(wing, drawn, d):
    """The drawn body's wall error a quarter, half and three quarters of the way between its sections."""
    model = inner.InnerModel(drawn)
    points, gap = [], []
    for surface in model.halves:
        rows = np.arange(surface.M, dtype=float)
        for k in range(surface.K - 1):
            for f in (0.25, 0.5, 0.75):
                points.append(surface.sample(k + f, rows))
                gap.append(np.full(surface.M, k))
    return wall_at(wing.skin, np.vstack(points), d), np.concatenate(gap)


def region(wing, section):
    if section["kind"] == "cap":
        return "cap"
    x, sigma = -section["plane"].origin[0], section["start"]
    if x <= 75.0:
        return "centre"
    if sigma <= wing.names.index("wing_s101"):
        return "panel"
    return "wing to fin" if sigma <= wing.names.index("fin_s020") else "bend" if sigma <= wing.last else "winglet"


def spread(values, labels):
    return {str(name): {"min_mm": float(values[labels == name].min()), "max_mm": float(values[labels == name].max())}
            for name in dict.fromkeys(labels.tolist())}


def outer_arrival(wing):
    """The outer S3F guides' own largest turn near their tip, the limit the inner guides are held to."""
    paths = sorted(path for path in wing.pinned if path.startswith(f"{MASTER}/curves/boundary_guide_"))
    return inner.guide_arrival({Path(path).stem: inner._rows(wing.read(path)) for path in paths}, wing.up)


@contextlib.contextmanager
def minimum_step(mm):
    """The Converter's least step between written rows, which draw_section thins to, set to mm and put back after."""
    before = geometry.MIN_STEP
    geometry.MIN_STEP = mm
    try:
        yield
    finally:
        geometry.MIN_STEP = before


def written_sections(halves, guides, names, up):
    """The body as its written curves give it, for inner.InnerModel: every section, then on toward the tip the guides'
    rows at each height past the last section, taken as a section drawn through its 36 points. It ends where the first
    guide runs out of rows, some hundredths of a millimetre below the tip.

    halves are the written (upper, lower) rows of each section, guides the written rows of each guide feature."""
    sides = {"upper": ["te", *(("upper", f) for f in reversed(FRACTIONS)), "le"],
             "lower": ["le", *(("lower", f) for f in FRACTIONS), "te"]}
    out = []
    for n, rows in enumerate(halves):
        item = {"upper": rows[0], "lower": rows[1], "anchors": {}}
        for side, keys in sides.items():           # the guide points are the model's anchors along the section
            inside = [int(np.flatnonzero((item[side] == guides[names[key][0]][n]).all(1))[0]) for key in keys[1:-1]]
            item["anchors"][side] = [0, *inside, len(item[side]) - 1]
        out.append(item)
    for n in range(len(halves), min(len(rows) for rows in guides.values()) - 1):
        item = {side: np.array([guides[names[key][0]][n] for key in keys]) for side, keys in sides.items()}
        if np.ptp(np.vstack([item["upper"], item["lower"]]) @ up) > 1e-3:
            break                                  # a guide skipped a row: past here the rows are not one height
        out.append({**item, "anchors": {side: list(range(len(keys))) for side, keys in sides.items()}})
    return out


def build(repo, name, body, settings, note):
    """The bundle's files, its report, its failures and its check points."""
    with minimum_step(1.01 * STEP_MM):            # so that rounding a row cannot bring two closer than STEP_MM
        return _build(repo, name, body, settings, note)


def _build(repo, name, body, settings, note):
    d = body["depth"]
    up_to = body.get("cap_sections_up_to", settings["cap_sections_up_to"])
    wing = Wing(repo, settings)
    cap = Cap(wing, d, body["start_y"], body["reach"], settings["close_at_chord"])
    note(f"outer skin: {len(wing.names)} sections")
    sections = [wing.station(k, d) for k in range(wing.last + 1)]
    steps = max(1, math.ceil(cap.start / STATION_GAP_MM))
    sections += [wing.at_height(h, d) for h in np.linspace(0.0, cap.start, steps + 1)[1:]]
    note(f"{len(sections)} true offset sections below the cap")
    kept = CAP_LEVELS[1 - CAP_LEVELS**2 <= up_to]
    caps = [cap.section(float(s)) for s in kept]
    draw = lambda section: inner.draw_section(section, FRACTIONS, FRACTIONS)  # noqa: E731
    drawn = [draw(section) for section in sections]
    added = []
    for _ in range(REFINE_PASSES):
        error, gap = between_walls(wing, drawn, d)
        bad = sorted({int(k) for k in gap[np.abs(error) > WALL_MM]})
        for k in reversed(bad):
            extra = wing.between(sections[k], sections[k + 1], d)
            added.append({"between": [sections[k].get("name"), sections[k + 1].get("name")],
                          "error_mm": float(np.abs(error[gap == k]).max())})
            sections.insert(k + 1, extra)
            drawn.insert(k + 1, draw(extra))
        note(f"refinement: {len(bad)} sections added")
        if not bad:
            break
    below = len(sections)
    sections += caps
    drawn += [draw(section) for section in caps]

    stem = export.wing_base(name)
    upper, lower, names = inner._guide_layout(stem, FRACTIONS, (None, None), False)
    keys, tip = list(names), cap.tip
    approach = {key: [] for key in keys}
    rows = {key: [item["guides"][key] for item in drawn] for key in keys}
    done, levels = set(), [float(s) for s in CAP_LEVELS[len(kept):]]
    ratio, s, reached = body.get("guide_row_ratio", settings["guide_row_ratio"]), float(CAP_LEVELS[-1]), [float(kept[-1])]
    while len(done) < len(keys) and s > 1e-4:
        s = levels.pop(0) if levels else s * ratio
        reached.append(s)
        for key, point in cap.guide_rows(s, [k for k in keys if k not in done]
                                         + [k for k in ("le", "te") if k in done]).items():
            if key in done:
                continue
            if np.linalg.norm(point - tip) < 1.1 * STEP_MM:
                done.add(key)
            elif np.linalg.norm(point - (approach[key] or rows[key])[-1]) >= 1.1 * STEP_MM:
                approach[key].append(point)
    tip_row = writer.format_points([tuple(tip)]).removesuffix(writer.LINE_ENDING)
    tip_xyz = np.array(inner.xyz(tip_row))
    guides = {key: np.array(rows[key] + approach[key] + [tip_xyz]) for key in keys}
    limits = outer_arrival(wing)
    limit = max(inner.ARRIVAL_TURN_LIMIT_DEG, limits["max_turn_deg"])
    before = inner.guide_arrival({names[k][0]: v for k, v in guides.items()}, wing.up)
    used = {key: list(range(len(approach[key]))) for key in keys}
    dropped = inner._truncate_arrival(guides, approach, used, names, limit)
    pairs, pair_readings = inner._tangent_pairs(guides, names, drawn[-1]["axis"], tip, False, wing.up, approach,
                                                settings["close_at_chord"])
    off_cap = guides_off_cap(cap, guides, names, reached)
    note("guides")

    curves, joins, files = [], [], {}
    for number, item in enumerate(drawn, start=1):
        parts = []
        for role, points in ((ROLE_SECTION_UPPER, item["upper"]), (ROLE_SECTION_LOWER, item["lower"])):
            feature = export.wing_feature_name(stem, role, 1, number)
            curves.append(Curve(role, [tuple(p) for p in points], False, feature, feature + ".sldcrv"))
            files[feature + ".sldcrv"] = writer.curve_bytes(curves[-1].points)
            parts.append(feature)
        joins.append((tuple(parts), export.wing_feature_name(stem, ROLE_SECTION_JOINED, 1, number)))
    guide_files = {}
    for key, (feature, role) in names.items():
        points = guides[key]
        curves.append(Curve(role, [tuple(p) for p in points], False, feature, feature + ".sldcrv"))
        files[feature + ".sldcrv"] = writer.curve_bytes(curves[-1].points[:-1]) + (tip_row
                                                                                   + writer.LINE_ENDING).encode()
        guide_files[feature] = feature + ".sldcrv"

    source = {"case_id": f"s3f-{name}", "generator": "design/inner-bodies/spike/build_spike.py",
              "generator_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
              "converter_tip_sha256": {leaf: sha256((HERE.parents[2] / "src/airfoil_converter/tip" / leaf).read_bytes())
                                       .hexdigest() for leaf in ("inner.py", "offset.py")},
              "fw_v1_sha256": wing.sources, "body": name, **body}
    point = {**_record("tip-point", FRAME, source), "name": "tip_point", "row": tip_row, "xyz_mm": inner.xyz(tip_row)}
    loft = swloft.LoftPlan(name=stem + swloft.LOFT_SUFFIX, profiles=tuple(j for _, j in joins),
                           guides=tuple(guide_files))
    boundary = plan.boundary_plan(profile.LawBuild(curves=curves, joins=joins, plan=loft), dict(files), point, pairs,
                                  guide_names=list(guide_files))
    note("plan")

    checks = check_points(wing, cap, sections, d)      # the cap's heights are all in, with or without a section
    halves = [[inner._rows(files[part + ".sldcrv"]) for part in parts] for parts, _ in joins]
    read_back = {feature: inner._rows(files[leaf]) for feature, leaf in guide_files.items()}
    written = written_sections(halves, read_back, names, wing.up)
    model, last = inner.InnerModel(written), float(written[-1]["upper"][0] @ wing.up)
    near = np.array([p for p in checks if np.array(p) @ wing.up < last])
    off = np.concatenate([model.distance(near[i:i + 2000])[0] for i in range(0, len(near), 2000)])
    note("check points")
    report, failures = measure(wing, sections, joins, files, guide_files, written, tip_row, d, below, limit, pair_readings)
    report.update({
        "depth_mm": d, "cap": {"start_y_mm": body["start_y"], "start_height_mm": cap.start, "reach_mm": cap.reach,
                               "closes_at_chord": cap.close_at, "tip_mm": inner.xyz(tip_row),
                               "sections_at_s": kept.tolist(), "sections_up_to": up_to,
                               "guide_rows_at_s": CAP_LEVELS.tolist(), "guide_row_ratio": ratio},
        "drawn_guides_off_the_intended_cap_mm": off_cap,
        "check_points": {"count": len(checks), "sha256": sha256(checks_file(checks)).hexdigest(), "measured": len(near), "model_ends_below_tip_mm": float(tip @ wing.up) - last,
                         "off_written_model_mm": {"max": float(off.max()), "p99": float(np.percentile(off, 99)),
                                                  "at_mm": near[int(off.argmax())].tolist()}},
        "sections_below_cap": below, "cap_sections": len(caps), "added_sections": added,
        "guide_turn_before_truncation": {k: before[k] for k in ("worst_guide", "max_turn_deg")},
        "outer_guide_turn": {k: limits[k] for k in ("worst_guide", "max_turn_deg")},
        "approach_rows_dropped": dropped, "approach_rows": {names[k][0]: len(v) for k, v in approach.items()},
    })
    files["tip-point.json"] = _json_bytes(point)
    files["boundary-plan.json"] = _json_bytes(boundary)
    files["stations.json"] = _json_bytes({**_record("tip-stations", FRAME, source), "inward_offset_mm": d, "stations": [
        {"section": n + 1, "outer_station": s.get("name"), "region": region(wing, s), "added": bool(s.get("refined")),
         "cap_height_mm": s["cap_s_mm"], "closing_factor": s.get("closing_factor"),
         "plane_origin_mm": s["plane"].origin.tolist(), "chord_mm": drawn[n]["chord_mm"], "cut": drawn[n]["cut"],
         "nose_corners": [{k: c[k] for k in ("side", "turn_deg", "xyz")} for c in s["corners"] if c["where"] == "nose"]}
        for n, s in enumerate(sections)]})
    files["tip-report.json"] = _json_bytes({**_record("tip-report", FRAME, source), "name": stem,
                                            "passes": not failures, "outcome": "refused" if failures else "ready",
                                            "failures": failures, "environment": inner.environment(), **report})
    files[MANIFEST] = _json_bytes({leaf: writer.sha256_hex(data) for leaf, data in files.items()})
    return files, report, failures, checks


def guides_off_cap(cap, guides, names, levels):
    """How far each drawn guide (the natural cubic through its rows) runs from the closing rule past the last section,
    halfway between its rows. No section holds the skin there, so this and the wall on the guides are its check."""
    from scipy.spatial import cKDTree

    worst = {"max": 0.0}
    drawn = {key: cKDTree(inner._dense(rows[-(len(levels) + 4):], 256)) for key, rows in guides.items()}
    for upper, lower in zip(levels[:-1], levels[1:]):
        s = 0.5 * (upper + lower)
        for key, point in cap.guide_rows(s, list(guides)).items():
            gap = float(drawn[key].query(point)[0])
            if gap > worst["max"]:
                worst = {"max": gap, "guide": names[key][0], "below_tip_mm": cap.reach * s * s}
    return worst


# Where the check points sit along each skin: between the guides, crowded round the nose.
CHECK_FRACTIONS = (0.002, 0.005, 0.015, 0.0275, 0.0425, 0.0625, 0.0875, 0.125, 0.175, 0.225, 0.275, 0.35, 0.425, 0.5,
                   0.575, 0.675, 0.825, 0.925, 0.975)


def checks_file(checks):
    """The bytes of the check-point file written beside a bundle; the bundle's report pins their SHA-256."""
    return (json.dumps(checks) + "\n").encode("ascii")


def check_points(wing, cap, sections, d):
    """Points on the intended inner surface for build-inner.cs to measure on the finished body, none of them taken
    from a written curve: fresh true offset sections on planes between the written ones (two to a gap in the bend),
    and the closing-cap rule at heights between its sections and past the last one."""
    keys = [(side, f) for side in ("upper", "lower") for f in CHECK_FRACTIONS] + ["le", "te"]
    points = []
    for first, second in zip(sections[:-1], sections[1:]):
        if second["kind"] == "cap":
            break
        halfway = wing.between(first, second, d)
        planes = [halfway]
        if region(wing, second) == "bend":
            planes = [wing.between(first, halfway, d), wing.between(halfway, second, d)]
        for section in planes:
            found, frame = inner._lens_points(section, {key: key for key in keys if isinstance(key, tuple)})
            points += [*found.values(), frame["nose"], frame["P"][0]]
    levels = np.r_[1.0, CAP_LEVELS]
    between = [upper + f * (lower - upper) for upper, lower in zip(levels[:-1], levels[1:]) for f in (1 / 3, 2 / 3)]
    for s in [*between, *(f * levels[-1] for f in (0.8, 0.6, 0.4, 0.2))]:
        points += list(cap.guide_rows(float(s), keys).values())
    return np.round(np.array([*points, cap.tip]), 6).tolist()


def measure(wing, sections, joins, files, guide_files, written, tip_row, d, below, turn_limit, pairs):
    """Read the written curves back as SolidWorks will draw them (the natural cubic through each) and gate them."""
    halves = [[inner._rows(files[part + ".sldcrv"]) for part in parts] for parts, _ in joins]
    guides = {name: inner._rows(files[leaf]) for name, leaf in guide_files.items()}
    where = np.array([region(wing, s) for s in sections])
    in_cap = np.arange(len(sections)) >= below

    dense = [(n, inner._dense(half, inner.DRAWN_SAMPLES)) for n, pair in enumerate(halves) for half in pair]
    owner = np.concatenate([np.full(len(p), n) for n, p in dense])
    on_sections = wall_at(wing.skin, np.vstack([p for _, p in dense]), d)

    # the drawn model between sections, and between the guides past the last one
    between, gap = between_walls(wing, written, d)
    labels = np.r_[where[1:], np.full(len(written) - len(sections), "past the last section", dtype=object)]
    labels[:below - 1] = where[:below - 1]
    in_cap_gap = np.arange(len(written) - 1) >= below - 1

    on_guides, part = [], []
    for points in guides.values():
        curve, knots = inner._spline(points)
        t = np.concatenate([np.linspace(a, b, 8, endpoint=False) for a, b in zip(knots[:-1], knots[1:])])
        on_guides.append(curve(t))
        section = np.searchsorted(knots, t, side="right") - 1
        part.append(np.where(section < below - 1, "below cap", np.where(section < len(sections) - 1, "cap",
                                                                             "past the last section")))
    on_guides, part = wall_at(wing.skin, np.vstack(on_guides), d), np.concatenate(part)

    # past the last section only the guides hold the cap, so their own rows are gated too
    free_rows = np.vstack([points[len(sections):] for points in guides.values()])
    free_wall = wall_at(wing.skin, free_rows, d)

    arrival = inner.guide_arrival(guides, wing.up)
    separation = inner.guide_separation(guides)
    checks = inner._checks(files, joins, guide_files, tip_row, sections, False)
    tip = np.array(inner.xyz(tip_row))
    readings = {
        "wall_error_at_sections": spread(on_sections, where[owner]),
        "wall_error_between_sections": spread(between, labels[gap]),
        "wall_error_on_guides": spread(on_guides, part),
        "guide_rows_past_the_last_section": {
            "count": len(free_rows), "wall_error_min_mm": float(free_wall.min()), "wall_error_max_mm": float(free_wall.max()),
            "least_at_mm": free_rows[int(free_wall.argmin())].tolist()},
        "tip_wall_error_mm": float(wall_at(wing.skin, tip[None], d)[0]),
        "guide_turn_near_tip": arrival, "guide_turn_limit_deg": turn_limit, "guide_separation": separation,
        "tangent_pairs": pairs, "written_curves": checks,
    }
    failures = []
    for label, values, free in (("sections", on_sections, in_cap[owner]), ("between sections", between, in_cap_gap[gap]),
                                ("guides", on_guides, part != "below cap")):
        if values.min() < -WALL_MM:
            failures.append(f"wall on {label} {values.min():.4f} mm under the depth")
        if values[~free].max() > WALL_MM:
            failures.append(f"wall on {label} below the cap {values[~free].max():.4f} mm over the depth")
    if free_wall.min() < -WALL_MM:
        failures.append(f"guide rows past the last section {free_wall.min():.4f} mm under the depth")
    steps = checks["gates"]["successive_steps"]["worst"]
    if steps["value"] < STEP_MM - 1e-8:
        failures.append(f"rows {steps['value']:.5f} mm apart in {steps['curve']}")
    if not checks["passes"]:
        failures.append("written curves: " + ", ".join(k for k, g in checks["gates"].items() if not g["passes"]))
    if arrival["max_turn_deg"] > turn_limit:
        failures.append(f"guide {arrival['worst_guide']} turns {arrival['max_turn_deg']:.2f} deg near the tip")
    if separation["min_mm"] < inner.GUIDE_SEPARATION_MM:
        failures.append(f"guides {separation['guides']} share a row")
    failures += [f"tangent pair {p['first']} / {p['second']} {p['off_opposite_deg']:.4f} deg off opposite"
                 for p in pairs if p["gated"] and not p["passes"]]
    return readings, failures


def main():
    settings = json.loads((HERE / "spike.json").read_text())
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("repo", type=Path, help="the FW-v1 repo (read only)")
    parser.add_argument("body", choices=settings["bodies"])
    parser.add_argument("--out", type=Path, required=True,
                        help="new folder for the bundle; <out>-checks.json is written beside it")
    args = parser.parse_args()
    out = args.out.resolve()
    beside = out.with_name(out.name + "-checks.json")
    if out.exists() or beside.exists():
        parser.error(f"--out and its -checks.json must not exist yet: {out}")
    if args.repo.resolve() in (out, *out.parents):
        parser.error("--out must be outside the FW-v1 repo")
    started = time.time()
    files, report, failures, checks = build(args.repo.resolve(), args.body, settings["bodies"][args.body], settings,
                                    lambda message: print(f"[{time.time() - started:6.1f}] {message}", flush=True))
    print(json.dumps({k: v for k, v in report.items() if k not in ("written_curves", "guide_turn_near_tip",
                                                                   "approach_rows")}, indent=1))
    turns = report["guide_turn_near_tip"]
    print("guide turn near the tip:", turns["worst_guide"], turns["max_turn_deg"])
    print("smallest step:", report["written_curves"]["gates"]["successive_steps"]["worst"])
    out.parent.mkdir(parents=True, exist_ok=True)
    staged = Path(tempfile.mkdtemp(prefix=f".{out.name}-", dir=out.parent))      # the bundle appears in one move
    (staged / "bundle").mkdir()
    for leaf, data in files.items():
        (staged / "bundle" / leaf).write_bytes(data)
    (staged / "checks.json").write_bytes(checks_file(checks))
    (staged / "checks.json").rename(beside)
    (staged / "bundle").rename(out)
    staged.rmdir()
    if failures:
        print("REFUSED: " + "; ".join(failures), file=sys.stderr)
        return 1
    loaded, _ = swboundary.load_pair(out, None)          # the executor's own inventory, hash and recipe checks
    first, second = (len(loaded[0]["ops"][1][key]) for key in ("d1", "d2"))
    print(f"{args.body}: ready, {first - 1} sections + tip, {second} guides, {len(files)} files, "
          f"{len(checks)} check points, accepted by swboundary")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
