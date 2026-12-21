"""The inner body's bundle: every section of the outer tip bundle offset inward by d, as its own Boundary.

The geometry is tip.offset's. This module writes it in today's bundle format with every name prefixed "inner_",
measures what SolidWorks will draw from it (the natural cubic through every written curve) against the outer skin
model, and reports it in offset-report.json.

The sections are written here rather than through profile.build_law: build_law re-samples every section on its own
chord stations, which rounds a crease over, so a creased nose came out up to 0.006 mm thin on the drawn curve. Each
section is written from its own offset points instead, in two halves cut at the nose crease (or, uncreased, at its
foremost point), with a point of its own at every guide's chord fraction, as the Wing tab writes an offset wing.
"""

from __future__ import annotations

import json
import math
import platform

import numpy as np
import scipy
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from .. import export, profile, swloft, writer
from .. import geometry as g
from ..export import (ROLE_SECTION_JOINED, ROLE_SECTION_LOWER, ROLE_SECTION_TE, ROLE_SECTION_UPPER, ROLE_WING_LE,
                      ROLE_WING_SURFACE, ROLE_WING_TE, ROLE_WING_TE_LOWER, ROLE_WING_TE_UPPER, Curve)
from ..wing import guide_tag
from . import offset, plan
from .build import MANIFEST, _json_bytes, _record
from .guides import xyz

PREFIX = "inner_"
OFFSET_REPORT = "offset-report.json"
OFFSET_FORMAT = "airfoil-converter-tip-offset-report"
# The drawn inner curves must hold the wall to d within this (thicker allowed in a trim zone).
WALL_LIMIT_MM = 0.005
# A drawn point this close to a corner the trimming left is in its trim zone, where the wall may run thick.
TRIM_ZONE_MM = 0.25
# A section is added halfway between two whose blend strays more than WALL_LIMIT_MM off the wall, thick or thin
# (wing_offset refines the same way at its own tolerance), unless they stand closer than REFINE_MIN_GAP_MM.
REFINE_MIN_GAP_MM = 0.5
REFINE_PASSES = 12
# Samples per interval between guide points on each half, for the drawn model between sections; the interval
# from the cut to the first guide, round the nose, gets MODEL_NOSE_SAMPLES crowded toward the cut.
MODEL_SAMPLES = 8
MODEL_NOSE_SAMPLES = 48
# Samples per written span when measuring the drawn curves.
DRAWN_SAMPLES = 4
# The outer guides stop their approach rows this close to the tip (guides.guide_approach).
LAST_STEP_MM = 0.012
# A corner the trimming leaves that turns less than this is recorded with the section but not as a crease.
CREASE_MIN_DEG = 1.0
# Approach rows stop once the closing section is this short; each closing section's span gap to the tip is this
# ratio squared of the one before (its chord about this ratio of the one before).
APPROACH_CHORD_MIN_MM = 0.02
APPROACH_RATIO = 0.8
# Sections past the last one this far (in span) before the inner tip are left to the approach rows: their guide
# points sit at fixed fractions of sections whose middles drift onto the tip, and swing the guides about there.
APPROACH_SPAN_MM = 1.0
# Once a blunt body's strip has closed, its corner guides run this fraction of the chord forward of the edge.
TE_CLOSED_FRACTION = 1e-3
# Guide arrival: the largest turn between successive segments of a guide within ARRIVAL_ZONE_MM of the tip must be
# at most max(ARRIVAL_TURN_LIMIT_DEG, the outer guides' own largest turn there); r1b's outer guides turn 15.4 deg.
ARRIVAL_ZONE_MM = 1.0
ARRIVAL_TURN_LIMIT_DEG = 10.0
# The end correction of a gated pair's guides moves their last approach row at most this far (the outer's
# TipSettings.end_move_mm default).
END_MOVE_MM = 5e-4
# The gated upper/lower reflection pair stands at least this fraction of the chord from the tip.
REFLECTION_MIN_OFFSET = 0.1
# Rows of two different guides (the tip apart) must stand at least this far apart.
GUIDE_SEPARATION_MM = 1e-7
NOTES = (
    "The inner sections are the outer bundle's sections offset by the true 3D distance d to the outer skin model "
    "(wing: sections and dense guides as drawn; cap: the cap law) and trimmed where the offsets cross.",
    "Every inner section is written in two halves cut at its nose crease, or uncreased at its foremost point, and "
    "joined, as the Wing tab writes an offset wing; the Boundary takes the joined curves.",
    "The inner guides keep the outer bundle's chord fractions, 1 % included; the Wing tab starts an offset wing's "
    "guides at 2 % because SolidWorks would not loft through all of them near a creased nose.",
    "Past the last section every guide runs on through the closing inner body's own sections, at its chord "
    "fraction, to within 0.012 mm of the inner tip, as the outer guides approach theirs.",
    "Whether SolidWorks' Boundary accepts the creased inner sections and the closing inner end is untested.",
)


def environment():
    return {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__}


def _spline(points):
    points = np.asarray(points, float)
    knots = offset.chord_knots(points)
    return CubicSpline(knots, points, bc_type="natural"), knots


def _dense(points, per):
    curve, knots = _spline(points)
    t = np.concatenate([np.linspace(a, b, per, endpoint=False) for a, b in zip(knots[:-1], knots[1:])]
                       + [knots[-1:]])
    return curve(t)


def _thin(points, must):
    """Indices to write: none closer than MIN_STEP to the one before, but every one in must."""
    kept = []
    for i, p in enumerate(points):
        if must[i]:
            while kept and not must[kept[-1]] and math.dist(points[kept[-1]], p) < g.MIN_STEP:
                kept.pop()
            kept.append(i)
        elif not kept or math.dist(points[kept[-1]], p) >= g.MIN_STEP:
            kept.append(i)
    return kept


def _fraction_points(half, nose, axis, chord, fractions):
    """The point at each chord fraction along a half running from the nose: the first place its drawn curve
    reaches it, measured along the section's own chord (nose to trailing-edge middle)."""
    curve, knots = _spline(half)
    t = np.concatenate([np.linspace(a, b, 16, endpoint=False) for a, b in zip(knots[:-1], knots[1:])]
                       + [knots[-1:]])
    x = (curve(t) - nose) @ axis / chord
    found = {}
    for f in fractions:
        above = np.flatnonzero(x[1:] >= f) + 1
        if not len(above):
            raise offset.OffsetRefusal(f"An inner section has no point at {100 * f:g} % of its chord")
        k = int(above[0])
        at = brentq(lambda s: float((curve(s) - nose) @ axis / chord - f), t[k - 1], t[k], xtol=1e-14)
        found[f] = (at, curve(at))
    return found, knots


def _section_frame(section):
    """Where a section is cut and its chord frame.

    The cut is where the outline passes from the upper skin's offset to the lower skin's: the offset of the outer
    section's own nose (the outer leading-edge guide) while that point survives the trimming, else the crease where
    the trimmed upper and lower offsets meet. Both move smoothly along the span, and one becomes the other exactly
    when a crease swallows the offset nose, so the leading-edge guide never jumps (a cut at the crease nearest the
    foremost point jumped to it where a crease was born beside the nose). The chord runs from the cut to the
    trailing-edge middle; the foremost point (furthest from it, as split_profile finds a nose) is reported.
    """
    P = np.asarray(section["points"], float)
    skins = np.asarray(section["skins"])
    corners = [dict(c) for c in section["corners"]]
    # points closer than a micrometre (the crossing refinement leaves some) make the splines below ill-conditioned
    keep = np.r_[True, np.linalg.norm(np.diff(P, axis=0), axis=1) > 1e-6]
    keep[[c["at"] for c in corners if c["at"] < len(P)]] = True
    keep[-1] = True
    keep &= np.r_[True, np.linalg.norm(np.diff(P, axis=0), axis=1) > 1e-12]
    index = np.cumsum(keep) - 1
    for c in corners:
        c["at"] = int(index[min(c["at"], len(P) - 1)])
    P, skins = P[keep], skins[keep]
    plane = section["plane"]
    blunt = bool(section["blunt"])
    te_mid = 0.5 * (P[0] + P[-1])
    curve, knots = _spline(P)
    t = np.concatenate([np.linspace(a, b, 8, endpoint=False) for a, b in zip(knots[:-1], knots[1:])]
                       + [knots[-1:]])
    k = int(np.argmax(np.linalg.norm(curve(t) - te_mid, axis=1)))
    lo, hi = t[max(k - 1, 0)], t[min(k + 1, len(t) - 1)]
    for _ in range(100):
        a, b = lo + 0.382 * (hi - lo), hi - 0.382 * (hi - lo)
        if np.linalg.norm(curve(a) - te_mid) > np.linalg.norm(curve(b) - te_mid):
            hi = b
        else:
            lo = a
    foremost = curve(0.5 * (lo + hi))
    first_lower = int(np.flatnonzero(skins == 1)[0])
    meeting = [c for c in corners if c["where"] == "nose" and c["skins"] == [0, 1]]
    if meeting:
        cut, how = min(meeting, key=lambda c: abs(c["at"] - first_lower))["at"], "crease"
    else:
        # The offset nose: a smooth point, so cut there with points of the whole outline's curve crowded round it,
        # so each half's natural end (no curvature) does not flatten the nose (offset points along a round nose can
        # stand a tenth of a millimetre apart).
        at = first_lower - 1
        t_cut = knots[at]
        i = at
        lo, hi = knots[max(i - 2, 0)], knots[min(i + 3, len(knots) - 1)]
        near = np.geomspace(g.MIN_STEP, max(t_cut - lo, hi - t_cut, 2 * g.MIN_STEP), 12)
        extra = np.r_[t_cut - near[t_cut - near > lo], t_cut, t_cut + near[t_cut + near < hi]]
        params = np.unique(np.r_[knots, extra])
        P = curve(params)
        cut = int(np.argmin(np.abs(params - t_cut)))
        for c in corners:
            c["at"] = int(np.argmin(np.abs(params - knots[c["at"]])))
        how = "offset nose"
    nose = P[cut]
    axis = te_mid - nose
    chord = float(np.linalg.norm(axis))
    return {"P": P, "cut": cut, "how": how, "foremost": foremost, "nose": nose, "axis": axis / chord,
            "chord": chord, "corners": corners, "plane": plane, "blunt": blunt}


def _lens_points(section, requests):
    """Points of a section at arbitrary chord fractions, keyed: requests maps key to (side, fraction)."""
    frame = _section_frame(section)
    P, cut = frame["P"], frame["cut"]
    out = {}
    for side in ("upper", "lower"):
        wanted = {key: f for key, (s, f) in requests.items() if s == side}
        if not wanted:
            continue
        half = P[:cut + 1][::-1] if side == "upper" else P[cut:]
        found, _ = _fraction_points(half, frame["nose"], frame["axis"], frame["chord"], sorted(set(wanted.values())))
        for key, f in wanted.items():
            out[key] = found[f][1]
    return out, frame


def draw_section(section, upper_fractions, lower_fractions):
    """The curves to write for one inner section, and the guide points on them.

    Cut as _section_frame says; a point at every guide's chord fraction; thinned to MIN_STEP, keeping the ends,
    the cut, the guide points and any corner clear of them.
    """
    frame = _section_frame(section)
    P, cut, how, foremost, nose, axis, chord, corners, plane, blunt = (frame[k] for k in (
        "P", "cut", "how", "foremost", "nose", "axis", "chord", "corners", "plane", "blunt"))
    halves, guides, anchors = {}, {}, {}
    corner_at = {c["at"] for c in corners}
    for side, fractions in (("upper", upper_fractions), ("lower", lower_fractions)):
        half = P[:cut + 1][::-1] if side == "upper" else P[cut:]          # from the nose
        found, hk = _fraction_points(half, nose, axis, chord, fractions)
        offsets = [cut - i for i in range(cut + 1)] if side == "upper" else list(range(cut, len(P)))
        corner_here = [j for j, i in enumerate(offsets) if i in corner_at and 0 < j < len(half) - 1]
        params = np.r_[hk, [v[0] for v in found.values()]]
        pts = np.vstack([half] + [v[1][None] for v in found.values()])
        tag = np.r_[np.full(len(half), -1), np.arange(len(found))]
        order = np.argsort(params, kind="stable")
        params, pts, tag = params[order], pts[order], tag[order]
        clash = np.r_[False, np.diff(params) < 1e-12]
        params, pts, tag = params[~clash | (tag >= 0)], pts[~clash | (tag >= 0)], tag[~clash | (tag >= 0)]
        is_corner = np.zeros(len(pts), bool)
        for j in corner_here:
            is_corner[np.argmin(np.abs(params - hk[j]))] = True
        must = (tag >= 0)
        must[0] = must[-1] = True
        for j in np.flatnonzero(is_corner):
            if np.min(np.linalg.norm(pts[must] - pts[j], axis=1)) >= g.MIN_STEP:
                must[j] = True
        kept = _thin(pts, must)
        pts, tag = pts[kept], tag[kept]
        pts = pts - np.outer((pts - plane.origin) @ plane.n, plane.n)     # in the plane to round-off
        keys = list(found)
        for j in np.flatnonzero(tag >= 0):
            guides[(side, keys[tag[j]])] = pts[j]
        anchor = [0] + sorted(np.flatnonzero(tag >= 0).tolist(), key=lambda j: keys[tag[j]]) + [len(pts) - 1]
        if side == "upper":
            halves[side] = pts[::-1]
            anchors[side] = [len(pts) - 1 - j for j in anchor][::-1]
        else:
            halves[side] = pts
            anchors[side] = anchor
    guides["le"] = halves["lower"][0]
    if blunt:
        guides["te_upper"], guides["te_lower"] = halves["upper"][0], halves["lower"][-1]
    else:
        guides["te"] = halves["upper"][0]
    return {"upper": halves["upper"], "lower": halves["lower"], "blunt": blunt,
            "te_line": np.vstack([halves["lower"][-1], halves["upper"][0]]) if blunt else None,
            "guides": guides, "anchors": anchors, "chord_mm": chord, "nose": nose, "axis": axis,
            "cut": {"how": how, "foremost_gap_mm": float(np.linalg.norm(nose - foremost))}}


def _model_rows(drawn, side):
    """One half of a drawn section resampled: MODEL_SAMPLES points between successive guide points, so a row is
    the same place on every section (dense guides between the written ones). Upper runs from the trailing edge to
    the cut, lower from the cut to the trailing edge."""
    half = drawn[side]
    curve, knots = _spline(half)
    anchor = drawn["anchors"][side]
    nose = len(anchor) - 2 if side == "upper" else 0          # the interval that ends or starts at the cut
    part = []
    for n, (a, b) in enumerate(zip(anchor[:-1], anchor[1:])):
        if n == nose:
            w = np.linspace(0.0, 1.0, MODEL_NOSE_SAMPLES, endpoint=False)
            w = 1 - (1 - w) ** 2 if side == "upper" else w ** 2
        else:
            w = np.linspace(0.0, 1.0, MODEL_SAMPLES, endpoint=False)
        part.append(curve(knots[a] + (knots[b] - knots[a]) * w))
    return np.vstack(part + [half[-1:]])


class InnerModel:
    """The inner body as drawn: its sections and dense guides between them, for the between-section readings.

    Each half is its own surface, as SolidWorks draws each half as its own curve: a spline across the cut would
    round a crease over."""

    def __init__(self, drawn_sections):
        from scipy.spatial import cKDTree

        self.halves = [offset.RowSurface(np.array([_model_rows(drawn, side) for drawn in drawn_sections]))
                       for side in ("upper", "lower")]
        clouds, labels = [], []
        for h, surface in enumerate(self.halves):
            sigmas = np.concatenate([k + np.arange(8) / 8 for k in range(surface.K - 1)] + [[surface.K - 1]])
            index = np.arange(surface.M, dtype=float)
            for s in sigmas:
                clouds.append(surface.sample(s, index))
                labels.append(np.column_stack([np.full(len(index), h), index, np.full(len(index), s)]))
        self.cloud, self.labels = np.vstack(clouds), np.vstack(labels)
        self.tree = cKDTree(self.cloud)

    def mid_gaps(self):
        points, gaps, rows = [], [], []
        for h, surface in enumerate(self.halves):
            index = np.arange(surface.M, dtype=float)
            for k in range(surface.K - 1):
                points.append(surface.sample(k + 0.5, index))
                gaps.append(np.full(len(index), k))
                rows.append(index + h * 100000)
        return np.vstack(points), np.concatenate(gaps), np.concatenate(rows)

    def distance(self, points, seeds=4):
        points = np.atleast_2d(points)
        _, near = self.tree.query(points, k=16)
        best = np.full(len(points), np.inf)
        where = np.zeros((len(points), 3))
        for h, surface in enumerate(self.halves):
            bounds = ((0.0, surface.M - 1.0), (0.0, surface.K - 1.0))

            def evaluate(t, s, surface=surface):
                e = surface.evaluate(t, s)
                return e["X"], e["Xt"], e["Xs"], e["Xtt"], e["Xts"], e["Xss"]

            for rank in range(seeds):
                seed = self.labels[near[:, rank * 4]]
                mine = np.flatnonzero(seed[:, 0] == h)
                if not len(mine):
                    continue
                a, b, dist, _ = offset._station_foot(evaluate, points[mine], seed[mine, 1], seed[mine, 2], bounds)
                better = dist < best[mine]
                best[mine[better]] = dist[better]
                where[mine[better]] = np.column_stack([np.full(len(a), h), a, b])[better]
        return best, where


def _stats(values, where):
    values = np.asarray(values, float)
    lo, hi = int(np.argmin(values)), int(np.argmax(values))
    return {"min_mm": float(values[lo]), "max_mm": float(values[hi]),
            "p1_mm": float(np.percentile(values, 1)), "p99_mm": float(np.percentile(values, 99)),
            "count": int(len(values)), "min_at": where(lo), "max_at": where(hi)}


def _section_tag(sections, n):
    s = sections[n]
    return {"section": n + 1, "kind": s["kind"], "outer_station": s["station"], "cap_s_mm": s["cap_s_mm"]}


def _interpolated_plane(first, second, cap):
    """A plane halfway between two inner sections' planes, and the skin patch and start to offset in it."""
    if first["kind"] == "wing" and second["kind"] == "wing":
        p, q = first["plane"], second["plane"]
        normal = offset._unit(p.n + q.n)
        a = p.a + q.a
        a = offset._unit(a - (a @ normal) * normal)
        return offset.Plane(0.5 * (p.origin + q.origin), a, np.cross(normal, a)), "wing", \
            0.5 * (first["start"] + second["start"])
    s = 0.5 * ((first["cap_s_mm"] or 0.0) + second["cap_s_mm"])
    return offset.cap_plane(cap, s), "cap", s


def _closing_fraction(f, f_tip, f_here):
    """A guide's fraction on a closing section: it keeps its place between the nose and the tip (or the tip and
    the tail) in proportion, f_tip being the tip's fraction on the last section and f_here on this one."""
    if f <= f_tip:
        return f_here * f / f_tip
    return f_here + (1.0 - f_here) * (f - f_tip) / (1.0 - f_tip)


def _approach(geometry, d, model, drawn_last, names):
    """Guide rows past the last section, on the closing inner body's own sections, as the outer guides approach
    their tip through the cap law.

    The closing sections shrink round the tip. Each guide keeps its chord position relative to the tip: a guide
    at fraction f, the tip at f* on the last section and at f' on a closing one, takes f' f / f* there when it
    lies nose-side of the tip (f' + (1 - f')(f - f*) / (1 - f*) tail-side), so its distance from the tip shrinks
    with the section and it closes on the tip along a smooth curve; guides at a fixed fraction would swing past
    the tip and back as the sections' middles drift onto it. The leading-edge cut and the trailing edge
    stay the ends; a blunt body's trailing-edge corners take rows only while the strip is at least MIN_STEP wide
    (then they run on to the tip apart). A row is dropped within MIN_STEP of the guide's last row, and a guide
    stops within LAST_STEP_MM of the tip.
    """
    wing, cap, skin = model
    last = geometry["sections"][-1]
    tip = np.asarray(geometry["tip"]["xyz_mm"], float)
    s_last, s_tip = last["cap_s_mm"], geometry["tip"]["s_mm"]
    f_tip = float((tip - drawn_last["nose"]) @ drawn_last["axis"] / drawn_last["chord_mm"])
    rows = {key: [] for key in names}
    used = {key: [] for key in names}
    previous = {key: drawn_last["guides"][key] for key in names}
    done, planes = set(), []
    windows = last["q_range"]
    w = 1.0
    while True:
        w *= APPROACH_RATIO
        if w < 1e-6:
            break
        s = s_tip - (s_tip - s_last) * w * w
        pad = [0.05 * (hi - lo) + 1e-6 for lo, hi in windows]
        samples = [np.linspace(max(lo - p, 0.0), min(hi + p, 1.0), 241) for (lo, hi), p in zip(windows, pad)]
        plane = offset.cap_plane(cap, s)
        result = offset.inner_section(cap, plane, d, s, skin, samples=samples)
        if result is None or len(result["points"]) < 8:
            break
        windows = result["q_range"]
        section = {**result, "plane": plane}
        frame = _section_frame(section)
        f_here = float((tip - frame["nose"]) @ frame["axis"] / frame["chord"])
        requests = {}
        for key in names:
            if isinstance(key, tuple):
                requests[key] = (key[0], _closing_fraction(key[1], f_tip, f_here))
        if last["blunt"] and not (result["blunt"] and result["strip_mm"] >= g.MIN_STEP):
            # the strip has closed: the corners' guides run on just forward of the edge, each on its own skin
            f = _closing_fraction(1.0 - TE_CLOSED_FRACTION, f_tip, f_here)
            requests["te_upper"], requests["te_lower"] = ("upper", f), ("lower", f)
        try:
            points, frame = _lens_points(section, requests)
        except (offset.OffsetRefusal, ValueError):
            break                          # a closing section too small to place the points on
        P = frame["P"]
        points["le"] = frame["nose"]
        if result["blunt"] and result["strip_mm"] >= g.MIN_STEP:
            points["te_upper"], points["te_lower"] = P[0], P[-1]
        elif not last["blunt"]:
            points["te"] = P[0]
        planes.append({"cap_s_mm": s, "chord_mm": frame["chord"], "tip_fraction": f_here,
                       "strip_mm": result["strip_mm"]})
        for key, point in points.items():
            if key not in rows or key in done:
                continue
            point = point - ((point - plane.origin) @ plane.n) * plane.n
            if np.linalg.norm(point - tip) < LAST_STEP_MM:
                done.add(key)
                continue
            if np.linalg.norm(point - previous[key]) >= g.MIN_STEP:
                rows[key].append(point)
                used[key].append([len(planes) - 1, requests[key][1] if key in requests else None])
                previous[key] = point
        if frame["chord"] < APPROACH_CHORD_MIN_MM or len(done) == len(names):
            break
    geometry["approach_rows_used"] = used
    return rows, planes, f_tip


def _guide_layout(stem, fractions, tip_fractions, blunt):
    upper_tip, lower_tip = tip_fractions
    upper = [f for f in sorted(fractions) if f != lower_tip]
    lower = [f for f in sorted(fractions) if f != upper_tip]
    names = {"le": (f"{stem}_le", ROLE_WING_LE)}
    for side, chosen in (("upper", upper), ("lower", lower)):
        for f in chosen:
            names[(side, f)] = (f"{stem}_" + guide_tag(side, f), ROLE_WING_SURFACE)
    if blunt:
        names["te_upper"] = (f"{stem}_te_upper", ROLE_WING_TE_UPPER)
        names["te_lower"] = (f"{stem}_te_lower", ROLE_WING_TE_LOWER)
    else:
        names["te"] = (f"{stem}_te", ROLE_WING_TE)
    return upper, lower, names


def _arrival(points):
    curve, knots = _spline(points)
    v = curve(knots[-1], 1)
    return v / np.linalg.norm(v)


def _tangent_pairs(guide_rows, names, axis, tip, blunt, span, approach_rows, tip_fraction, end_move_mm=END_MOVE_MM):
    """The inner tip's tangent pairs, from the inner guides' own geometry, end-corrected and checked.

    The inner body closes on a ridge: its closing sections shrink along their own chord line onto the tip, the
    leading-edge cut moving aft and the trailing edge forward. Guides that reach the tip from the two ends of that
    line are meant to meet it from opposite sides; guides from near the tip's own chord position arrive across the
    ridge from the two skins and are not. So, for any inner body: gated, (le, te) (te_upper when blunt), the two
    ends; gated, an upper and a lower guide that are point reflections of each other through the tip: the closing
    sections are lenses symmetric about their middle, which closes onto the tip, so an upper guide at chord
    offset -u from the tip and a lower guide at +u arrive from opposite sides (the pair with the least mismatch
    |f_upper + f_lower - 2 f*|, both at least REFLECTION_MIN_OFFSET of the chord from the tip, f* the tip's
    fraction; ties go to the pair further from the tip); measured only, the upper and lower guides arriving
    nearest the tip's chord position.

    Each gated pair's guides get the outer guides' end correction (guides.end_correction): the last approach row
    is moved, by at most end_move_mm, so the natural cubic SolidWorks draws arrives square to the span along the
    pair's common direction. The pair is then checked against swcom.GUIDE_TANGENT_LIMIT_DEG.
    """
    from ..swcom import GUIDE_TANGENT_LIMIT_DEG
    from .guides import end_correction

    arrive = {key: _arrival(rows) for key, rows in guide_rows.items()}
    along = {key: float((rows[-2] - tip) @ axis) for key, rows in guide_rows.items()}
    upper = [k for k in names if isinstance(k, tuple) and k[0] == "upper"]
    lower = [k for k in names if isinstance(k, tuple) and k[0] == "lower"]
    candidates = [(abs(u[1] + l[1] - 2 * tip_fraction), -abs(u[1] - tip_fraction), u, l)
                  for u in upper for l in lower
                  if min(abs(u[1] - tip_fraction), abs(l[1] - tip_fraction)) >= REFLECTION_MIN_OFFSET
                  and (u[1] - tip_fraction) * (l[1] - tip_fraction) < 0]
    if not candidates:
        raise offset.OffsetRefusal("No upper and lower inner guides stand on opposite sides of the tip")
    _, _, reflect_upper, reflect_lower = min(candidates)
    te = "te_upper" if blunt else "te"
    near_upper = min(upper, key=lambda k: abs(along[k]))
    near_lower = min(lower, key=lambda k: abs(along[k]))
    chosen = [("le", te, True, "the leading-edge cut and the trailing edge: the two ends of the closing ridge"),
              (reflect_upper, reflect_lower, True,
               "an upper and a lower guide that are point reflections of each other through the tip"),
              (near_upper, near_lower, False,
               "the upper and lower guides arriving nearest the tip's chord position, across the ridge from the two "
               "skins; not meant to be opposite, measured only")]
    pairs, readings = [], []
    for first, second, gated, why in chosen:
        before = offset._angle(arrive[first], -arrive[second])
        moves = {}
        if gated:
            direction = arrive[first] - arrive[second]
            direction = direction - (direction @ span) * span
            direction /= np.linalg.norm(direction)
            for key, target in ((first, direction), (second, -direction)):
                if not approach_rows.get(key):
                    raise offset.OffsetRefusal(f"Guide {names[key][0]} has no approach row to end-correct")
                rows = guide_rows[key]
                try:
                    corrected, span_move, plane_move, _, _ = end_correction(rows, span, target, end_move_mm)
                except ValueError as error:
                    raise offset.OffsetRefusal(f"Guide {names[key][0]}: {error}") from error
                rows[-2] = corrected
                moves[names[key][0]] = math.hypot(span_move, plane_move)
            arrive[first], arrive[second] = _arrival(guide_rows[first]), _arrival(guide_rows[second])
        angle = offset._angle(arrive[first], -arrive[second])
        pairs.append({"first": names[first][0], "second": names[second][0], "gated": gated})
        readings.append({"first": names[first][0], "second": names[second][0], "gated": gated,
                         "off_opposite_deg": angle, "before_correction_deg": before, "end_moves_mm": moves,
                         "limit_deg": GUIDE_TANGENT_LIMIT_DEG if gated else None,
                         "passes": angle <= GUIDE_TANGENT_LIMIT_DEG if gated else None, "why": why})
    return pairs, readings


def _turns(rows):
    seg = np.diff(rows, axis=0)
    unit = seg / np.linalg.norm(seg, axis=1)[:, None]
    return np.degrees(np.arccos(np.clip((unit[1:] * unit[:-1]).sum(1), -1.0, 1.0)))   # at rows 1 .. n-2


def _truncate_arrival(guide_points, approach, used, names, limit):
    """Drop a guide's last approach rows while it turns more than limit at the last one, into the tip.

    A guide arriving near the tip's own chord position bends, in the last hundredths of a millimetre, from running
    along the span to running along the chord, closer than its rows can stand apart (MIN_STEP); its last row then
    turns sharply into the tip. Without that row the last segment runs straight to the tip from the row before,
    a few hundredths of a millimetre, across the inside of the bend (the drawn-guide wall reading measures how
    far). Returns the rows dropped per guide."""
    dropped = {}
    for key in names:
        rows = guide_points[key]
        while approach[key] and len(rows) >= 3 and _turns(rows[-3:])[0] > limit:
            rows = np.delete(rows, -2, axis=0)
            approach[key].pop()
            used[key].pop()
            dropped[names[key][0]] = dropped.get(names[key][0], 0) + 1
        guide_points[key] = rows
    return dropped


def guide_arrival(curves, span, zone=ARRIVAL_ZONE_MM):
    """How guides arrive at their tip: per guide, the largest turn between successive segments with a vertex
    within zone mm of the tip, the last segment's length and its angle off the span."""
    out = {}
    for name, rows in curves.items():
        rows = np.asarray(rows, float)
        seg = np.diff(rows, axis=0)
        unit = seg / np.linalg.norm(seg, axis=1)[:, None]
        turns = np.degrees(np.arccos(np.clip((unit[1:] * unit[:-1]).sum(1), -1.0, 1.0)))
        near = np.linalg.norm(rows[1:-1] - rows[-1], axis=1) <= zone
        last = seg[-1]
        out[name] = {"max_turn_deg": float(turns[near].max()) if near.any() else 0.0,
                     "last_segment_mm": float(np.linalg.norm(last)),
                     "last_off_span_deg": math.degrees(math.acos(min(1.0, abs(last @ span) / np.linalg.norm(last))))}
    worst = max(out, key=lambda n: out[n]["max_turn_deg"])
    return {"per_guide": out, "worst_guide": worst, "max_turn_deg": out[worst]["max_turn_deg"], "zone_mm": zone}


def guide_separation(curves):
    """The least distance between rows of two different guides, their common tip row apart."""
    from scipy.spatial import cKDTree

    names = list(curves)
    points = np.vstack([np.asarray(curves[n], float)[:-1] for n in names])
    owner = np.concatenate([np.full(len(curves[n]) - 1, i) for i, n in enumerate(names)])
    tree = cKDTree(points)
    _, near = tree.query(points, k=min(40, len(points)))
    best = (math.inf, None, None)
    for i, row in enumerate(near):
        for j in row[1:]:
            if owner[j] != owner[i]:
                gap = float(np.linalg.norm(points[i] - points[j]))
                if gap < best[0]:
                    best = (gap, names[owner[i]], names[owner[j]])
                break
    return {"min_mm": best[0], "guides": [best[1], best[2]]}


def _rows(data):
    return np.array([xyz(row) for row in data.decode("ascii").splitlines()])


def _checks(files, joins, guide_files, tip_row, sections, blunt):
    """The law-free gates of tip/check.py on the written inner curves."""
    gates = {}
    planarity, disconnected, widths = [], [], []
    section_rows = []
    for n, ((parts, name), section) in enumerate(zip(joins, sections)):
        rows = {p: files[p + ".sldcrv"].splitlines() for p in parts}
        pts = np.vstack([_rows(files[p + ".sldcrv"]) for p in parts])
        planarity.append({"value": float(np.abs((pts - section["plane"].origin) @ section["plane"].n).max()),
                          "section": n + 1})
        upper, lower = rows[parts[0]], rows[parts[1]]
        closes = upper[-1] == lower[0] and (
            upper[0] == lower[-1] if not blunt else rows[parts[2]] == [lower[-1], upper[0]])
        if not closes:
            disconnected.append(n + 1)
        if blunt:
            widths.append({"value": math.dist(xyz(upper[0].decode()), xyz(lower[-1].decode())), "section": n + 1})
        section_rows.append(set(upper) | set(lower))
    gates["counts"] = {"passes": not disconnected, "sections": len(joins), "guides": len(guide_files),
                       "disconnected_joins": disconnected}
    misses, tip_misses, steps = [], [], []
    for name, leaf in guide_files.items():
        rows = files[leaf].splitlines()
        if rows[-1] != tip_row.encode("ascii"):
            tip_misses.append(name)
        for n, candidates in enumerate(section_rows):
            if rows[n] not in candidates:
                misses.append({"guide": name, "section": n + 1})
    for leaf, data in files.items():
        if leaf.endswith(".sldcrv"):
            pts = _rows(data)
            gaps = np.linalg.norm(np.diff(pts, axis=0), axis=1)
            steps.append({"value": float(gaps.min()), "curve": leaf[:-7], "row": int(gaps.argmin()) + 1})
    worst = min(steps, key=lambda s: s["value"])
    gates["guide_tip_rows"] = {"passes": not tip_misses, "misses": tip_misses}
    gates["guide_section_rows"] = {"passes": not misses, "misses": misses[:20], "miss_count": len(misses)}
    gates["successive_steps"] = {"min_mm": g.MIN_STEP, "worst": worst, "passes": worst["value"] >= g.MIN_STEP,
                                 "curves_below_minimum": [s for s in steps if s["value"] < g.MIN_STEP]}
    flat = max(planarity, key=lambda p: p["value"])
    gates["profile_planarity"] = {"max_mm": 1e-9, "worst": flat, "passes": flat["value"] <= 1e-9}
    if blunt:
        narrow = min(widths, key=lambda w: w["value"])
        gates["trailing_edge_width"] = {"min_mm": 0.01, "worst": narrow, "passes": narrow["value"] >= 0.01}
    return {"gates": gates, "passes": all(gate["passes"] for gate in gates.values()),
            "not_applicable": {
                "written_sections, drawn_sections": "measure against the cap law; the inner sections have none "
                                                    "(their wall to the outer skin is measured instead)",
                "last_station_on_law, drawn_guides, guide_end_tangent, last_approach_move": "the outer guides' "
                    "approach rows and end correction come from the cap law; the inner guides' come from the "
                    "inner sections and are not corrected",
                "cross_tip_pairs, upper_tip_arrival_angle": "law targets at the outer tip; the inner tip's pairs "
                                                            "are measured on the drawn guides instead",
                "leading_edge_side_changes": "a law reference; the inner cut is recorded per section instead",
            }}


def _readings(geometry, sections, drawn, guide_points, d, model_in, note):
    """The wall SolidWorks' curves will hold: the natural cubic through every written half and every guide, the
    drawn model halfway between sections, and the outer skin to that model."""
    skin = geometry["skin"]
    points, owner, zone = [], [], []
    corners = [np.array([c["xyz"] for c in s["corners"]]) if s["corners"] else np.zeros((0, 3)) for s in sections]
    for n, item in enumerate(drawn):
        for side in ("upper", "lower"):
            dense = _dense(item[side], DRAWN_SAMPLES)
            points.append(dense)
            owner += [n] * len(dense)
            if len(corners[n]):
                gap = np.linalg.norm(dense[:, None, :] - corners[n][None], axis=2).min(axis=1)
                zone.append(gap <= TRIM_ZONE_MM)
            else:
                zone.append(np.zeros(len(dense), bool))
    points, owner, zone = np.vstack(points), np.array(owner), np.concatenate(zone)
    wall = skin.distance(points)["distance"]
    error = wall - d
    ok = np.where(zone, error >= -WALL_LIMIT_MM, np.abs(error) <= WALL_LIMIT_MM)
    section_wall = {
        **_stats(wall, lambda i: {**_section_tag(sections, int(owner[i])), "xyz_mm": points[i].tolist(),
                                  "trim_zone": bool(zone[i])}),
        "worst_outside_trim_zones_mm": float(np.abs(error[~zone]).max()) if (~zone).any() else None,
        "points_in_trim_zones": int(zone.sum()), "failing_points": int((~ok).sum()), "passes": bool(ok.all()),
        "per_section_worst_mm": [float(np.abs(error[(owner == n) & ~zone]).max()) if ((owner == n) & ~zone).any()
                                 else 0.0 for n in range(len(sections))],
        "samples_per_written_span": DRAWN_SAMPLES,
    }
    note("wall on the drawn sections")
    gpoints, gname = [], []
    for name, rows in guide_points.items():
        dense = _dense(rows, 8)[:-1]                       # the tip itself is measured separately
        gpoints.append(dense)
        gname += [name] * len(dense)
    gpoints = np.vstack(gpoints)
    gwall = skin.distance(gpoints)["distance"]
    guide_wall = {**_stats(gwall, lambda i: {"guide": gname[i], "xyz_mm": gpoints[i].tolist()}),
                  "passes": bool(np.abs(gwall - d).max() <= WALL_LIMIT_MM)}
    note("wall on the drawn guides")
    mids, gap_of, row_of = model_in.mid_gaps()
    between = skin.distance(mids)["distance"]
    between_wall = {**_stats(between, lambda i: {"between_sections": [int(gap_of[i]) + 1, int(gap_of[i]) + 2],
                                                 **_section_tag(sections, int(gap_of[i])), "row": int(row_of[i])}),
                    "passes": bool(np.abs(between - d).max() <= WALL_LIMIT_MM),
                    "model": "drawn sections resampled between their guide points, dense guides between sections"}
    note("wall between the sections")
    wing, cap = geometry["wing"], geometry["cap"]
    seam = int(round(skin.seam_sigma))
    rows = np.arange(wing.surface.M, dtype=float)[::2]
    outer_wing = np.vstack([wing.surface.sample(k + 0.5, rows) for k in range(seam)])
    u = np.linspace(0.0, 1.0, 121)
    reach = sections[-1]["cap_s_mm"]
    S, U = np.meshgrid(np.linspace(0.0, reach, 41), u, indexing="ij")
    outer_cap = np.vstack([cap.evaluate(side, U.ravel(), S.ravel())["X"] for side in (0, 1)])
    reverse_wing, _ = model_in.distance(outer_wing)
    reverse_cap, _ = model_in.distance(outer_cap)
    from_outer = {
        "wing": _stats(reverse_wing, lambda i: {"outer_stations": [i // len(rows) + 1, i // len(rows) + 2]}),
        "cap": _stats(reverse_cap, lambda i: {"outer_cap_skin": ("upper", "lower")[i // U.size],
                                              "u": float(U.ravel()[i % U.size]),
                                              "cap_s_mm": float(S.ravel()[i % U.size])}),
        "note": "the outer wing model halfway between its stations and the outer cap law out to the last inner "
                "section, measured to the drawn inner model; thick in the trim zones by construction",
    }
    from_outer["passes"] = bool(min(reverse_wing.min(), reverse_cap.min()) >= d - WALL_LIMIT_MM)
    note("wall from the outer skin")
    least = float(min(wall.min(), gwall.min(), between.min()))
    return {"drawn_sections": section_wall, "drawn_guides": guide_wall, "between_sections": between_wall,
            "from_outer": from_outer, "least_wall_mm": least, "touches_or_crosses": bool(least <= 0.0),
            "limit_mm": WALL_LIMIT_MM, "trim_zone_mm": TRIM_ZONE_MM}


def _refine(geometry, sections, drawn, d, model, fractions, note):
    """Add a section halfway between two whose drawn blend strays from the wall by more than WALL_LIMIT_MM, as
    wing_offset refines; the gaps it splits are returned."""
    wing, cap, skin = model
    split = []
    for _ in range(REFINE_PASSES):
        model_in = InnerModel(drawn)
        mids, gap_of, _ = model_in.mid_gaps()
        wall = skin.distance(mids)["distance"]
        bad = sorted({int(k) for k in gap_of[np.abs(wall - d) > WALL_LIMIT_MM]})
        added = 0
        for k in reversed(bad):
            first, second = sections[k], sections[k + 1]
            if np.linalg.norm(first["plane"].origin - second["plane"].origin) < 2 * REFINE_MIN_GAP_MM:
                continue
            plane, kind, start = _interpolated_plane(first, second, cap)
            result = offset.inner_section(wing if kind == "wing" else cap, plane, d, start, skin)
            if result is None or result["blunt"] != first["blunt"] or (
                    result["blunt"] and result["strip_mm"] < offset.STRIP_END_MM):
                continue
            new = {"kind": first["kind"] if kind == "wing" else ("cap" if second["kind"] == "cap" else "end"),
                   "station": None, "cap_s_mm": None if kind == "wing" else start, "plane": plane, "start": start,
                   "refined": True, **result}
            sections.insert(k + 1, new)
            drawn.insert(k + 1, draw_section(new, *fractions))
            split.append({"between_sections": [k + 1, k + 2], "worst_mm": float(np.max(np.abs(wall[gap_of == k] - d)))})
            added += 1
        note(f"refinement pass: {added} sections added")
        if not added:
            break
    return split


def _closing(sections, drawn, dropped, s_tip):
    """Leave the last APPROACH_SPAN_MM before the inner tip to the approach rows (the first cap section stays)."""
    caps = [n for n, s in enumerate(sections) if s["kind"] != "wing"]
    late = [n for n in caps[1:] if s_tip - sections[n]["cap_s_mm"] < APPROACH_SPAN_MM]
    for n in reversed(late):
        s = sections.pop(n)
        drawn.pop(n)
        dropped.append({"station": s["station"], "kind": s["kind"], "cap_s_mm": s["cap_s_mm"],
                        "reason": f"within {APPROACH_SPAN_MM} mm of the inner tip: the closing end is followed by "
                                  "the approach rows"})


def _spaced(sections, drawn, dropped, tip):
    """Drop sections past the wing whose guide points would land within MIN_STEP of the section before's, or within
    LAST_STEP_MM of the tip (near the closing end the guides near the tip's chord fraction barely move)."""
    keep_s, keep_d = [sections[0]], [drawn[0]]
    for section, item in zip(sections[1:], drawn[1:]):
        before = keep_d[-1]["guides"]
        close = min(np.linalg.norm(item["guides"][key] - before[key]) for key in item["guides"])
        near_tip = min(np.linalg.norm(point - tip) for point in item["guides"].values())
        if near_tip < LAST_STEP_MM and section["kind"] != "wing":
            dropped.append({"station": section["station"], "kind": section["kind"], "cap_s_mm": section["cap_s_mm"],
                            "reason": f"a guide point {near_tip:.4g} mm from the inner tip (under {LAST_STEP_MM} mm)"})
            continue
        if close < g.MIN_STEP:
            if section["kind"] == "wing" and not section.get("refined"):
                raise offset.OffsetRefusal(f"Wing station {section['station']} puts a guide point {close:.4g} mm "
                                           "from the station before's")
            dropped.append({"station": section["station"], "kind": section["kind"], "cap_s_mm": section["cap_s_mm"],
                            "reason": f"a guide point {close:.4g} mm from the section before's (under MIN_STEP)"})
            continue
        keep_s.append(section)
        keep_d.append(item)
    sections[:], drawn[:] = keep_s, keep_d


def model_agreement(outer_build, outer_files, wing_count, wing_patch):
    """How far the outer wing model's sections lie from the curves SolidWorks draws through the written (thinned)
    outer sections: the drawn curve sampled 16 times a span, each sample's distance to the model's section."""
    from scipy.spatial import cKDTree

    worst = []
    curves = [c for c in outer_build.curves if c.role == export.ROLE_SECTION][:wing_count]
    for k, curve in enumerate(curves):
        rows = _rows(outer_files[curve.filename])
        drawn = _dense(rows, 16)
        model = _dense(wing_patch.surface.points[k], 64)
        gap = cKDTree(model).query(drawn)[0]
        worst.append(float(gap.max()))
    return {"max_mm": max(worst), "station": int(np.argmax(worst)) + 1, "per_station_mm": worst,
            "limit_mm": 1e-3, "passes": max(worst) <= 1e-3,
            "note": "the drawn outer wing sections (natural cubic through the written rows) against the model's "
                    "(through every placed point, before thinning)"}


def gate_failures(readings, pair_readings, arrival, arrival_limit, separation, checks, d):
    """Every gate the inner bundle fails, as sentences; an empty list is a ready bundle."""
    failures = []
    if readings["touches_or_crosses"]:
        failures.append(f"the inner body touches or crosses the outer skin (least wall "
                        f"{readings['least_wall_mm']:.6g} mm)")
    for key in ("drawn_sections", "drawn_guides", "between_sections"):
        if not readings[key]["passes"]:
            failures.append(f"{key.replace('_', ' ')}: wall {readings[key]['min_mm']:.6f} (at "
                            f"{readings[key]['min_at']}) to {readings[key]['max_mm']:.6f} mm against {d:g} +/- "
                            f"{WALL_LIMIT_MM} mm")
    if not readings["from_outer"]["passes"]:
        failures.append("from the outer skin: wall " + ", ".join(
            f"{part} {readings['from_outer'][part]['min_mm']:.6f} mm at {readings['from_outer'][part]['min_at']}"
            for part in ("wing", "cap")) + f" against at least {d - WALL_LIMIT_MM:g} mm")
    for reading in pair_readings:
        if reading["gated"] and not reading["passes"]:
            failures.append(f"tangent pair {reading['first']} / {reading['second']} meets the tip "
                            f"{reading['off_opposite_deg']:.4f} deg off opposite (limit {reading['limit_deg']} deg)")
    if arrival["max_turn_deg"] > arrival_limit:
        failures.append(f"guide {arrival['worst_guide']} turns {arrival['max_turn_deg']:.2f} deg within "
                        f"{ARRIVAL_ZONE_MM} mm of the tip (limit {arrival_limit:.2f} deg = max({ARRIVAL_TURN_LIMIT_DEG} "
                        "deg, the outer guides' largest turn there))")
    if separation["min_mm"] < GUIDE_SEPARATION_MM:
        failures.append(f"guides {separation['guides']} share a row ({separation['min_mm']:.3g} mm apart)")
    if not checks["passes"]:
        failures.append("written curves: " + ", ".join(
            f"{k} ({v.get('worst', v.get('misses', v))})" for k, v in checks["gates"].items() if not v["passes"]))
    return failures


def _station_record(section):
    plane = section["plane"]
    return {"kind": section["kind"], "outer_station": section["station"], "cap_s_mm": section["cap_s_mm"],
            "refined": bool(section.get("refined")), "plane": {"origin": plane.origin.tolist(),
                                                               "chord_axis": plane.a.tolist(),
                                                               "up_axis": plane.b.tolist()},
            "blunt": bool(section["blunt"]), "strip_mm": section["strip_mm"],
            "outline_mm": np.asarray(section["outline"]).tolist()}


def build_inner(context, outer_files, d, *, progress=None):
    """Files of the inner bundle (leaf name to bytes), or OffsetRefusal saying why there is none."""
    d = float(d)
    note = progress or (lambda message: None)
    law, schedule, outer = context["law"], context["schedule"], context["build"]
    frame, provenance = context["frame"], context["provenance"]
    stem = export.wing_base(PREFIX + context["name"])
    model = offset.outer_model(law, outer, context["wing_count"])
    geometry = offset.inner_geometry(law, schedule, outer, context["wing_count"], d, progress=progress, model=model)
    blunt = geometry["blunt"]
    fractions = list(schedule["fractions"])
    tip_fractions = list(schedule["tip_fractions"])
    upper, lower, names = _guide_layout(stem, fractions, tip_fractions, blunt)
    geometry["fractions"] = (upper, lower)
    sections = geometry["sections"]
    drawn = [draw_section(section, upper, lower) for section in sections]
    tip_at = np.asarray(geometry["tip"]["xyz_mm"], float)
    _closing(sections, drawn, geometry["dropped"], geometry["tip"]["s_mm"])
    _spaced(sections, drawn, geometry["dropped"], tip_at)
    refined = _refine(geometry, sections, drawn, d, model, (upper, lower), note)
    _spaced(sections, drawn, geometry["dropped"], tip_at)
    approach, approach_planes, tip_fraction = _approach(geometry, d, model, drawn[-1], list(names))
    note("approach rows")
    tip3 = np.asarray(geometry["tip"]["xyz_mm"], float)
    tip_row = writer.format_points([tuple(tip3)]).removesuffix(writer.LINE_ENDING)
    tip_xyz = np.array(xyz(tip_row))

    # the curves
    curves, joins, files = [], [], {}
    for number, item in enumerate(drawn, start=1):
        roles = [(ROLE_SECTION_UPPER, item["upper"]), (ROLE_SECTION_LOWER, item["lower"])]
        if blunt:
            roles.append((ROLE_SECTION_TE, item["te_line"]))
        parts = []
        for role, pts in roles:
            feature = export.wing_feature_name(stem, role, 1, number)
            curves.append(Curve(role, [tuple(p) for p in pts], False, feature, feature + ".sldcrv"))
            files[feature + ".sldcrv"] = writer.curve_bytes(curves[-1].points)
            parts.append(feature)
        joins.append((tuple(parts), export.wing_feature_name(stem, ROLE_SECTION_JOINED, 1, number)))
    guide_points, guide_files = {}, {}
    for key in names:
        guide_points[key] = np.array([item["guides"][key] for item in drawn] + approach[key] + [tip_xyz])
    span = geometry["cap"].span
    outer_plan = json.loads(outer_files["boundary-plan.json"])
    outer_arrival = guide_arrival({g["curve"]: _rows(outer_files[outer_plan["files"][g["curve"]]])
                                   for g in outer_plan["ops"][1]["d2"]}, span)
    arrival_limit = max(ARRIVAL_TURN_LIMIT_DEG, outer_arrival["max_turn_deg"])
    truncated = _truncate_arrival(guide_points, approach, geometry["approach_rows_used"], names, arrival_limit)
    pairs, pair_readings = _tangent_pairs(guide_points, names, drawn[-1]["axis"], tip3, blunt, span, approach,
                                          tip_fraction)
    for key, (name, role) in names.items():
        rows = guide_points[key]
        curves.append(Curve(role, [tuple(p) for p in rows], False, name, name + ".sldcrv"))
        files[name + ".sldcrv"] = writer.curve_bytes(curves[-1].points[:-1]) + (tip_row + writer.LINE_ENDING).encode()
        guide_files[name] = name + ".sldcrv"
    guide_names = [name for name, _ in names.values()]
    loft = swloft.LoftPlan(name=stem + swloft.LOFT_SUFFIX, profiles=tuple(j for _, j in joins),
                           guides=tuple(guide_names))
    law_build = profile.LawBuild(curves=curves, joins=joins, plan=loft)
    arrival = guide_arrival({names[k][0]: v for k, v in guide_points.items()}, span)
    separation = guide_separation({names[k][0]: v for k, v in guide_points.items()})
    tip = {**_record("tip-point", frame, provenance), "name": PREFIX + "tip_point", "row": tip_row,
           "xyz_mm": xyz(tip_row)}
    boundary = plan.boundary_plan(law_build, {k: v for k, v in files.items()}, tip, pairs,
                                  guide_names=guide_names, prefix=PREFIX)
    files["tip-point.json"] = _json_bytes(tip)
    checks = _checks(files, joins, guide_files, tip_row, sections, blunt)
    agreement = model_agreement(outer, outer_files, context["wing_count"], geometry["wing"])
    model_in = InnerModel(drawn)
    readings = _readings(geometry, sections, drawn, {names[k][0]: v for k, v in guide_points.items()}, d,
                         model_in, note)

    failures = gate_failures(readings, pair_readings, arrival, arrival_limit, separation, checks, d)
    if failures:
        raise offset.OffsetRefusal("The inner bundle fails its gates: " + "; ".join(failures))

    creases = [
        {"section": n + 1, "kind": s["kind"], "outer_station": s["station"], "cap_s_mm": s["cap_s_mm"],
         "where": c["where"], "side": c["side"], "turn_deg": c["turn_deg"], "xyz_mm": c["xyz"],
         "is_cut": bool(drawn[n]["cut"]["how"] == "crease" and np.allclose(c["xyz"], drawn[n]["nose"]))}
        for n, s in enumerate(sections) for c in s["corners"] if c["where"] != "tail" and c["turn_deg"] >= CREASE_MIN_DEG
    ]
    tails = [c["turn_deg"] for s in sections for c in s["corners"] if c["where"] == "tail"]
    flags = []
    if creases:
        flags.append("creased_nose")
    if any(sum(c["where"] == "nose" and c["turn_deg"] >= CREASE_MIN_DEG for c in s["corners"]) > 1
           for s in sections):
        flags.append("double_nose_crease")
    if blunt:
        flags.append("blunt_inner_trailing_edge")
    last_segments = []
    span = geometry["cap"].span
    for name, rows in ((names[k][0], v) for k, v in guide_points.items()):
        seg = rows[-1] - rows[-2]
        last_segments.append({"guide": name, "length_mm": float(np.linalg.norm(seg)),
                              "off_span_deg": math.degrees(math.acos(min(1.0, abs(seg @ span) / np.linalg.norm(seg))))})
    sections_table = [
        {"section": n + 1, "kind": s["kind"], "outer_station": s["station"], "cap_s_mm": s["cap_s_mm"],
         "refined": bool(s.get("refined")), "chord_mm": drawn[n]["chord_mm"], "cut": drawn[n]["cut"],
         "strip_mm": s["strip_mm"],
         "corners": [{k: c[k] for k in ("where", "side", "turn_deg")} for c in s["corners"]],
         "foot_span": list(s["foot_span"])}
        for n, s in enumerate(sections)
    ]
    outer_manifest = writer.sha256_hex(outer_files[MANIFEST])
    offset_report = {
        **_record("tip-offset-report", frame, provenance),
        "name": stem,
        "inward_offset_mm": d,
        "outer_manifest_sha256": outer_manifest,
        "outer_name": context["name"],
        "environment": environment(),
        "model": {
            "wing": "outer sections as written plus a natural cubic through every point index along the span "
                    "(dense guides, chord length); sections at a common station parameter are natural cubics "
                    "by chord length",
            "cap": "the outer cap law (MorphLaw.evaluate)",
            "strip": None if law.sharp_trailing_edge else "straight lines between the blunt trailing-edge corners",
            "valid_tolerance_mm": offset.VALID_TOLERANCE_MM,
            "cross_model_tolerance_mm": offset.CROSS_MODEL_TOLERANCE_MM,
            "agreement_with_written_sections": agreement,
        },
        "sections": sections_table,
        "section_count": len(sections),
        "refined": refined,
        "dropped": geometry["dropped"],
        "creases": creases,
        "trailing_edge": {"kind": "blunt" if blunt else "sharp",
                          "turn_deg_range": [min(tails), max(tails)] if tails else None,
                          "strip_mm_range": [min(s["strip_mm"] for s in sections),
                                             max(s["strip_mm"] for s in sections)] if blunt else None},
        "tip": {**{k: v for k, v in geometry["tip"].items() if k != "xyz_mm"}, "xyz_mm": xyz(tip_row),
                "chord_fraction_in_last_section": tip_fraction,
                "found": "bisection along the cap span for the last plane holding an inner section; the tip is "
                         "the middle of what is left of it there"},
        "approach": {"planes": approach_planes, "rows_per_guide": {names[k][0]: len(v) for k, v in approach.items()},
                     "last_segments": last_segments, "tip_fraction_in_last_section": tip_fraction,
                     "rows_used": {names[k][0]: v for k, v in geometry["approach_rows_used"].items()},
                     "rule": "on a closing section where the tip lies at fraction f', the guide of fraction f takes "
                             "f' f / f* nose-side of the tip and f' + (1 - f')(f - f*) / (1 - f*) tail-side, f* the "
                             "tip's fraction on the last section; each row is [approach plane, fraction there]"},
        "guide_arrival": {**arrival, "limit_deg": arrival_limit, "last_rows_dropped": truncated,
                          "outer_for_comparison": {k: outer_arrival[k] for k in ("worst_guide", "max_turn_deg")}},
        "guide_separation": {**separation, "limit_mm": GUIDE_SEPARATION_MM},
        "tangent_pairs": pair_readings,
        "wall": readings,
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
        "geometry": {"section_count": len(sections), "fractions": fractions, "tip_fractions": tip_fractions},
        "notes": list(NOTES),
        "flags": flags,
        "written_curves": checks,
        "offset_report": OFFSET_REPORT,
        "outer_manifest_sha256": outer_manifest,
    }
    files["stations.json"] = _json_bytes({**_record("tip-stations", frame, provenance), "inward_offset_mm": d,
                                          "stations": [_station_record(s) for s in sections]})
    files["boundary-plan.json"] = _json_bytes(boundary)
    files["tip-report.json"] = _json_bytes(report)
    files[OFFSET_REPORT] = _json_bytes(offset_report)
    files[MANIFEST] = _json_bytes({leaf: writer.sha256_hex(data) for leaf, data in files.items()})
    return files
