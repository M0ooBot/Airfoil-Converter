"""How an inner section is drawn: its two halves, the guides through them, and what SolidWorks makes of them.

Each section is written from its own offset points, in two halves cut at the nose crease (or, uncreased, at the offset
of the outer nose), with a point of its own at every guide's chord fraction. build_law would re-sample it on its own
chord stations and round a crease over. bodies puts the sections together and inner_bundle writes them.
"""

from __future__ import annotations

import math
import platform

import numpy as np
import scipy
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

from .. import geometry as g
from ..export import ROLE_WING_LE, ROLE_WING_SURFACE, ROLE_WING_TE, ROLE_WING_TE_LOWER, ROLE_WING_TE_UPPER
from ..wing import guide_tag
from . import offset
from .guides import xyz

OFFSET_REPORT = "offset-report.json"
# The drawn inner curves must hold the wall to d within this.
WALL_LIMIT_MM = 0.005
# A section is added halfway between two whose blend strays more than WALL_LIMIT_MM off the wall, thick or thin
# (wing_offset refines the same way at its own tolerance), unless they stand closer than REFINE_MIN_GAP_MM.
REFINE_MIN_GAP_MM = 0.5
# Samples per interval between guide points on each half, for the drawn model between sections; the interval
# from the cut to the first guide, round the nose, gets MODEL_NOSE_SAMPLES crowded toward the cut.
MODEL_SAMPLES = 8
MODEL_NOSE_SAMPLES = 48
# Samples per written span when measuring the drawn curves.
DRAWN_SAMPLES = 4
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


def _interpolated_plane(first, second, cap=None):
    """A plane halfway between two inner sections' planes, their kind and the position to offset in it from. (cap is
    left from the closed tip; the spike still passes it.)"""
    p, q = first["plane"], second["plane"]
    normal = offset._unit(p.n + q.n)
    a = p.a + q.a
    a = offset._unit(a - (a @ normal) * normal)
    return offset.Plane(0.5 * (p.origin + q.origin), a, np.cross(normal, a)), "wing", \
        0.5 * (first["start"] + second["start"])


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
