"""Rounding the creased nose of an inner section (design/INNER-BODIES.md, rule 5).

The section keeps only what a disc of the radius can reach round its nose, so material only ever comes off and the wall
only gets thicker. Two bodies of a pair rounded with one radius keep their clearance: a disc in the deeper body, grown
by the clearance, still lies in the shallower one. A nose already rounder than the radius is left as it is.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.interpolate import CubicSpline

from . import inner, offset

# The rounding looks at the section this far back from its nose, in points this share of the radius apart, or of the
# distance from the nose where that is more.
FORE_CHORD = 0.6
POINT_SHARE = 0.02
ARC_STEP_DEG = 3.0
# How far short of the radius the outline may come to an arc's centre.
CLEAR_MM = 1e-3
# An arc shorter than this share of the radius (a turn under 3 deg) is not worth making.
LEAST_ARC = 0.05
# The section's own points this close to an arc's end go, so the curve is not drawn through two at one place.
JOIN_MM = 0.005


def _dense_half(points, corners, radius, span):
    """One side of the outline from the nose back over span mm, close points and their unit tangents. The curve is cut
    at its corners, so none is rounded over."""
    out, tangents = [], []
    done = 0.0
    for lo, hi in zip([0, *corners], [*corners, len(points) - 1]):
        piece = points[lo:hi + 1]
        if len(piece) < 2 or done > span:
            continue
        knots = offset.chord_knots(piece)
        curve = CubicSpline(knots, piece, bc_type="natural")
        t, at = [], 0.0
        while at < knots[-1] and done + at < span:
            t.append(at)
            at += POINT_SHARE * max(radius, done + at)
        t = np.array([*t, min(at, knots[-1])])
        out.append(curve(t))
        tangents.append(offset._unit(curve(t, 1)))
        done += knots[-1]
    return np.vstack(out), np.vstack(tangents)


def round_nose(section, radius):
    """The section with every corner and tight bend round its nose opened to the radius, as inner.draw_section takes it.
    "rounded" then holds how far back it reaches along the chord, how far the nose moved aft and the arcs' points."""
    frame = inner._section_frame(section)
    plane, cut = frame["plane"], frame["cut"]
    P2 = plane.to_2d(frame["P"])
    nose, axis = P2[cut], plane.to_2d(plane.origin + frame["axis"])
    across = np.array([-axis[1], axis[0]])                                  # the upper side
    corners = sorted(c["at"] for c in frame["corners"] if c["where"] == "nose" and 0 < c["at"] < len(P2) - 1)
    span = FORE_CHORD * frame["chord"]
    upper, up_tangent = _dense_half(P2[:cut + 1][::-1], [cut - c for c in corners[::-1] if c < cut], radius, span)
    lower, low_tangent = _dense_half(P2[cut:], [c - cut for c in corners if c > cut], radius, span)
    ahead = lambda points: (points - nose) @ axis  # noqa: E731
    order = np.argsort(ahead(lower))
    height = (upper - nose) @ across - np.interp(ahead(upper), ahead(lower)[order], ((lower - nose) @ across)[order])
    if height.max() < 2.05 * radius:
        raise offset.OffsetRefusal(f"A nose radius of {radius:g} mm does not fit an inner section "
                                   f"{height.max():.2f} mm thick")
    outline = np.vstack([upper[::-1], lower[1:]])
    run = np.vstack([-up_tangent[::-1], low_tangent[1:]])                       # along the outline, upper to lower
    inward = np.column_stack([-run[:, 1], run[:, 0]])
    if inward[0] @ across > 0:
        inward = -inward
    moved = outline + radius * inward
    hits = [(i, j, a, b) for i, j, a, b in offset._segment_crossings(moved, moved, same=True) if j > i + 1]
    arcs = []
    for i, j, a, b in sorted(hits, key=lambda h: (h[0], -h[1])):
        if arcs and i < arcs[-1]["to"]:
            continue                                                        # inside one already taken
        centre = moved[i] + a * (moved[i + 1] - moved[i])
        first, last = (outline[n] + f * (outline[n + 1] - outline[n]) for n, f in ((i, a), (j, b)))
        if np.linalg.norm(last - first) < LEAST_ARC * radius:
            continue
        arcs.append({"from": i, "to": j, "centre": centre, "first": first, "last": last})
    if not arcs:
        return section
    for arc in arcs:
        if np.linalg.norm(outline - arc["centre"], axis=1).min() < radius - CLEAR_MM:
            raise offset.OffsetRefusal(f"A nose radius of {radius:g} mm does not fit the inner nose")
    return _with_arcs(section, frame, P2, outline, arcs, radius, len(upper))


def _with_arcs(section, frame, P2, outline, arcs, radius, seam):
    plane, cut = frame["plane"], frame["cut"]
    nose, axis = P2[cut], plane.to_2d(plane.origin + frame["axis"])
    # the section's own points and the arcs' ends, by their place along the outline
    length = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(outline, axis=0), axis=1))]
    middle = length[seam - 1]
    knots = offset.chord_knots(P2)
    at = knots - knots[cut]
    points, side, keep = [], [], np.ones(len(P2), bool)
    pieces = []
    new_cut = None
    for arc in arcs:
        ends = [length[n] - middle + np.linalg.norm(p - outline[n]) for n, p in ((arc["from"], arc["first"]),
                                                                                 (arc["to"], arc["last"]))]
        keep &= (at < ends[0] - JOIN_MM) | (at > ends[1] + JOIN_MM)
        c = arc["centre"]
        start, stop = (math.atan2(*(p - c)[::-1]) for p in (arc["first"], arc["last"]))
        toward = math.atan2(*(-axis)[::-1])                                 # the arc runs round the nose side
        start, stop = (toward + math.remainder(v - toward, 2 * math.pi) for v in (start, stop))
        turn = np.linspace(start, stop, max(3, math.ceil(math.degrees(abs(stop - start)) / ARC_STEP_DEG) + 1))
        if ends[0] < 0 < ends[1]:                                           # the cut moves onto the arc
            way = toward + math.remainder(math.atan2(*(nose - c)[::-1]) - toward, 2 * math.pi)
            way = min(max(way, min(start, stop)), max(start, stop))
            turn[np.abs(turn[1:-1] - way).argmin() + 1] = way
            new_cut = c + radius * np.array([math.cos(way), math.sin(way)])
        ring = c + radius * np.column_stack([np.cos(turn), np.sin(turn)])
        arc["ring"] = ring
        pieces.append((np.linspace(ends[0], ends[1], len(ring)), ring))
    place = np.concatenate([at[keep], *(p for p, _ in pieces)])
    loop = np.vstack([P2[keep], *(ring for _, ring in pieces)])
    order = np.argsort(place, kind="stable")
    old = np.r_[np.flatnonzero(keep), np.full(len(loop) - keep.sum(), -1)][order]
    loop = loop[order]
    here = int(np.linalg.norm(loop - (nose if new_cut is None else new_cut), axis=1).argmin())
    corners = []
    for c in frame["corners"]:
        spot = np.flatnonzero(old == c["at"])
        if len(spot):
            corners.append({**c, "at": int(spot[0])})
    if new_cut is None and frame["how"] == "crease":
        raise offset.OffsetRefusal(f"A nose radius of {radius:g} mm misses the crease")
    rings = np.vstack([arc["ring"] for arc in arcs])
    foremost = float(((plane.to_2d(frame["foremost"][None])[0] - nose) @ axis))
    return {**section, "points": plane.to_3d(loop), "outline": loop,
            "skins": np.where(np.arange(len(loop)) <= here, 0, 1), "corners": corners,
            "rounded": {"radius_mm": radius, "nose": plane.to_3d(nose[None])[0], "axis": frame["axis"],
                        "back_mm": float(((rings - nose) @ axis).max()),
                        "moved_aft_mm": float(((loop - nose) @ axis).min()) - min(foremost, 0.0),
                        "points": plane.to_3d(rings)}}
