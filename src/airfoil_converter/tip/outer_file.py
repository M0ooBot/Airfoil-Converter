"""Reader of the wing-outer-sections file: a wing's outer sections, root to tip, as Wing Builder writes them.

The format is set out in design/INNER-BODIES.md. Anything the offset could not trust is refused, naming the section.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path

import numpy as np

from .offset import Plane, _segment_crossings

FORMAT = "wing-outer-sections"
VERSION = 1
KINDS = ("wing", "winglet", "cap")
PLANAR_MM = 1e-6
# How far along the chord, as a fraction of it, a point may stand ahead of the nose or behind the one before it, and
# off its place on the first section. The second is wider because an airfoil that changes along the span moves its
# points (S1221 to USA 35B by 0.0038). Wing Builder's exporter allows as much; 1e-9 is for round-off.
BACK_FRACTION = 1e-3 + 1e-9
# The upper and lower skins may overlap by this much: a section that crosses itself is read if it no longer does with
# every point before the nose moved this far to the upper side, square to the line from the nose to the middle of the
# trailing edge. Resampling a sharp trailing edge can cross the skins by a hair. The exporter's rule is the same.
OVERLAP_MM = 5e-3
PLACE_FRACTION = 5e-3 + 1e-9


class OuterFileError(ValueError):
    """The wing-outer-sections file cannot be used; the message says why and which section is at fault."""


@dataclass(frozen=True)
class OuterSections:
    name: str
    source: dict
    sha256: str                 # of the file's bytes
    outboard: np.ndarray
    up: np.ndarray
    aft: np.ndarray
    nose_index: int
    names: tuple
    kinds: tuple
    points: np.ndarray          # (sections, points, 3), upper trailing edge to nose to lower trailing edge
    planes: tuple               # offset.Plane: origin at the nose, a toward the trailing edge, b to the upper side
    tip_point: np.ndarray | None


def read_outer_sections(path):
    return parse_outer_sections(Path(path).read_bytes())


def parse_outer_sections(data, root_anywhere=False):
    """The sections in the file's bytes, or OuterFileError.

    root_anywhere takes a first section off the centre plane, as tip/law_wing writes for a wing whose stations start
    outboard of it. The format does not allow that, but the checks of a set made from such a wing must read it."""
    try:
        document = json.loads(data)
    except ValueError as error:
        raise OuterFileError(f"Not a JSON file: {error}") from None
    if not isinstance(document, dict) or document.get("format") != FORMAT:
        raise OuterFileError(f"Not a {FORMAT} file")
    if type(document.get("version")) is not int or document["version"] != VERSION:
        raise OuterFileError(f"{FORMAT} version {document.get('version')!r} is unknown; this reads version {VERSION}")
    if document.get("units") != "mm":
        raise OuterFileError(f"units must be mm, not {document.get('units')!r}")
    if not isinstance(document.get("name"), str) or not document["name"]:
        raise OuterFileError("The wing has no name")
    if not isinstance(document.get("source"), dict):
        raise OuterFileError("source must say what the sections came from")
    outboard, up, aft = _axes(document.get("axes"))
    names, kinds, points = _sections(document.get("sections"))
    count = points.shape[1]
    nose = document.get("nose_index")
    if type(nose) is not int or not 2 <= nose <= count - 3:
        raise OuterFileError(f"nose_index {nose!r} is not a point between the trailing edges ({count} points)")
    tip = document.get("tip_point")
    if tip is not None:
        tip = _numbers(tip, "tip_point")
        if tip.shape != (3,):
            raise OuterFileError("tip_point must be one point or null")
    inner_side = np.cross(aft, up)
    planes = tuple(_plane(name, loop, nose, inner_side if k == 0 else None)
                   for k, (name, loop) in enumerate(zip(names, points)))
    if planes[0].a @ aft <= 0:
        raise OuterFileError(f"The axes do not match the sections: aft points forward along {names[0]}")
    off = np.abs(points[0] @ outboard).max()
    if off > PLANAR_MM and not root_anywhere:
        raise OuterFileError(f"The first section, {names[0]}, stands up to {off:.3g} mm off the centre plane")
    _in_place(names, points, planes)
    _in_order(names, points, planes)
    if tip is not None and (planes[-1].origin - tip) @ planes[-1].n <= PLANAR_MM:
        raise OuterFileError(f"tip_point does not lie beyond the last section, {names[-1]}")
    return OuterSections(document["name"], document["source"], sha256(data).hexdigest(), outboard, up, aft, nose,
                         names, kinds, points, planes, tip)


def _numbers(values, what):
    """An array of finite numbers; strings and booleans are not numbers."""
    try:
        raw = np.array(values, dtype=object)
        if not all(type(v) in (int, float) for v in raw.ravel()):
            raise TypeError
        out = raw.astype(float)
    except (TypeError, ValueError, OverflowError):
        raise OuterFileError(f"{what} holds something other than [x, y, z] numbers") from None
    if not np.isfinite(out).all():
        raise OuterFileError(f"{what} holds a number that is not finite")
    return out


def _axes(axes):
    if not isinstance(axes, dict) or set(axes) != {"outboard", "up", "aft"}:
        raise OuterFileError("axes must give outboard, up and aft")
    out = [_numbers(axes[key], f"axes {key}") for key in ("outboard", "up", "aft")]
    for key, axis in zip(("outboard", "up", "aft"), out):
        if axis.shape != (3,) or sorted(np.abs(axis)) != [0.0, 0.0, 1.0]:
            raise OuterFileError(f"axes {key} is not a unit vector along a coordinate axis")
    if not np.array_equal(np.cross(out[1], out[2]), out[0]):
        raise OuterFileError("The axes are not those of a starboard half: outboard must be up x aft")
    return out


def _sections(sections):
    if not isinstance(sections, list) or len(sections) < 2:
        raise OuterFileError("A wing needs at least two sections")
    names, kinds, points = [], [], []
    for n, section in enumerate(sections):
        name = section.get("name") if isinstance(section, dict) else None
        if not isinstance(name, str) or not name:
            raise OuterFileError(f"Section {n + 1} has no name")
        if name in names:
            raise OuterFileError(f"Two sections are named {name}")
        kind = section.get("kind")
        if kind not in KINDS:
            raise OuterFileError(f"Section {name} is of unknown kind {kind!r}")
        if n == 0 and kind != KINDS[0]:
            raise OuterFileError(f"The first section, {name}, must be of kind wing, not {kind}")
        if kinds and KINDS.index(kind) < KINDS.index(kinds[-1]):
            raise OuterFileError(f"Section {name} ({kind}) comes after a {kinds[-1]} section")
        loop = _numbers(section.get("points"), f"Section {name}")
        if loop.ndim != 2 or loop.shape[1] != 3 or len(loop) < 5:
            raise OuterFileError(f"Section {name} is not a list of at least five [x, y, z] points")
        if points and len(loop) != len(points[0]):
            raise OuterFileError(f"Section {name} has {len(loop)} points where {names[0]} has {len(points[0])}")
        same = np.flatnonzero((np.diff(loop, axis=0) == 0).all(axis=1))
        if len(same):
            raise OuterFileError(f"Section {name} repeats its point {same[0]} as the next one")
        names.append(name)
        kinds.append(kind)
        points.append(loop)
    return tuple(names), tuple(kinds), np.array(points)


def _area_vector(loop):
    arm = loop - loop[0]
    return 0.5 * np.cross(arm[:-1], arm[1:]).sum(axis=0)


def _plane(name, loop, nose, root_normal):
    """The section's plane, its normal (a x b) on the inboard side, as its point order turns."""
    centre = loop.mean(axis=0)
    normal = np.linalg.svd(loop - centre, full_matrices=False)[2][2]
    off = np.abs((loop - centre) @ normal).max()
    if off > PLANAR_MM:
        raise OuterFileError(f"Section {name} is not planar: a point stands {off:.3g} mm off its plane")
    if normal @ _area_vector(loop) < 0:
        normal = -normal
    if root_normal is not None and normal @ root_normal <= 0:
        raise OuterFileError(f"Section {name} does not run from its upper trailing edge to the nose to the lower one")
    a = 0.5 * (loop[0] + loop[-1]) - loop[nose]
    a = a - (a @ normal) * normal
    plane = Plane(loop[nose], a, np.cross(normal, a))
    outline = plane.to_2d(loop)
    along = outline[:, 0]
    slack = BACK_FRACTION * 0.5 * (along[0] + along[-1])
    if along.min() < -slack:
        raise OuterFileError(f"In section {name}, point {nose} (nose_index) is not the most forward point: "
                             f"point {along.argmin()} is")
    for step, half in ((-1, along[nose::-1]), (1, along[nose:])):                 # from the nose aft
        back = np.flatnonzero(np.maximum.accumulate(half) - half > slack)
        if len(back):
            raise OuterFileError(f"Section {name} does not run from its upper trailing edge to the nose to the lower "
                                 f"one: point {nose + step * back[0]} turns back along the chord")
    if _crossing(outline):
        outline[:nose, 1] += OVERLAP_MM
        if at := _crossing(outline):
            raise OuterFileError(f"Section {name} crosses itself (between points {at[0]} and {at[1]}) by more than "
                                 f"{OVERLAP_MM:g} mm")
    return plane


def _crossing(outline):
    """The first two segments of a flat section, the trailing edge from its last point to its first among them, that
    touch without being neighbours, or None."""
    closed = np.vstack([outline, outline[:1]])
    last = len(outline) - 1
    sharp = np.array_equal(outline[0], outline[-1])          # then segments 0 and last - 1 are the neighbours
    return next(((i, j) for i, j, _, _ in _segment_crossings(closed, closed, same=True)
                 if not (i == 0 and j >= last - sharp)), None)


def _in_place(names, points, planes):
    """Refuse a section whose points stand elsewhere along the chord than the first section's."""
    along = np.array([plane.to_2d(loop)[:, 0] for loop, plane in zip(points, planes)])
    along /= 0.5 * (along[:, :1] + along[:, -1:])
    drift = np.abs(along - along[0])
    k, n = np.unravel_index(drift.argmax(), drift.shape)
    if drift[k, n] > PLACE_FRACTION:
        raise OuterFileError(f"In section {names[k]}, point {n} stands {drift[k, n]:.2g} of the chord from its place "
                             f"on {names[0]}")


def _in_order(names, points, planes):
    """Refuse sections that repeat, step back or cross."""
    for k in range(len(names) - 1):
        shared = np.flatnonzero((points[k] == points[k + 1]).all(axis=1))
        if len(shared):
            raise OuterFileError(f"Section {names[k + 1]} repeats {names[k]} (point {shared[0]} is the same)")
        ahead = (planes[k].origin - points[k + 1].mean(axis=0)) @ planes[k].n
        behind = (points[k].mean(axis=0) - planes[k + 1].origin) @ planes[k + 1].n
        if ahead <= PLANAR_MM or behind <= PLANAR_MM:
            raise OuterFileError(f"Section {names[k + 1]} repeats {names[k]} or does not stand outboard of it")
    for k, plane in enumerate(planes):
        side = (points[k + 1:] - plane.origin) @ plane.n
        for m in np.flatnonzero((side.min(axis=1) <= 0) & (side.max(axis=1) >= 0)) + k + 1:
            if _cross(points[k], plane, points[m], planes[m]):
                raise OuterFileError(f"Sections {names[k]} and {names[m]} cross")


def _cross(first, p, second, q):
    """Whether two flat sections share a point: on the line where their planes meet, the stretches inside each
    overlap."""
    along = np.cross(p.n, q.n)
    stretches = []
    for loop, other in ((first, q), (second, p)):
        loop = np.vstack([loop, loop[:1]])
        side = (loop - other.origin) @ other.n
        hit = np.flatnonzero((side[:-1] < 0) != (side[1:] < 0))
        f = side[hit] / (side[hit] - side[hit + 1])
        at = np.sort((loop[hit] + f[:, None] * (loop[hit + 1] - loop[hit])) @ along)
        stretches.append(at.reshape(-1, 2))
    return any(a[0] <= b[1] and b[0] <= a[1] for a in stretches[0] for b in stretches[1])
