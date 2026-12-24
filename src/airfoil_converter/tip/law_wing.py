"""The outer skin of a tip bundle as outer sections (outer_file), for the inner bodies offset from it.

The wing's sections are the bundle's own, as placed. The cap's are rings of its law at the profile parameters of the
last wing section's points, so every row runs on from the wing into the cap, closer together toward the tip.
"""

from __future__ import annotations

import json
from hashlib import sha256

import numpy as np

from . import layout, offset
from .guides import to_direction, to_part
from .outer_file import FORMAT, KINDS, VERSION, OuterSections, _plane

SEAM_SAMPLES = 40001             # of the profile parameter, to find each row's own at the attachment


def _nearest_axis(direction):
    axis = np.zeros(3)
    k = int(np.argmax(np.abs(direction)))
    axis[k] = np.sign(direction[k])
    return axis


def _parameters(law, skin, rows):
    """The law's profile parameter of each row (nose first) of one skin of the attachment section."""
    from scipy.spatial import cKDTree

    u = np.linspace(0.0, 1.0, SEAM_SAMPLES)
    curve = to_part(law, law.evaluate(skin, u, 0.0)["P"])
    near = np.clip(cKDTree(curve).query(rows)[1], 1, SEAM_SAMPLES - 2)
    step = curve[near + 1] - curve[near - 1]
    found = u[near] + ((rows - curve[near]) * step).sum(axis=1) / (step * step).sum(axis=1) * (u[near + 1] - u[near - 1])
    found[0], found[-1] = 0.0, 1.0
    return found


def outer_wing(context):
    """OuterSections of a tip bundle from build._build_outer's context, and the bytes of their wing-outer-sections file.

    The format wants the root section in the centre plane. A wing that starts elsewhere is offset all the same, but the
    reader refuses its file."""
    law, count = context["law"], context["wing_count"]
    wing = np.array([section.points for section in context["build"].sections[:count]], float)
    nose = (wing.shape[1] - 1) // 2
    first, last = wing[0], wing[-1]
    aft = _nearest_axis(0.5 * (first[0] + first[-1]) - first[nose])
    outboard = _nearest_axis(to_direction(law, law.span) if count == 1 else wing[1, nose] - first[nose])
    if abs(outboard @ aft) > 0.5:
        raise offset.OffsetRefusal("The wing's sections do not stand across its span")
    up = np.cross(aft, outboard)
    skins = [law.upper, law.lower]
    middle = lambda skin: to_part(law, law.evaluate(skin, 0.5, [0.0])["P"])[0]  # noqa: E731
    if np.linalg.norm(last - middle(skins[0]), axis=1).argmin() > nose:
        skins.reverse()
    parameters = [_parameters(law, skins[0], last[nose::-1])[::-1], _parameters(law, skins[1], last[nose:])]
    steps = layout.cap_sigma_steps(law.reach)         # the settings' own count is for the outer Boundary only
    spans = law.reach * (1 - (1 - np.arange(1, steps) / steps) ** 2)
    rings = [to_part(law, np.vstack([law.evaluate(skins[0], parameters[0], s)["P"],
                                     law.evaluate(skins[1], parameters[1][1:], s)["P"]])) for s in spans]
    points = np.concatenate([wing, rings])
    if law.sharp_trailing_edge:
        points[:, -1] = points[:, 0]
    if (first[nose // 2] - first[-1 - nose // 2]) @ up < 0:
        points = points[:, ::-1]              # a port wing: seen from its own side, its lower skin comes first
    winglet = context["attachment_s_mm"]
    kinds = [KINDS[int(winglet is not None and s > winglet + 1e-9)] for s in context["wing_s"]] + ["cap"] * len(rings)
    names = [f"{kind}_s{n:03d}" for n, kind in enumerate(kinds)]
    tip = to_part(law, law.tip_point)
    document = {"format": FORMAT, "version": VERSION, "units": "mm", "name": context["name"],
                "source": {"generator": "airfoil_converter.tip.law_wing", "input_sha256": context["input_sha256"]},
                "axes": {"outboard": outboard.tolist(), "up": up.tolist(), "aft": aft.tolist()}, "nose_index": nose,
                "sections": [{"name": name, "kind": kind, "points": loop.tolist()}
                             for name, kind, loop in zip(names, kinds, points)], "tip_point": tip.tolist()}
    data = (json.dumps(document) + "\n").encode("ascii")
    inboard = np.cross(aft, up)
    planes = tuple(_plane(name, loop, nose, inboard if k == 0 else None)
                   for k, (name, loop) in enumerate(zip(names, points)))
    return OuterSections(context["name"], document["source"], sha256(data).hexdigest(), outboard, up, aft, nose,
                         tuple(names), tuple(kinds), points, planes, tip), data
