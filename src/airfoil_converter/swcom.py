"""The only module that talks to SolidWorks.

Everything COM-shaped is confined here, behind plain data. ``pywin32`` is
imported inside a ``try`` so this module imports anywhere — the tests run on
Linux — and :func:`is_available` reports whether it is really usable.

Everything below about this connection was established by probe rather than
guessed, and each point is load-bearing:

* **Attach through the Running Object Table, never a ProgID.** This machine
  carries SolidWorks 2024, 2025 and 2026 side by side. The unversioned
  ``SldWorks.Application`` ProgID resolves to whichever registered last, which
  is not necessarily the one on screen. Every live session instead publishes a
  moniker named ``SolidWorks_PID_<pid>``, and that name is the same across
  versions.
* **The table hands back an IUnknown.** ``dynamic.Dispatch`` cannot ask it for
  type information until it has been asked for its IDispatch face.
* **A zero-argument method is a property get — usually.** Late binding turns
  ``RevisionNumber()`` into a plain string attribute and ``ActiveDoc`` into a
  document object, and *invoking* either raises "Member not found". But a
  member that returns nothing (``ReleaseSelectionAccess``) or an array
  (``GetEdges``, ``GetTessTriangles``) comes back as an uncalled method
  object, and reading it as a value silently does nothing, or hands a method
  to a ``for`` loop. Three afternoons went on those. :func:`call` now tells
  the two apart by what came back rather than by guessing the member's kind.
* **Two calls need their arguments typed by hand.** ``ModifyDefinition`` takes
  a component that is absent for a part, and a plain ``None`` there is a type
  mismatch; it needs a null of dispatch type. ``GetObjectByPersistReference3``
  has an out parameter that must be supplied as a by-reference integer. Both
  were found by probe, and both are silent until they are not.
* **What was clicked is settled by asking the object, not by its type
  number.** ``GetSelectedObjectType3`` is a long list of constants, and getting
  one wrong would be silent. So a vertex is whatever answers ``GetPoint``, an
  edge whatever answers ``GetCurve``, a sketch line whatever answers
  ``GetStartPoint2``; the type numbers only supply a noun for a refusal
  message. Run ``python -m airfoil_converter.swcom --selection`` to see what
  any click actually offers.
"""

from __future__ import annotations

import hashlib
import math
import os
import queue
import re
import sys
import threading
import time
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Set, Tuple, TypeVar, Union

try:  # pragma: no cover - exercised only on Windows with pywin32 present
    import pythoncom
    import win32com.client.dynamic as _dynamic
    from win32com.client import VARIANT

    _IMPORT_ERROR: Optional[str] = None
except ImportError as exc:  # pragma: no cover - the Linux and no-pywin32 path
    pythoncom = None  # type: ignore[assignment]
    _dynamic = None  # type: ignore[assignment]
    VARIANT = None  # type: ignore[assignment]
    _IMPORT_ERROR = str(exc)

T = TypeVar("T")
Vec3 = Tuple[float, float, float]

# SolidWorks majors advance by one a year: 32 is 2024, 33 is 2025, 34 is 2026.
MINIMUM_MAJOR = 34
HIGHEST_TESTED_MAJOR = 34
_YEAR_OFFSET = 1992

MONIKER_PREFIX = "solidworks_pid_"
_MONIKER = re.compile(r"^SolidWorks_PID_(\d+)$", re.IGNORECASE)

CURVE_TYPE_NAME = "CurveInFile"
COMPOSITE_TYPE_NAME = "CompositeCurve"
FOLDER_TYPE_NAME = "FtrFolder"

# A folder in the tree is two features: the folder and a closing tag after
# everything it holds. The tag is an implementation detail of the walk and is
# never shown or counted. Its name usually ends in this, but not always: see
# :func:`_closes_folder`.
FOLDER_END_TAG = "___EndTag___"

# swFeatureTreeFolderType_e. Only "containing" is any use here, and on SolidWorks
# 2026 it is the only value that makes a folder around what is selected: 1 makes
# an empty one, 3 hands back the Surface Bodies folder, 0 does nothing. The
# numbers were read off a live session rather than trusted to the header.
FOLDER_CONTAINING = 2

# Composite Curve reads its inputs from the selection, and only from selection
# mark 1. At mark 0 it returns False and says nothing about why.
COMPOSITE_SELECT_MARK = 1

# A loft reads its profiles from selection mark 1 and its guide curves from
# mark 2, as the Loft property page does.
LOFT_PROFILE_MARK = 1
LOFT_GUIDE_MARK = 2
LOFT_TYPE_NAME = "Blend"
LOFT_SURFACE_TYPE_NAME = "BlendRefSurface"
# What a knit calls itself in the tree, read off one made on SolidWorks 2026 on
# 2026-09-22. A capped loft is a body under this type, not under a loft's.
KNIT_TYPE_NAME = "SewRefSurface"

BOUNDARY_TYPE_NAME = "NetBlend"
BOUNDARY_MARK_STRIDE = 8192
BOUNDARY_GLOBAL_INFLUENCE = 32
TIP_TOLERANCE_MM = 1e-5
GUIDE_TANGENT_LIMIT_DEG = 0.1
SW_OBJECT_SAME = 1
SW_SELECT_VERTEX = 3
SW_SELECT_SKETCH_POINT = 25
SW_SKETCH_FULLY_DEFINED = 3
SW_LENGTH_MM = 0
SW_FRACTION_DECIMAL = 1

# Values read out of the SolidWorks 2026 constant library (swconst.tlb) rather
# than remembered: swGuideCurveInfluence_e, swFeatureSuppressionAction_e,
# swInConfigurationOpts_e, swOpenDocOptions_e, swSaveAsOptions_e,
# swDocumentTypes_e.
GUIDE_TO_NEXT_GUIDE = 0
GUIDE_TO_NEXT_SHARP = 1
GUIDE_TO_NEXT_EDGE = 2
GUIDE_GLOBAL = 3
SUPPRESS = 0
UNSUPPRESS = 1
THIS_CONFIGURATION = 1
SW_DOC_PART = 1
OPEN_SILENT = 1
SAVE_SILENT = 1
SAVE_AS_COPY = 2

# swMoveRollbackBarTo_e, read off the same library. The bar goes after the
# wing's last curve feature to reload them, and to the end afterwards. Not to
# its "previous position": on SolidWorks 2026 that call answers True and
# moves nothing, which left a part rolled back after every push.
ROLLBACK_TO_END = 1
ROLLBACK_TO_PREVIOUS = 2
ROLLBACK_BEFORE_FEATURE = 3
ROLLBACK_AFTER_FEATURE = 4

# -- capping a surface loft into a solid ------------------------------------
#
# Run on SolidWorks 2026 on 2026-09-22, against a copy of the real part, so
# what follows is what happened rather than what the help promises.
#
# A solid loft SolidWorks refuses can be built as the surface loft it always
# accepts, a cap over each end, and a knit of the three. The caps were the
# whole difficulty. Neither InsertFillSurface2 nor InsertPlanarRefSurface will
# take a composite curve as a boundary, or the curves it joins: both refuse in
# no time at all, even on an end loop that is perfectly flat. What they take
# is the loft body's own end edges, selected as entities. Both ends of a wing
# are flat, so the cap is a planar surface — IModelDoc2::InsertPlanarRefSurface,
# no arguments, a boolean back, 0.2 s. A fill over the same edges works too and
# is slower, so it is not used.

# swBodyType_e, as the help's own examples name it and as a part answered on
# 2026-09-22: solid bodies at 0, sheet bodies at 1.
SOLID_BODY = 0
SHEET_BODY = 1

# A cap has to span the end it is put across, and the only way to know that it
# did is its area. Half the profile's own area is the line, which is nowhere
# near anything real: a cap that spans the section comes out within a percent
# of the polygon through the profile's points, and the one that sent this here
# was 0.078 mm² against 4,046.8 — a face across a sliver's little loop rather
# than across the wing.
CAP_AREA_SHARE = 0.5

# An end loop's edges lie in the plane of the profile the loft ran through
# there; the edges that run root to tip do not. This is how far off that plane
# an end point may sit and still count as on it, in millimetres. The edges
# meet the profile exactly, so the margin is only for arithmetic.
END_PLANE_TOL = 0.05

# The knit's inputs are selected by body name, as SURFACEBODY. IBody2 has no
# Select4, and Select2 raises through pywin32, so a body cannot select itself;
# it is picked out by the name it carries instead.
KNIT_SELECT_MARK = 1
SURFACE_BODY_TYPE = "SURFACEBODY"
# The knit tolerance and gap range, in metres: 1e-4 m is 0.1 mm, the upper
# limit the help gives and what its example passes. Proven at that value.
KNIT_TOLERANCE = 1e-4
KNIT_GAP_RANGE = 1e-4

# SolidWorks holds curve points in metres however the file is written, so
# everything crossing this boundary is scaled. The file says "175.000000mm"
# and the part reads back 0.175.
MM_PER_METRE = 1000.0


class SolidWorksError(Exception):
    """Something about the SolidWorks connection did not work."""

    def __init__(self, *args: Any, diagnostics: Optional[Dict[str, Any]] = None) -> None:
        super().__init__(*args)
        self.diagnostics = diagnostics


class NotAvailable(SolidWorksError):
    """pywin32 is not installed, or this is not Windows."""


class NotRunning(SolidWorksError):
    """No SolidWorks session is reachable."""


class WrongVersion(SolidWorksError):
    """Every reachable session is older than this app supports."""


class NotASolid(SolidWorksError):
    """A knit that ran, made its feature, and left a sheet body behind.

    Not a knit SolidWorks refused: the surfaces were sewn, they simply did not
    close anything. Worth a name of its own because what to do about it is
    different — an end that did not close may well close with fewer guides.
    """


def is_available() -> bool:
    return pythoncom is not None


def unavailable_reason() -> str:
    if is_available():
        return ""
    return _IMPORT_ERROR or "pywin32 is not installed, so SolidWorks cannot be reached."


# -- pure helpers, testable without SolidWorks ------------------------------


def parse_revision(text: str) -> Tuple[int, ...]:
    """``"34.0.0"`` -> ``(34, 0, 0)``."""
    parts = str(text).strip().split(".")
    try:
        numbers = tuple(int(p) for p in parts if p != "")
    except ValueError:
        raise SolidWorksError(f"Could not read a version out of {text!r}.") from None
    if not numbers:
        raise SolidWorksError(f"Could not read a version out of {text!r}.")
    return numbers


def release_year(major: int) -> int:
    """The marketing year for a major revision. Display only, never a decision.

    Holds for the three installs on this machine. Being display-only, a broken
    convention costs one wrong word in a message and nothing else.
    """
    return major + _YEAR_OFFSET


def version_label(revision: Sequence[int]) -> str:
    return f"SolidWorks {release_year(revision[0])} (revision {'.'.join(str(n) for n in revision)})"


def is_solidworks_moniker(name: str) -> bool:
    return bool(_MONIKER.match(name or ""))


def pid_from_moniker(name: str) -> int:
    match = _MONIKER.match(name or "")
    if match is None:
        raise SolidWorksError(f"{name!r} is not a SolidWorks moniker.")
    return int(match.group(1))


@dataclass(frozen=True)
class Candidate:
    """One reachable session, described without holding a COM pointer."""

    moniker: str
    pid: int
    revision: Tuple[int, ...]
    has_active_doc: bool = False
    app: Any = field(default=None, compare=False, repr=False)


def meets_minimum(revision: Sequence[int]) -> bool:
    return bool(revision) and revision[0] >= MINIMUM_MAJOR


def is_newer_than_tested(revision: Sequence[int]) -> bool:
    return bool(revision) and revision[0] > HIGHEST_TESTED_MAJOR


def choose(candidates: Sequence[Candidate]) -> Candidate:
    """Pick the session to drive: the newest one that clears the floor.

    Never refuses a version for being too new. A 2027 install reports 35 and is
    used exactly as 2026 is; the API this app leans on has been stable across
    many releases, so the realistic failure there is changed behaviour, not a
    missing member, and locking the user out would cost everything and buy
    nothing.
    """
    if not candidates:
        raise NotRunning(
            "No running SolidWorks was found. Open the part you want the curves in."
        )

    usable = [c for c in candidates if meets_minimum(c.revision)]
    if not usable:
        found = ", ".join(sorted({version_label(c.revision) for c in candidates}))
        raise WrongVersion(
            f"Found {found}. This needs SolidWorks {release_year(MINIMUM_MAJOR)} "
            f"(revision {MINIMUM_MAJOR}) or newer."
        )

    # Newest first; a session with a document open wins a tie, because that is
    # almost certainly the window the user is looking at. PID last, only so the
    # choice is deterministic when nothing else separates them.
    return sorted(usable, key=lambda c: (c.revision, c.has_active_doc, -c.pid), reverse=True)[0]


# -- talking to COM ---------------------------------------------------------


def call(obj: Any, name: str, *args: Any) -> Any:
    """Reach a member of a late-bound COM object.

    Attribute access already invokes a zero-argument member, so ``Name``,
    ``RevisionNumber`` and ``GetNextFeature`` all come back as their results.
    Testing ``callable`` and invoking would be wrong: a member returning a
    document is itself callable, and calling it raises "Member not found".

    Not every argument-less member is invoked that way, though. One that
    returns nothing, or an array — ``ReleaseSelectionAccess``, ``GetEdges``,
    ``GetTessTriangles`` on SolidWorks 2026 — comes back as a bound method
    that has not run. A value never looks like that, so a method object is
    the one thing it is safe to call.
    """
    member = getattr(obj, name)
    if args:
        return member(*args)
    if type(member).__name__ == "method":
        return member()
    return member


def _dispatch(raw: Any) -> Any:
    return _dynamic.Dispatch(raw.QueryInterface(pythoncom.IID_IDispatch))


def _null_dispatch() -> Any:
    """An absent COM object, typed. A bare None is a type mismatch."""
    return VARIANT(pythoncom.VT_DISPATCH, None)


def _out_long() -> Any:
    """A by-reference integer for an out parameter SolidWorks insists on."""
    return VARIANT(pythoncom.VT_BYREF | pythoncom.VT_I4, 0)


def _same_com_identity(left: Any, right: Any) -> bool:
    if left is right:
        return True
    if pythoncom is None or left is None or right is None:
        return False
    # IUnknown is COM's identity interface. ActiveDoc and NewDocument can
    # return different Python wrappers for the very same open document.
    return (
        left._oleobj_.QueryInterface(pythoncom.IID_IUnknown)
        == right._oleobj_.QueryInterface(pythoncom.IID_IUnknown)
    )


def _feature_error(feature: Any) -> Tuple[int, bool]:
    warning = VARIANT(pythoncom.VT_BYREF | pythoncom.VT_BOOL, False)
    result = call(feature, "GetErrorCode2", warning)
    if isinstance(result, tuple):
        return int(result[0]), bool(result[1])
    return int(result), bool(warning.value)


def _xyz_metres(point_mm: Sequence[float]) -> Tuple[float, ...]:
    coords = tuple(float(value) / MM_PER_METRE for value in point_mm)
    if len(coords) != 3 or not all(map(math.isfinite, coords)):
        raise SolidWorksError("Expected three finite coordinates in millimetres.")
    return coords


def find_candidates(out_unreachable: "Optional[List[Tuple[str, str]]]" = None, *,
                    pid: Optional[int] = None, require_single: bool = False) -> List[Candidate]:
    """Probe running sessions, optionally limited by PID or an unambiguous ROT.

    ``Dispatch("SldWorks.Application")`` would *start* a copy of SolidWorks, so
    the table is the only way in: nothing here creates anything.
    """
    if not is_available():
        raise NotAvailable(unavailable_reason())

    table = pythoncom.GetRunningObjectTable()
    context = pythoncom.CreateBindCtx(0)
    found: List[Candidate] = []
    unreachable: List[Tuple[str, str]] = [] if out_unreachable is None else out_unreachable

    targets = []
    for moniker in table.EnumRunning():
        try:
            name = moniker.GetDisplayName(context, None)
        except pythoncom.com_error:
            continue
        if not is_solidworks_moniker(name):
            continue
        session_pid = pid_from_moniker(name)
        if pid is None or session_pid == pid:
            targets.append((name, moniker, session_pid))

    if len(targets) > 1:
        if pid is not None:
            raise SolidWorksError(f"Multiple SolidWorks ROT entries match PID {pid}.")
        if require_single:
            pids = ", ".join(str(value) for value in sorted({target[2] for target in targets}))
            raise SolidWorksError(f"Multiple SolidWorks sessions are registered (PIDs {pids}). Use --pid.")

    for name, moniker, session_pid in targets:
        # One unresponsive session — sitting on a modal dialog, say — must not
        # sink the whole scan. It is skipped, but never silently: a session
        # that vanishes without explanation is the hardest kind of bug to
        # place later.
        try:
            app = _dispatch(table.GetObject(moniker))
            revision = parse_revision(call(app, "RevisionNumber"))
            has_doc = call(app, "ActiveDoc") is not None
        except (pythoncom.com_error, SolidWorksError, AttributeError) as exc:
            unreachable.append((name, str(exc)))
            continue

        found.append(
            Candidate(
                moniker=name,
                pid=session_pid,
                revision=revision,
                has_active_doc=has_doc,
                app=app,
            )
        )
    return found


@dataclass(frozen=True)
class DocInfo:
    title: str
    path: str
    doc_type: int

    @property
    def is_part(self) -> bool:
        return self.doc_type == 1  # swDocPART

    @property
    def is_saved(self) -> bool:
        return bool(self.path)


@dataclass(frozen=True)
class FeatureInfo:
    name: str
    type_name: str

    @property
    def is_curve(self) -> bool:
        return self.type_name in (CURVE_TYPE_NAME, COMPOSITE_TYPE_NAME)

    @property
    def is_composite(self) -> bool:
        return self.type_name == COMPOSITE_TYPE_NAME


# -- what a click in SolidWorks comes back as -------------------------------
#
# Plain data, in millimetres, so the pick can be reasoned about and tested on a
# machine with no CAD package. Nothing below holds a COM pointer.


@dataclass(frozen=True)
class PickedPoint:
    where: Vec3


@dataclass(frozen=True)
class PickedLine:
    start: Vec3
    end: Vec3


@dataclass(frozen=True)
class PickedPlane:
    normal: Vec3
    root: Vec3


@dataclass(frozen=True)
class Refused:
    """Something was selected, but not something this step can use."""

    what: str


Picked = Union[PickedPoint, PickedLine, PickedPlane, Refused]

# Only ever used to put a noun in a refusal, never to decide how to read
# something — that is done by asking the object itself, below. So a number
# missing or wrong here costs one imprecise word in one message, and nothing
# else. swSelectType_e; 1, 2, 3, 4, 24 and 25 are what the probe reported.
SELECTION_NAMES = {
    1: "an edge",
    2: "a face",
    3: "a corner",
    4: "a plane",
    5: "an axis",
    6: "a reference point",
    9: "a sketch",
    24: "a sketch curve",
    25: "a sketch point",
}


def transform_point(data: Sequence[float], point: Vec3) -> Vec3:
    """Put a point through a SolidWorks transform.

    ``IMathTransform.ArrayData`` is sixteen doubles: nine of rotation, three of
    translation, then a scale. Sketch geometry reports itself in the sketch's
    own coordinates, and this is what carries it back into the model's.

    **The rotation is stored by columns.** The first three values are where the
    local X axis ends up, the next three the local Y, the next three the local
    Z. Reading them as rows instead transposes the rotation, which is silent on
    the Front plane because its transform is the identity, and wrong on every
    other plane: the probe reported the Top plane's normal as -Y and the Right
    plane's as -X before this was turned the right way round.
    """
    r = [float(v) for v in data[:9]]
    tx, ty, tz = (float(v) for v in data[9:12])
    s = float(data[12]) if len(data) > 12 else 1.0
    x, y, z = point
    return (
        s * (r[0] * x + r[3] * y + r[6] * z) + tx,
        s * (r[1] * x + r[4] * y + r[7] * z) + ty,
        s * (r[2] * x + r[5] * y + r[8] * z) + tz,
    )


def plane_through(points: Sequence[Vec3]) -> Tuple[Vec3, Vec3]:
    """A point on the plane a loop lies in, and its unit normal.

    Newell's normal, which is the area-weighted one: it uses every point
    rather than three of them, so a nose where the points crowd together
    cannot tilt it.
    """
    count = len(points)
    if count < 3:
        raise SolidWorksError("A plane needs at least three points.")
    middle = tuple(sum(p[c] for p in points) / count for c in range(3))
    nx = ny = nz = 0.0
    for a, b in zip(points, list(points[1:]) + [points[0]]):
        nx += (a[1] - b[1]) * (a[2] + b[2])
        ny += (a[2] - b[2]) * (a[0] + b[0])
        nz += (a[0] - b[0]) * (a[1] + b[1])
    size = (nx * nx + ny * ny + nz * nz) ** 0.5
    if size <= 1e-12:
        raise SolidWorksError("These points do not lie in a plane of their own.")
    return middle, (nx / size, ny / size, nz / size)  # type: ignore[return-value]


def _off_plane(point: Vec3, plane: Tuple[Vec3, Vec3]) -> float:
    (mx, my, mz), (nx, ny, nz) = plane
    return abs((point[0] - mx) * nx + (point[1] - my) * ny + (point[2] - mz) * nz)


def area_in_plane(points: Sequence[Vec3], plane: Tuple[Vec3, Vec3]) -> float:
    """How much area a loop of points encloses in its own plane.

    Two axes across the plane, the points laid on them, and the shoelace sum:
    the loop closes back to its first point whether or not it repeats it.
    """
    middle, normal = plane
    # Any direction not along the normal will do for the first axis.
    aside = (0.0, 0.0, 1.0) if abs(normal[2]) < 0.9 else (1.0, 0.0, 0.0)
    ux = normal[1] * aside[2] - normal[2] * aside[1]
    uy = normal[2] * aside[0] - normal[0] * aside[2]
    uz = normal[0] * aside[1] - normal[1] * aside[0]
    size = (ux * ux + uy * uy + uz * uz) ** 0.5
    if size <= 1e-12:
        return 0.0
    u = (ux / size, uy / size, uz / size)
    v = (normal[1] * u[2] - normal[2] * u[1],
         normal[2] * u[0] - normal[0] * u[2],
         normal[0] * u[1] - normal[1] * u[0])
    flat = [
        (sum((p[c] - middle[c]) * u[c] for c in range(3)),
         sum((p[c] - middle[c]) * v[c] for c in range(3)))
        for p in points
    ]
    twice = 0.0
    for a, b in zip(flat, flat[1:] + flat[:1]):
        twice += a[0] * b[1] - b[0] * a[1]
    return abs(twice) / 2.0


def _try(obj: Any, name: str, *args: Any) -> Any:
    """A member the object may simply not have.

    What was clicked is worked out by asking it what it can do, rather than by
    trusting a table of type numbers. A vertex has ``GetPoint``, an edge has
    ``GetCurve``, a sketch line has ``GetStartPoint2``; anything else answers
    this with None.
    """
    if obj is None:
        return None
    try:
        return call(obj, name, *args)
    except Exception:  # noqa: BLE001 - "no such member" is the answer, not a fault
        return None


def _closes_folder(feature: Any, name: str, seen: Set[str]) -> bool:
    """Is this folder feature the tag that closes a folder, not one opening?

    Not by its name alone. A tag is named after the folder as SolidWorks first
    made it, ``Folder3___EndTag___``, and once that folder has been renamed a
    part opened again hands ``Folder3`` out afresh; the new folder's tag
    cannot have the name, so it gets ``Folder3___EndTag___0``. Read as a
    folder opening, that tag swallowed everything after it, and arranging the
    tree deleted and renamed the wrong folders (the user's wing part,
    2026-09-24). Both features answer with the same contents, so a folder
    whose first item has already gone past is the closing one.
    """
    held = _try(_try(feature, "GetSpecificFeature2"), "GetFeatures")
    if held:
        first = _try(held[0], "Name")
        if first is not None:
            return str(first) in seen
    # An empty folder has only its name to go by.
    return FOLDER_END_TAG in name


def _in_mm(values: Sequence[float]) -> Vec3:
    return (
        float(values[0]) * MM_PER_METRE,
        float(values[1]) * MM_PER_METRE,
        float(values[2]) * MM_PER_METRE,
    )


def _interpret(manager: Any, index: int) -> Picked:
    obj = call(manager, "GetSelectedObject6", index, -1)
    if obj is None:
        return Refused("something this app cannot read")
    for reader in (_as_plane, _as_line, _as_point):
        found = reader(manager, index, obj)
        if found is not None:
            return found
    type_id = _try(manager, "GetSelectedObjectType3", index, -1)
    return Refused(SELECTION_NAMES.get(int(type_id or 0), "something this app cannot use"))


def _as_plane(manager: Any, index: int, obj: Any) -> Optional[PickedPlane]:
    surface = _try(obj, "GetSurface")
    if surface is not None and _try(surface, "IsPlane"):
        # PlaneParams runs normal first, then a root point on the plane. Probed
        # against the six faces of a box: the first three always come back a
        # unit vector along an axis, the last three a corner of the box.
        params = _try(surface, "PlaneParams")
        if params is not None and len(params) >= 6:
            normal = (float(params[0]), float(params[1]), float(params[2]))
            return PickedPlane(normal=normal, root=_in_mm(params[3:6]))
        return None

    # A reference plane arrives as a feature, and carries its frame as a
    # transform rather than as parameters. Its local Z is the normal, which is
    # read by sending the local origin and a step along Z through the same
    # transform rather than by picking the rotation apart.
    data = _try(_try(_try(obj, "GetSpecificFeature2"), "Transform"), "ArrayData")
    if data is None or len(data) < 12:
        return None
    root = transform_point(data, (0.0, 0.0, 0.0))
    tip = transform_point(data, (0.0, 0.0, 1.0))
    return PickedPlane(
        normal=(tip[0] - root[0], tip[1] - root[1], tip[2] - root[2]),
        root=_in_mm(root),
    )


def _as_line(manager: Any, index: int, obj: Any) -> Optional[PickedLine]:
    # An edge and a sketch segment both answer GetCurve, and that is what keeps
    # arcs and splines out: only a straight one says IsLine. They part company
    # over their ends — an edge has vertices, a sketch segment has points — so
    # both are tried, and the sketch is not reached by falling off the edge.
    curve = _try(obj, "GetCurve")
    if curve is None or not _try(curve, "IsLine"):
        return None

    start = _try(_try(obj, "GetStartVertex"), "GetPoint")
    end = _try(_try(obj, "GetEndVertex"), "GetPoint")
    if start is not None and end is not None:
        return PickedLine(start=_in_mm(start), end=_in_mm(end))

    to_model = _sketch_transform(manager, index, obj)
    start = _sketch_coords(_try(obj, "GetStartPoint2"), to_model)
    end = _sketch_coords(_try(obj, "GetEndPoint2"), to_model)
    if start is None or end is None:
        return None
    return PickedLine(start=start, end=end)


def _as_point(manager: Any, index: int, obj: Any) -> Optional[PickedPoint]:
    where = _try(obj, "GetPoint")
    if where is not None and len(where) >= 3:
        return PickedPoint(where=_in_mm(where))

    coords = _sketch_coords(obj, _sketch_transform(manager, index, obj))
    return None if coords is None else PickedPoint(where=coords)


def _sketch_transform(manager: Any, index: int, obj: Any) -> Optional[Sequence[float]]:
    """Sketch coordinates to model coordinates, if this thing is in a sketch."""
    sketch = _try(manager, "GetSelectedObjectsSketch", index) or _try(obj, "GetSketch")
    inverse = _try(_try(sketch, "ModelToSketchTransform"), "Inverse")
    return _try(inverse, "ArrayData")


def _sketch_coords(obj: Any, to_model: Optional[Sequence[float]]) -> Optional[Vec3]:
    x, y, z = _try(obj, "X"), _try(obj, "Y"), _try(obj, "Z")
    if x is None or y is None or z is None or to_model is None:
        return None
    return _in_mm(transform_point(to_model, (float(x), float(y), float(z))))


@dataclass
class Suppressed:
    """What one feature's suppression was, and the feature itself.

    The feature rather than its name: a name is not always enough to find it
    again, and this is what a restore has to work through.
    """

    name: str
    feature: Any = field(repr=False)
    suppressed: bool = False


class Session:
    """One connected SolidWorks. Only ever touched from the worker thread."""

    def __init__(self, app: Any, revision: Tuple[int, ...], pid: int) -> None:
        self._app = app
        self.revision = revision
        self.pid = pid
        self._owned_part: Any = None
        self._boundary_build = False

    @property
    def label(self) -> str:
        return version_label(self.revision)

    def active_document(self) -> Optional[DocInfo]:
        doc = call(self._app, "ActiveDoc")
        return None if doc is None else self._describe(doc)

    def documents(self) -> List[DocInfo]:
        out: List[DocInfo] = []
        doc = call(self._app, "GetFirstDocument")
        guard = 0
        while doc is not None and guard < 200:
            guard += 1
            out.append(self._describe(doc))
            doc = call(doc, "GetNext")
        return out

    @staticmethod
    def _describe(doc: Any) -> DocInfo:
        return DocInfo(
            title=call(doc, "GetTitle"),
            path=call(doc, "GetPathName"),
            doc_type=int(call(doc, "GetType")),
        )

    def new_part(self) -> DocInfo:
        """Create an unsaved part in the attached session and bind writes to it."""
        self._boundary_build = True
        self._owned_part = None
        template = call(self._app, "GetDocumentTemplate", SW_DOC_PART, "", 0, 0.0, 0.0)
        if not template or not os.path.isfile(template):
            raise SolidWorksError(f"No usable SolidWorks part template at {template!r}.")

        # Capture open identities before NewDocument. A same-title foreign
        # part, including an unsaved one, must never be mistaken for our part.
        existing = []
        previous = call(self._app, "ActiveDoc")
        doc = call(self._app, "GetFirstDocument")
        while doc is not None:
            existing.append(doc)
            if len(existing) >= 5000:
                raise SolidWorksError("Could not establish the open SolidWorks documents.")
            doc = call(doc, "GetNext")

        doc = call(self._app, "NewDocument", template, 0, 0.0, 0.0)
        if doc is None or _same_com_identity(doc, previous) or any(
            _same_com_identity(doc, item) for item in existing
        ):
            raise SolidWorksError("SolidWorks did not create a new part.")
        info = self._describe(doc)
        if not info.is_part or info.is_saved:
            raise SolidWorksError("SolidWorks did not create an unsaved part.")

        self._owned_part = doc
        try:
            call(self._active(), "SetUnits", SW_LENGTH_MM, SW_FRACTION_DECIMAL, 0, 6, False)
        except Exception:
            self._owned_part = None
            raise
        return info

    def _active(self) -> Any:
        doc = call(self._app, "ActiveDoc")
        if self._owned_part is not None:
            if not _same_com_identity(doc, self._owned_part):
                raise SolidWorksError("The part created for this build is no longer active in SolidWorks.")
            if call(self._owned_part, "GetPathName"):
                raise SolidWorksError("The part created for this build is no longer unsaved.")
            return self._owned_part
        if self._boundary_build:
            raise SolidWorksError("This build has no verified new SolidWorks part.")
        if doc is None:
            raise SolidWorksError("No document is open in SolidWorks.")
        return doc

    def _boundary_part(self) -> Any:
        if self._owned_part is None:
            raise SolidWorksError("Create a new part before building a Boundary.")
        return self._active()

    def change_key(self) -> Tuple[int, int]:
        """Two numbers that move when the active part does: its feature count and
        its update stamp.

        Asked every second, so it has to be cheap: two calls, under a
        millisecond. Walking the tree instead took 650 ms of SolidWorks' own
        thread on a part of 120 features — every call is served there, between
        frames — and orbiting the model stuttered while the app was open. The
        stamp stands still while the model is only looked at.
        """
        doc = self._active()
        return int(call(doc, "GetFeatureCount")), int(call(doc, "GetUpdateStamp"))

    def features(self) -> List[FeatureInfo]:
        """Every feature in the active document, subfeatures included.

        Listed in one call, then asked two questions each; walking the tree
        asks four, and takes nearly twice as long.
        """
        doc = self._active()
        try:
            listed = call(call(doc, "FeatureManager"), "GetFeatures", False)
        except Exception:  # noqa: BLE001 - the walk below always works
            listed = None
        if not listed:
            return self._walk(call(doc, "FirstFeature"))
        out: List[FeatureInfo] = []
        for feature in listed:
            try:
                type_name = str(call(feature, "GetTypeName2"))
            except Exception:  # noqa: BLE001 - a feature that will not describe itself
                type_name = "?"
            out.append(FeatureInfo(name=str(call(feature, "Name")), type_name=type_name))
        return out

    def curve_features(self) -> List[FeatureInfo]:
        return [f for f in self.features() if f.is_curve]

    def _walk(self, first: Any, depth: int = 0) -> List[FeatureInfo]:
        out: List[FeatureInfo] = []
        for feature in self._walk_objects(first, depth):
            try:
                type_name = str(call(feature, "GetTypeName2"))
            except Exception:  # noqa: BLE001 - a feature that will not describe itself
                type_name = "?"
            out.append(FeatureInfo(name=str(call(feature, "Name")), type_name=type_name))
        return out

    def _walk_objects(self, first: Any, depth: int = 0) -> List[Any]:
        """Every feature from ``first`` on, subfeatures included, in tree order.

        The order is the point. ``FeatureManager::GetFeatures`` returns more —
        an annotation folder the chain does not reach — but its own help says
        the order means nothing, and a parent has to be put back before what
        was built on it.
        """
        out: List[Any] = []
        feature = first
        guard = 0
        while feature is not None and guard < 5000:
            guard += 1
            out.append(feature)
            if depth < 4:  # curves can sit inside a folder
                try:
                    child = call(feature, "GetFirstSubFeature")
                except Exception:  # noqa: BLE001
                    child = None
                if child is not None:
                    out.extend(self._walk_objects(child, depth + 1))
            # A sub-feature's GetNextFeature carries on down the main tree, so
            # a walk that used it went round the rest of the part again from
            # inside every folder and sketch: 102,384 entries for a part of 632
            # features (measured 2026-09-23). Its siblings are GetNextSubFeature.
            feature = call(feature, "GetNextSubFeature" if depth else "GetNextFeature")
        return out


    # -- the write path ----------------------------------------------------

    def _curve_feature(self, name: str) -> Any:
        """The feature of that name, by walking the tree and comparing names.

        Not everything can be found this way. A feature SolidWorks has had to
        number — ``Sketch9<3>``, an instance of a pattern — carries a suffix
        that is not part of the name it answers with, and an annotation folder
        is not on the chain at all. Nothing the app makes is either, but
        anything walking the whole tree wants the objects instead: see
        :meth:`_walk_objects`.
        """
        doc = self._active()
        # A part answers by name in one call: a hundredth of a second, against
        # three for the walk below on a part of 560 features (measured
        # 2026-09-23), and every curve a push touches is looked up this way.
        try:
            found = call(doc, "FeatureByName", name)
        except Exception:  # noqa: BLE001 - the walk below always works
            found = None
        if found is not None and str(call(found, "Name")) == name:
            return found
        feature = call(doc, "FirstFeature")
        guard = 0
        while feature is not None and guard < 5000:
            guard += 1
            if str(call(feature, "Name")) == name:
                return feature
            feature = call(feature, "GetNextFeature")
        raise SolidWorksError(f"No feature called {name!r} is in {call(doc, 'GetTitle')}.")

    def _feature_count(self) -> int:
        return int(call(self._active(), "GetFeatureCount"))

    def _made_since(self, before: int) -> List[str]:
        """What the call since ``before`` was counted made, as names.

        Listing the tree either side of an insert is what used to tell, and on
        a part of 560 features a listing takes 3.7 s over COM: two of them for
        every curve a push inserted made an export of 60 curves take the best
        part of ten minutes. The count and the last feature added take a
        hundredth of a second, with the tree rolled back or not (measured
        2026-09-23). Of more than one new feature only the last is known by
        name; the rest are only counted.
        """
        added = self._feature_count() - before
        if added <= 0:
            return []
        last = call(call(self._active(), "Extension"), "GetLastFeatureAdded")
        name = str(call(last, "Name")) if last is not None else ""
        if not name:
            raise SolidWorksError("SolidWorks added a feature but would not say which.")
        return [""] * (added - 1) + [name]

    def feature_names(self) -> List[str]:
        return [f.name for f in self.features()]

    # -- folders in the tree -----------------------------------------------
    #
    # Three calls, and one of them is a deletion, so: deleting a folder deletes
    # the folder and nothing else. Its features stay exactly where they were,
    # in the order they were in. That is what makes the arrangement rebuildable
    # instead of something to be patched feature by feature -- which is just as
    # well, because MoveToFolder answers False on every argument it was offered.

    def folders(self) -> Dict[str, List[str]]:
        """Every tree folder, and the names it holds, one level deep.

        The tree is read along the top-level chain rather than through
        :meth:`_walk`, which also descends into subfeatures: a sketch absorbed
        into a feature would land in the middle of a folder's contents and the
        nesting would stop adding up.
        """
        out: Dict[str, List[str]] = {}
        stack: List[str] = []
        seen: Set[str] = set()
        feature = call(self._active(), "FirstFeature")
        guard = 0
        while feature is not None and guard < 5000:
            guard += 1
            name = str(call(feature, "Name"))
            try:
                type_name = str(call(feature, "GetTypeName2"))
            except Exception:  # noqa: BLE001 - a feature that will not describe itself
                type_name = "?"
            here, feature = feature, call(feature, "GetNextFeature")

            if type_name != FOLDER_TYPE_NAME:
                seen.add(name)
                if stack:
                    out[stack[-1]].append(name)
                continue
            if _closes_folder(here, name, seen):
                if stack:
                    stack.pop()
                continue
            seen.add(name)
            if stack:
                out[stack[-1]].append(name)
            out.setdefault(name, [])
            stack.append(name)
        return out

    def insert_folder(self, names: Sequence[str], folder: str) -> str:
        """Wrap features in a new folder, and report the name it kept."""
        if not names:
            raise SolidWorksError("A folder has to be made around something.")
        doc = self._active()
        call(doc, "ClearSelection2", True)
        for position, name in enumerate(names):
            if not call(self._curve_feature(name), "Select2", position > 0, 0):
                raise SolidWorksError(f"{name} could not be selected.")
        made = call(call(doc, "FeatureManager"), "InsertFeatureTreeFolder2",
                    FOLDER_CONTAINING)
        call(doc, "ClearSelection2", True)
        if made is None or made is False:
            raise SolidWorksError(f"SolidWorks would not make a folder for {folder}.")
        made.Name = folder
        return str(call(made, "Name"))

    def delete_folder(self, folder: str) -> None:
        """Remove the folder, leaving everything it held where it was."""
        doc = self._active()
        call(doc, "ClearSelection2", True)
        if not call(self._curve_feature(folder), "Select2", False, 0):
            raise SolidWorksError(f"{folder} could not be selected.")
        deleted = call(call(doc, "Extension"), "DeleteSelection2", 0)
        call(doc, "ClearSelection2", True)
        if not deleted:
            raise SolidWorksError(f"SolidWorks would not remove the folder {folder}.")

    def insert_curve(self, path: str, name: str) -> str:
        """Import a curve file as a new feature and give it the name we want.

        ``InsertCurveFile`` answers only True or False, so which feature it
        made is found by diffing the tree either side of the call. The name is
        then read back rather than assumed: SolidWorks quietly appends a digit
        on a collision, and a record holding a name that does not exist is the
        silent failure this whole design is built to avoid.
        """
        doc = self._active()
        before = self._feature_count()
        if not call(doc, "InsertCurveFile", os.path.abspath(path)):
            raise SolidWorksError(f"SolidWorks refused to import {path}.")

        created = self._made_since(before)
        if len(created) != 1:
            raise SolidWorksError(
                f"Importing {os.path.basename(path)} added {len(created)} features, "
                "so which one it is cannot be told."
            )
        return self.rename_feature(created[0], name)

    def rename_feature(self, current: str, new: str) -> str:
        """Rename, and report the name SolidWorks actually kept."""
        feature = self._curve_feature(current)
        feature.Name = new
        return str(call(feature, "Name"))

    def reload_curve(self, name: str, path: str) -> None:
        """Point an existing curve at a file again and commit it.

        The points are replaced; the feature, and everything referring to it,
        is untouched. No rebuild happens here — see :meth:`rebuild`.
        """
        doc = self._active()
        feature = self._curve_feature(name)
        definition = call(feature, "GetDefinition")
        if definition is None:
            raise SolidWorksError(f"{name} has no editable definition.")
        if not call(definition, "LoadPointsFromFile", os.path.abspath(path)):
            raise SolidWorksError(f"{name} would not read {os.path.basename(path)}.")
        # The third argument is the component the feature belongs to, which a
        # part does not have. A bare None is a type mismatch; the null has to
        # carry a type.
        if not call(feature, "ModifyDefinition", definition, doc, _null_dispatch()):
            raise SolidWorksError(f"SolidWorks would not commit the new points for {name}.")

    def curve_points(self, name: str) -> List[Tuple[float, float, float]]:
        """The points a curve actually holds, in millimetres."""
        definition = call(self._curve_feature(name), "GetDefinition")
        flat = call(definition, "PointArray")
        if flat is None:
            return []
        values = [float(v) * MM_PER_METRE for v in flat]
        return [tuple(values[i:i + 3]) for i in range(0, len(values) - 2, 3)]  # type: ignore[misc]

    def persist_reference(self, name: str) -> bytes:
        """A handle to a feature that outlives its name."""
        doc = self._active()
        extension = call(doc, "Extension")
        return bytes(call(extension, "GetPersistReference3", self._curve_feature(name)))

    def name_from_persist_reference(self, reference: bytes) -> Optional[str]:
        """What that feature is called now, or None if it is gone."""
        doc = self._active()
        extension = call(doc, "Extension")
        try:
            result = call(extension, "GetObjectByPersistReference3", reference, _out_long())
        except Exception:  # noqa: BLE001 - a stale reference is an answer, not a fault
            return None
        found = result[0] if isinstance(result, tuple) else result
        if found is None:
            return None
        try:
            return str(call(found, "Name"))
        except Exception:  # noqa: BLE001
            return None

    def _select_all(
        self, picks: Sequence[Tuple[str, int]], what: str, kind: str = "REFERENCECURVES"
    ) -> None:
        """Select features by name, each at its mark, rebuilding and retrying once.

        Straight after a push SolidWorks sometimes cannot find a curve it has
        just made; a rebuild settles it. ``kind`` is what the names are being
        looked up as: curves by default, or BODYFEATURE for a surface.
        """
        doc = self._active()
        extension = call(doc, "Extension")
        # The native Boundary recipe does its first rebuild after export and
        # save. Keep the legacy retry for edits to an existing active part.
        attempts = 1 if self._owned_part is not None else 2
        for attempt in range(attempts):
            call(doc, "ClearSelection2", True)
            missing = ""
            for position, (curve, mark) in enumerate(picks):
                if not call(
                    extension, "SelectByID2", curve, kind,
                    0.0, 0.0, 0.0, position > 0, mark, _null_dispatch(), 0,
                ):
                    missing = curve
                    break
            if not missing:
                return
            call(doc, "ClearSelection2", True)
            if attempt + 1 < attempts:
                # What changed, not everything: on a big part forcing every
                # feature is 25 seconds against under one, and a curve that has
                # just been made only needs its own regeneration to be findable.
                self.rebuild()
        raise SolidWorksError(f"{missing} could not be selected {what}.")

    def insert_composite_curve(self, sources: Sequence[str], name: str) -> str:
        """Join several curves into one selectable curve, and name it.

        A Curve Through XYZ Points is one spline through its points, so an
        aerofoil and the straight line closing its blunt trailing edge cannot
        be one of those without the spline rounding the corners. A composite
        joins them instead of refitting them, so the corners stay sharp — and
        being derived, it follows its inputs whenever they are reloaded.
        """
        if len(sources) < 2:
            raise SolidWorksError("A composite curve needs at least two curves to join.")

        doc = self._active()
        self._select_all([(source, COMPOSITE_SELECT_MARK) for source in sources], "to join")

        before = self._feature_count()
        made = call(doc, "InsertCompositeCurve")
        call(doc, "ClearSelection2", True)
        if not made:
            raise SolidWorksError(
                f"SolidWorks would not join {' and '.join(sources)} into one curve."
            )

        created = self._made_since(before)
        if len(created) != 1:
            raise SolidWorksError(
                f"Joining added {len(created)} features, so which one it is cannot be told."
            )
        return self.rename_feature(created[0], name)

    def composite_parents(self, name: str) -> List[str]:
        """The curves a composite joins, by name, in no particular order.

        What :meth:`composite_sources` reads in order, read without the
        rollback that costs: a thousandth of a second against thirteen on a
        part of 560 features (measured 2026-09-23), where a push checking every
        section's join that way spent three minutes on it. Enough to tell
        whether a composite still joins the curves it should, not which comes
        first.
        """
        parents = call(self._curve_feature(name), "GetParents") or ()
        return [str(call(parent, "Name")) for parent in parents]

    def composite_sources(self, name: str) -> List[str]:
        """The curves a composite joins, by name, in the order it holds them.

        Reading a feature's selections rolls the model back to just before it:
        that is what ``AccessSelections`` does, and ``ReleaseSelectionAccess``
        is what puts the bar back. The release takes no arguments and returns
        nothing, so reaching it as an attribute — the way :func:`call` reaches
        every other argument-less member — never ran it, and every push since
        the joins were checked left the part rolled back to just before its
        first composite. It is called outright here, and since that has been
        wrong once, a tree that was forward before the read is checked
        afterwards and rolled forward if it is not.
        """
        doc = self._active()
        was_forward = not self._rolled_back()
        data = call(self._curve_feature(name), "GetDefinition")
        if data is None or not call(data, "AccessSelections", doc, _null_dispatch()):
            raise SolidWorksError(f"The curves {name} joins could not be read.")
        try:
            kinds = VARIANT(pythoncom.VT_BYREF | pythoncom.VT_VARIANT, None)
            entities = call(data, "GetEntitiesToJoin", kinds) or ()
            return [str(call(e, "Name")) for e in entities]
        finally:
            call(data, "ReleaseSelectionAccess")
            if was_forward and self._rolled_back():
                self.roll_forward()

    def set_rebuild_suppressed(self, suppressed: bool) -> None:
        """Hold the rebuild off while several curves are reloaded.

        Reloading with rebuild live shows a real but transient error partway
        through — mid-refresh some curves carry the old geometry and some the
        new, so the surface genuinely does not close — and rebuilds once per
        curve for nothing.
        """
        self._app.CommandInProgress = bool(suppressed)

    def roll_back_to(self, name: str) -> None:
        """Put the rollback bar just after the feature ``name``.

        Committing new points to a curve costs what the tree below it costs.
        On the real part each :meth:`reload_curve` took 25 seconds with the
        tree rolled forward — 39 curves, 16.5 minutes — and half a second with
        the bar sitting just after the curves, because everything built on
        them is rolled back and has nothing to say yet. Moving the bar itself
        is a fifth of a second.
        """
        manager = call(self._active(), "FeatureManager")
        if not call(manager, "EditRollback", ROLLBACK_AFTER_FEATURE, name):
            raise SolidWorksError(f"The tree could not be rolled back to {name}.")

    def roll_forward(self) -> None:
        """Put the bar at the end of the tree, and make sure it went there.

        A tree left rolled back looks like a part with half its features
        missing, so this belongs in a ``finally``. "Previous position" would
        be kinder to someone who had parked the bar somewhere of their own,
        but on SolidWorks 2026 that call answers True and moves nothing, and a
        push that believed it handed back lofts with no faces and the splits
        and inserts under them gone. So the bar goes to the end, where it
        stood for anyone who had not moved it — and since the answer has been
        shown not to mean what it says, the last feature in the tree is asked
        whether it is still rolled back.
        """
        doc = self._active()
        call(call(doc, "FeatureManager"), "EditRollback", ROLLBACK_TO_END, "")
        if self._rolled_back():
            raise SolidWorksError("The tree could not be rolled forward again.")

    def rolled_back(self, names: Sequence[str]) -> List[str]:
        """Which of these features the rollback bar has rolled back.

        Asked of each by name, a hundredth of a second apiece: what tells
        whether the bar landed after all of them, which a listing of the tree
        cannot, since it does not come in the tree's order.
        """
        return [name for name in names if call(self._curve_feature(name), "IsRolledBack")]

    def _rolled_back(self) -> bool:
        """Is any of the tree rolled back? The last feature is the one to ask."""
        last = call(self._active(), "FeatureByPositionReverse", 0)
        return bool(last is not None and call(last, "IsRolledBack"))

    def rebuild(self, force: bool = False) -> bool:
        """Rebuild the active document. Called once, after the last curve.

        Only what needs it. ``EditRebuild3`` regenerates the features whose
        input moved and whatever is built on them; ``ForceRebuild3``
        regenerates every feature in the part whether or not anything under it
        changed. On a part of 397 features — six lofts through thirty guides
        each, with splits and inserts on top — forcing everything is 25
        seconds and this is 0.8, for geometry that came out identical. The
        features a reloaded curve feeds are exactly the ones that have to be
        redone, so that is what is asked for. ``force`` is the old behaviour,
        kept for the day something is found that the tree does not know has
        moved; nothing asks for it today.
        """
        doc = self._active()
        if force:
            return bool(call(doc, "ForceRebuild3", False))
        return bool(call(doc, "EditRebuild3"))

    # -- documents ------------------------------------------------------------

    def open_part(self, path: str) -> DocInfo:
        """Open a part (or bring it forward if it is open already) and make it active."""
        path = os.path.abspath(path)
        errors, warnings = _out_long(), _out_long()
        doc = call(self._app, "OpenDoc6", path, SW_DOC_PART, OPEN_SILENT, "", errors, warnings)
        if doc is None:
            raise SolidWorksError(f"SolidWorks would not open {path} (error {errors.value}).")
        title = str(call(doc, "GetTitle"))
        call(self._app, "ActivateDoc3", title, False, 0, _out_long())
        active = self.active_document()
        if active is None or os.path.normcase(active.path) != os.path.normcase(path):
            raise SolidWorksError(f"{title} opened, but did not become the active document.")
        return active

    def close_document(self, title: str) -> None:
        """Close a document without saving it."""
        call(self._app, "CloseDoc", title)

    def save(self) -> None:
        """Save the active document where it already is."""
        doc = self._active()
        errors, warnings = _out_long(), _out_long()
        if not call(doc, "Save3", SAVE_SILENT, errors, warnings):
            raise SolidWorksError(f"SolidWorks would not save {call(doc, 'GetTitle')} (error {errors.value}).")

    # -- lofts and bodies -----------------------------------------------------
    #
    # A loft reads its inputs from the selection, the way a composite curve
    # does: its profiles at mark 1, in order, and its guide curves at mark 2.
    # The settings copied here are the ones a loft made by hand in the Loft
    # property page carries, read back off such a loft rather than assumed.

    def features_of_type(self, *type_names: str) -> List[str]:
        return [f.name for f in self.features() if f.type_name in type_names]

    def insert_loft(
        self,
        profiles: Sequence[str],
        guides: Sequence[str],
        name: str,
        merge: bool = False,
        keep_tangency: bool = True,
        guide_influence: int = GUIDE_TO_NEXT_GUIDE,
        solid: bool = True,
    ) -> str:
        """A loft through ``profiles`` in order, held by ``guides``, named ``name``.

        A solid unless ``solid`` is off, when it is a surface: SolidWorks
        refuses some solids whose surface it makes without complaint, and a
        surface is all a measurement needs. A surface loft takes no guide
        influence; it uses SolidWorks' own.
        """
        if len(profiles) < 2:
            raise SolidWorksError("A loft needs at least two profiles.")
        doc = self._active()
        picks = [(p, LOFT_PROFILE_MARK) for p in profiles] + [(g, LOFT_GUIDE_MARK) for g in guides]
        self._select_all(picks, "for the loft")

        before = self._feature_count()
        if not solid:
            # Returns nothing either way; whether it worked shows in the tree.
            call(doc, "InsertLoftRefSurface2", False, keep_tangency, False, 1.0, 0, 0)
            made = True
        else:
            made = call(
                call(doc, "FeatureManager"), "InsertProtrusionBlend2",
                False,           # Closed
                keep_tangency,   # KeepTangency: "Maintain tangency" in the page
                False,           # ForceNonRational
                1.0,             # TessToleranceFactor
                0, 0,            # start and end constraints: none
                1.0, 1.0,        # tangent lengths, unused with no constraint
                False, False,    # tangent directions, likewise
                False, 0.0, 0.0, 0,  # not a thin feature
                merge,
                False, True,     # feature scope: every body
                guide_influence,
            )
        call(doc, "ClearSelection2", True)
        created = self._made_since(before)
        if made is None or made is False or not created:
            kind = "solid" if solid else "surface"
            raise SolidWorksError(
                f"SolidWorks would not make a {kind} loft of {' to '.join(profiles)} "
                f"along {len(guides)} guide curve(s)."
            )
        if len(created) != 1:
            raise SolidWorksError(
                f"The loft added {len(created)} features, so which one it is cannot be told."
            )
        return self.rename_feature(created[0], name)

    def _feature_body(self, name: str) -> Any:
        """The body a feature made, reached through one of its faces.

        A feature does not offer its body; a face of it does.
        """
        faces = list(call(self._curve_feature(name), "GetFaces") or [])
        if not faces:
            raise SolidWorksError(f"{name} has no faces, so there is no body to work from.")
        body = call(faces[0], "GetBody")
        if body is None:
            raise SolidWorksError(f"The body {name} made could not be read.")
        return body

    def body_name(self, feature: str) -> str:
        """What the body a feature made calls itself, which is how a knit picks it."""
        return str(call(self._feature_body(feature), "Name"))

    def profile_pieces(self, name: str) -> List[List[Vec3]]:
        """A profile curve's points, a list per piece: the curves a composite joins.

        How many pieces there are is worth as much as the points. A loft runs
        one edge along each of them, so an end of the loft body that has more
        edges than the profile has pieces has something on it that the profile
        does not — a sliver face's own little loop, on the wing this was found
        on.
        """
        kind = str(call(self._curve_feature(name), "GetTypeName2"))
        if kind == COMPOSITE_TYPE_NAME:
            return [self.curve_points(source) for source in self.composite_sources(name)]
        return [self.curve_points(name)]

    def profile_points(self, name: str) -> List[Vec3]:
        """Every point of a profile curve, its pieces in order if it is a composite."""
        return [point for piece in self.profile_pieces(name) for point in piece]

    def cap_end(self, loft: str, profile: str, name: str) -> str:
        """Close one end of a surface loft with a planar surface, named ``name``.

        Which edges are that end is settled geometrically: the loft ran through
        ``profile`` there, and the edges of that end lie in the plane its points
        lie in, while every edge that runs to the other end has one point on
        each. Reading the profile rather than the part's own axes is what keeps
        this true of a wing standing anywhere, at any dihedral.

        Proven on SolidWorks 2026 on 2026-09-22. The edges select themselves —
        ``Select4`` on each, appending after the first — because they have no
        name for ``SelectByID2`` to use; the help's "select the boundary with
        SelectByID2 at mark 1" cannot be followed for an edge.
        """
        doc = self._active()
        pieces = self.profile_pieces(profile)
        points = [point for piece in pieces for point in piece]
        plane = plane_through(points)
        wanted = area_in_plane(points, plane)
        edges = []
        for edge in list(call(self._feature_body(loft), "GetEdges") or []):
            # The curve has to be generated before its parameters can be read:
            # SolidWorks does not keep the underlying curve on the edge.
            call(edge, "GetCurve")
            params = call(edge, "GetCurveParams2")
            ends = (
                tuple(float(params[i]) * MM_PER_METRE for i in range(3)),
                tuple(float(params[i]) * MM_PER_METRE for i in range(3, 6)),
            )
            if all(_off_plane(end, plane) <= END_PLANE_TOL for end in ends):
                edges.append(edge)
        if not edges:
            raise SolidWorksError(
                f"No edge of {loft} lies in the plane of {profile}, so that end "
                "cannot be capped."
            )
        if len(edges) != len(pieces):
            # One edge along each piece of the profile is what an end of this
            # loft is. Any more and the loft has grown something there.
            raise SolidWorksError(
                f"The end of {loft} at {profile} has {len(edges)} edges where the "
                f"profile has {len(pieces)} pieces, so the loft has something on "
                "that end the section does not."
            )

        call(doc, "ClearSelection2", True)
        data = call(call(doc, "SelectionManager"), "CreateSelectData")
        for position, edge in enumerate(edges):
            if not call(edge, "Select4", position > 0, data):
                call(doc, "ClearSelection2", True)
                raise SolidWorksError(f"An edge of {loft} at {profile} would not select.")

        before = self._feature_count()
        made = call(doc, "InsertPlanarRefSurface")
        call(doc, "ClearSelection2", True)

        created = self._made_since(before)
        if not made or not created:
            raise SolidWorksError(
                f"SolidWorks would not put a planar surface across the {len(edges)} "
                f"edges of {loft} at {profile}."
            )
        if len(created) != 1:
            raise SolidWorksError(
                f"Capping {loft} at {profile} added {len(created)} features, "
                "so which one it is cannot be told."
            )

        # It made a face; the question is whether it made it across the end.
        # SolidWorks will happily put one over a sliver's own little loop and
        # answer True, and a knit of that sews a sheet and answers True too.
        made_area = self.face_area(created[0])
        if made_area < CAP_AREA_SHARE * wanted:
            self.delete_feature(created[0])
            raise SolidWorksError(
                f"The cap SolidWorks put across the end of {loft} at {profile} is "
                f"{made_area:.3f} mm² against the section's {wanted:.1f} mm², so it "
                "spans something else."
            )
        return self.rename_feature(created[0], name)

    def face_area(self, feature: str) -> float:
        """How much face a feature made, in square millimetres."""
        faces = list(call(self._curve_feature(feature), "GetFaces") or [])
        return sum(float(call(face, "GetArea")) for face in faces) * MM_PER_METRE ** 2

    def solid_bodies(self) -> int:
        """How many solid bodies the part holds. Sheets are not counted."""
        return len(list(call(self._active(), "GetBodies2", SOLID_BODY, False) or ()))

    def knit_to_solid(self, surfaces: Sequence[str], name: str, solid: bool = True) -> str:
        """Knit the bodies ``surfaces`` made into one, a solid if they close one.

        ``surfaces`` are feature names, as everything else here is; what is
        selected is the body each of them made, by the name it carries. Proven
        on SolidWorks 2026 on 2026-09-22, with the arguments below: gap filters
        on, merging off, tolerance 0.1 mm. The three sheets meet along the very
        curves they were built from, so there is nothing for a filter to bridge.
        """
        if len(surfaces) < 2:
            raise SolidWorksError("A knit needs at least two surfaces to join.")
        doc = self._active()
        was_solid = self.solid_bodies() if solid else 0
        bodies = [self.body_name(surface) for surface in surfaces]
        self._select_all(
            [(body, KNIT_SELECT_MARK) for body in bodies], "to knit", SURFACE_BODY_TYPE,
        )

        before = self._feature_count()
        made = call(
            call(doc, "FeatureManager"), "InsertSewRefSurface",
            True,            # UseGapFilters
            solid,           # TryToFormSolid
            False,           # MergeEntities: keep the faces as they are
            KNIT_TOLERANCE,
            KNIT_GAP_RANGE,
        )
        call(doc, "ClearSelection2", True)

        created = self._made_since(before)
        if made is None or made is False or not created:
            what = "a solid" if solid else "one surface"
            raise SolidWorksError(
                f"SolidWorks would not knit {' and '.join(surfaces)} into {what}."
            )
        if len(created) != 1:
            raise SolidWorksError(
                f"Knitting added {len(created)} features, so which one it is cannot be told."
            )
        if solid and self.solid_bodies() != was_solid + 1:
            # It sewed them, and answered as if it had done what was asked. The
            # part has one sheet where it had three, and no more solid than it
            # started with.
            self.delete_feature(created[0])
            raise NotASolid(
                f"Knitting {' and '.join(surfaces)} sewed them into a sheet rather "
                "than a solid: the surfaces do not close a volume between them."
            )
        return self.rename_feature(created[0], name)

    def delete_feature(self, name: str) -> None:
        """Delete one feature, leaving what it was built from."""
        doc = self._active()
        call(doc, "ClearSelection2", True)
        if not call(self._curve_feature(name), "Select2", False, 0):
            raise SolidWorksError(f"{name} could not be selected.")
        deleted = call(call(doc, "Extension"), "DeleteSelection2", 0)
        call(doc, "ClearSelection2", True)
        if not deleted:
            raise SolidWorksError(f"SolidWorks would not delete {name}.")

    def suppression_state(self) -> List["Suppressed"]:
        """Every feature in the tree, in tree order, and whether it is suppressed.

        Suppressing a body feature suppresses everything built on it — on one
        real part, 74 features: the splits and inserts under it, their folders,
        the planes and sketches under those — and unsuppressing the body does
        not bring any of them back. So what is put back afterwards has to be
        every feature that moved, and it has to be held as features rather than
        as names: some of what a cascade reaches is named ``Sketch9<3>``, which
        nothing can look up again.

        The walk costs about ten seconds on a part of 400 features.
        """
        return [
            Suppressed(name=str(call(feature, "Name")), feature=feature,
                       suppressed=bool(call(feature, "IsSuppressed")))
            for feature in self._walk_objects(call(self._active(), "FirstFeature"))
        ]

    def restore_suppression(self, state: Sequence["Suppressed"]) -> List[str]:
        """Put back every feature whose suppression has changed since ``state``.

        In the order the tree holds them, so that a parent is unsuppressed
        before whatever was built on it. Returns the names of any that would
        not go back, because a part left with features suppressed is worth
        saying out loud.
        """
        left: List[str] = []
        for item in state:
            try:
                now = bool(call(item.feature, "IsSuppressed"))
            except Exception:  # noqa: BLE001 - one feature that will not answer
                left.append(item.name)
                continue
            if now == item.suppressed:
                continue
            action = SUPPRESS if item.suppressed else UNSUPPRESS
            try:
                put_back = call(item.feature, "SetSuppression2", action,
                                THIS_CONFIGURATION, None)
            except Exception:  # noqa: BLE001 - and one that will not move
                put_back = False
            if not put_back:
                left.append(item.name)
        return left

    def set_suppressed(self, name: str, suppressed: bool) -> None:
        action = SUPPRESS if suppressed else UNSUPPRESS
        feature = self._curve_feature(name)
        if not call(feature, "SetSuppression2", action, THIS_CONFIGURATION, None):
            raise SolidWorksError(
                f"SolidWorks would not {'suppress' if suppressed else 'unsuppress'} {name}."
            )

    def export_step(self, path: str) -> None:
        """Write every visible body of the active part to a STEP file, as a copy.

        The part stays the open document under its own name.
        """
        doc = self._active()
        path = os.path.abspath(path)
        errors, warnings = _out_long(), _out_long()
        saved = call(
            call(doc, "Extension"), "SaveAs", path, 0, SAVE_SILENT | SAVE_AS_COPY,
            _null_dispatch(), errors, warnings,
        )
        if not saved or not os.path.exists(path):
            raise SolidWorksError(f"SolidWorks would not write {path} (error {errors.value}).")

    # -- native wing tip Boundary -------------------------------------------

    def _same_sw_object(self, left: Any, right: Any) -> bool:
        return (
            left is not None and right is not None
            and int(call(self._app, "IsSame", left, right)) == SW_OBJECT_SAME
        )

    @staticmethod
    def _single_sketch_point(sketch: Any) -> Any:
        points = call(sketch, "GetSketchPoints2") or ()
        if len(points) != 1 or points[0] is None:
            raise SolidWorksError("The tip sketch did not contain exactly one point.")
        return points[0]

    def insert_sketch_point(self, xyz_mm: Sequence[float], name: str) -> str:
        """Create a 3D sketch with a single point and return its feature name."""
        doc = self._boundary_part()
        coords = _xyz_metres(xyz_mm)
        manager = call(doc, "SketchManager")
        if call(manager, "ActiveSketch") is not None:
            raise SolidWorksError("A sketch is already open in the Boundary part.")
        before = int(call(doc, "GetFeatureCount"))
        call(doc, "ClearSelection2", True)
        call(manager, "Insert3DSketch", False)
        if call(manager, "ActiveSketch") is None:
            raise SolidWorksError("SolidWorks did not open a 3D sketch for the tip.")
        try:
            if call(manager, "CreatePoint", *coords) is None:
                raise SolidWorksError("SolidWorks would not create the tip sketch point.")
        finally:
            self._boundary_part()
            call(manager, "Insert3DSketch", False)
            call(doc, "ClearSelection2", True)

        if int(call(doc, "GetFeatureCount")) != before + 1:
            raise SolidWorksError("SolidWorks did not add exactly one tip sketch feature.")
        feature = call(call(doc, "Extension"), "GetLastFeatureAdded")
        if feature is None or call(feature, "GetTypeName2") != "3DProfileFeature":
            raise SolidWorksError("SolidWorks did not identify the added 3D tip sketch.")
        feature.Name = name
        if call(feature, "Name") != name:
            raise SolidWorksError(f"SolidWorks would not name the tip sketch {name}.")
        self._single_sketch_point(call(feature, "GetSpecificFeature2"))
        return name

    def _guide_edges(self, name: str) -> Sequence[Any]:
        guide = self._curve_feature(name)
        if call(guide, "GetTypeName2") != CURVE_TYPE_NAME:
            raise SolidWorksError(f"Expected a curve imported from file for guide {name}.")
        return call(call(guide, "GetSpecificFeature2"), "GetSegments") or ()

    def _pick_guide_vertex(
        self, guides: Sequence[str], xyz_mm: Sequence[float],
    ) -> Tuple[Optional[str], Optional[float]]:
        for name in guides:
            for edge in self._guide_edges(name):
                for member in ("GetStartVertex", "GetEndVertex"):
                    vertex = call(edge, member)
                    if vertex is None:
                        continue
                    pos = [float(value) * MM_PER_METRE for value in call(vertex, "GetPoint")[:3]]
                    error = math.dist(pos, xyz_mm)
                    if math.isfinite(error) and error <= TIP_TOLERANCE_MM:
                        self._boundary_part()
                        if call(vertex, "Select4", True, _null_dispatch()):
                            return name, error
        return None, None

    def tie_point_to_guide_end(
        self, sketch: str, guides: Sequence[str], xyz_mm: Sequence[float],
    ) -> Dict[str, Any]:
        """Tie the sketch point to a guide vertex selected as an entity."""
        _xyz_metres(xyz_mm)
        requested = [float(value) for value in xyz_mm]
        doc = self._boundary_part()
        feature = self._curve_feature(sketch)
        native_sketch = call(feature, "GetSpecificFeature2")
        point = self._single_sketch_point(native_sketch)
        manager = call(doc, "SketchManager")
        if call(manager, "ActiveSketch") is not None:
            raise SolidWorksError("A sketch is already open in the Boundary part.")

        record: Dict[str, Any] = {"status_before": int(call(native_sketch, "GetConstrainedStatus"))}
        call(doc, "ClearSelection2", True)
        if not call(feature, "Select2", False, 0):
            raise SolidWorksError("Cannot select the tip sketch for editing.", diagnostics=record)
        call(doc, "EditSketch")
        if not self._same_sw_object(call(manager, "ActiveSketch"), native_sketch):
            raise SolidWorksError("The tip sketch did not enter edit mode.", diagnostics=record)
        try:
            call(doc, "ClearSelection2", True)
            point_pick = bool(call(point, "Select4", False, _null_dispatch()))
            vertex_guide, vertex_error = self._pick_guide_vertex(guides, requested)
            selection = call(doc, "SelectionManager")
            selected = int(call(selection, "GetSelectedObjectCount2", -1))
            second_type = int(call(selection, "GetSelectedObjectType3", 2, -1)) if selected >= 2 else -1
            record.update(
                vertex_guide=vertex_guide, vertex_error_mm=vertex_error,
                selected=selected, second_type=second_type, point_pick=point_pick,
                vertex_pick=vertex_guide is not None,
            )
            if not point_pick:
                raise SolidWorksError("Cannot select the sketch point for the tip relation.", diagnostics=record)
            if vertex_guide is None or selected != 2 or second_type != SW_SELECT_VERTEX:
                raise SolidWorksError("No guide end vertex was selected as an entity for the tip relation.",
                                      diagnostics=record)
            record["method"] = "relation"
            self._boundary_part()
            call(doc, "SketchAddConstraints", "sgCOINCIDENT")
        except SolidWorksError as exc:
            if exc.diagnostics is not None:
                raise
            raise SolidWorksError(str(exc), diagnostics=record) from exc
        except Exception as exc:
            raise SolidWorksError(str(exc), diagnostics=record) from exc
        finally:
            self._boundary_part()
            call(doc, "ClearSelection2", True)
            call(manager, "Insert3DSketch", True)
            status = int(call(native_sketch, "GetConstrainedStatus"))
            point = self._single_sketch_point(native_sketch)
            actual = [float(call(point, axis)) * MM_PER_METRE for axis in ("X", "Y", "Z")]
            error = math.dist(actual, requested)
            record.update(
                status_after=status, tip_mm=actual, expected_mm=requested,
                error_mm=error, passed=(
                    status == SW_SKETCH_FULLY_DEFINED and math.isfinite(error)
                    and error <= TIP_TOLERANCE_MM and record.get("method") == "relation"
                ),
            )
        if not record["passed"]:
            raise SolidWorksError(
                "Tip sketch failed the constraint or position check.", diagnostics=record,
            )
        return record

    def _guide_end(self, name: str, tip: Sequence[float]) -> Dict[str, Any]:
        edges = self._guide_edges(name)
        if len(edges) != 1:
            raise SolidWorksError(f"Expected one native guide edge for {name}.")
        edge = edges[0]
        curve = call(edge, "GetCurve")
        if curve is None:
            raise SolidWorksError(f"Native guide edge {name} has no curve.")
        bounds = call(edge, "GetCurveParams3")
        low = float(call(bounds, "UMinValue"))
        high = float(call(bounds, "UMaxValue"))
        if not (math.isfinite(low) and math.isfinite(high) and low < high):
            raise SolidWorksError(f"Invalid native guide parameter bounds for {name}.")

        start = tuple(float(value) for value in (call(curve, "Evaluate2", low, 1) or ())[:6])
        end = tuple(float(value) for value in (call(curve, "Evaluate2", high, 1) or ())[:6])
        if len(start) < 6 or len(end) < 6 or not all(map(math.isfinite, start + end)):
            raise SolidWorksError(f"Invalid native guide endpoint evaluation for {name}.")
        start_mm = [value * MM_PER_METRE for value in start[:3]]
        end_mm = [value * MM_PER_METRE for value in end[:3]]
        start_error = math.dist(start_mm, tip)
        end_error = math.dist(end_mm, tip)
        at_min = start_error < end_error
        error = min(start_error, end_error)
        if error > TIP_TOLERANCE_MM or max(start_error, end_error) <= TIP_TOLERANCE_MM:
            raise SolidWorksError(f"One endpoint of guide {name} must meet the tip sketch point.")
        tangent = tuple(-value for value in start[3:6]) if at_min else end[3:6]
        norm = math.sqrt(sum(value * value for value in tangent))
        if not math.isfinite(norm) or norm <= 0:
            raise SolidWorksError(f"Invalid native guide tangent for {name}.")
        return {
            "tip_xyz_mm": start_mm if at_min else end_mm,
            "error_mm": error, "curve_parameter": low if at_min else high,
            "at_minimum_parameter": at_min, "arrival_unit": [value / norm for value in tangent],
        }

    def guide_end_tangents(
        self, pairs: Sequence[Mapping[str, Any]], xyz_mm: Sequence[float],
    ) -> Dict[str, Any]:
        """Read actual endpoint tangents and the angle between opposing arrivals."""
        self._boundary_part()
        _xyz_metres(xyz_mm)
        ends: Dict[str, Dict[str, Any]] = {}
        rows = []
        for pair in pairs:
            first, second, gated = pair["first"], pair["second"], pair["gated"]
            for name in (first, second):
                if name not in ends:
                    ends[name] = self._guide_end(name, xyz_mm)
            one, two = (ends[name]["arrival_unit"] for name in (first, second))
            dot = -sum(a * b for a, b in zip(one, two))
            angle = math.degrees(math.acos(max(-1.0, min(1.0, dot))))
            rows.append({
                "first": first, "second": second, "gated": gated, "angle_deg": angle,
                "limit_deg": GUIDE_TANGENT_LIMIT_DEG if gated else None,
                "passed": angle <= GUIDE_TANGENT_LIMIT_DEG if gated else None,
            })
        return {"guide_ends": ends, "tangent_pairs": rows}

    def _boundary_selection(
        self,
        doc: Any,
        direction1: Sequence[Mapping[str, Any]],
        direction2: Sequence[Mapping[str, Any]],
        picks: Mapping[str, Sequence[float]],
    ) -> Dict[str, Any]:
        manager = call(doc, "SelectionManager")
        extension = call(doc, "Extension")
        expected: List[Tuple[str, int]] = []
        selected = []
        tip_point = None
        tip_name = None
        for direction, items in enumerate((direction1, direction2), start=1):
            for index, item in enumerate(items, start=1):
                mark = direction + BOUNDARY_MARK_STRIDE * index
                append = bool(expected)
                if "point" in item:
                    tip_name = "tip_point" if item["point"] is True else item["point"]
                    sketch = call(self._curve_feature(tip_name), "GetSpecificFeature2")
                    tip_point = self._single_sketch_point(sketch)
                    data = call(manager, "CreateSelectData")
                    data.Mark = mark
                    selected.append(bool(call(tip_point, "Select4", append, data)))
                    expected.append((tip_name, mark))
                else:
                    curve = item["curve"]
                    x, y, z = _xyz_metres(picks.get(curve, (0.0, 0.0, 0.0)))
                    selected.append(bool(call(
                        extension, "SelectByID2", curve, "REFERENCECURVES", x, y, z,
                        append, mark, _null_dispatch(), 0,
                    )))
                    expected.append((curve, mark))

        rows = []
        count = int(call(manager, "GetSelectedObjectCount2", -1))
        for index in range(1, count + 1):
            obj = call(manager, "GetSelectedObject6", index, -1)
            kind = int(call(manager, "GetSelectedObjectType3", index, -1))
            mark = int(call(manager, "GetSelectedObjectMark", index))
            if kind == SW_SELECT_SKETCH_POINT:
                actual = tip_name if self._same_sw_object(obj, tip_point) else None
            else:
                actual = _try(obj, "Name")
            wanted, wanted_mark = expected[index - 1] if index <= len(expected) else (None, -1)
            rows.append({
                "i": index, "mark": mark, "type": kind, "name": actual,
                "expected_name": wanted, "expected_mark": wanted_mark,
                "matches": actual == wanted and mark == wanted_mark,
            })
        all_ok = all(selected)
        return {
            "selection": rows,
            "selection_complete": all_ok and count == len(expected) and all(row["matches"] for row in rows),
            "select_all_ok": all_ok,
            "select_failed_at": -1 if all_ok else selected.index(False),
            "selected": count,
        }

    def insert_boundary(
        self,
        direction1: Sequence[Mapping[str, Any]],
        direction2: Sequence[Mapping[str, Any]],
        name: str,
        picks: Mapping[str, Sequence[float]],
    ) -> Dict[str, Any]:
        """Insert the pinned solid Boundary recipe and verify the feature."""
        doc = self._boundary_part()
        manager = call(doc, "FeatureManager")
        count1, count2 = len(direction1), len(direction2)
        record: Dict[str, Any] = {}
        call(doc, "ClearSelection2", True)
        try:
            record.update(self._boundary_selection(doc, direction1, direction2, picks))
            if not record["selection_complete"]:
                raise SolidWorksError("Boundary selection failed or read back incomplete.", diagnostics=record)
            self._boundary_part()
            before = int(call(doc, "GetFeatureCount"))
            for direction, count in enumerate((count1, count2)):
                for index in range(count):
                    call(manager, "SetNetBlendCurveData", direction, index, 0, 0.0, 1.0, True)
            for direction in range(2):
                call(manager, "SetNetBlendDirectionData", direction, BOUNDARY_GLOBAL_INFLUENCE, 0, False, False)
            self._boundary_part()
            record.update(call_started=True, call_completed=False)
            started = time.perf_counter()
            returned = call(
                manager, "InsertNetBlend2", 1, count1, count2, False, 0.0001,
                True, False, True, True, False, -1, -1, False, -1, False, False, -1,
                False, -1, False, False,
            )
            record.update(seconds=time.perf_counter() - started, call_completed=True,
                          returned_non_null=returned is not None)
            added = int(call(doc, "GetFeatureCount")) - before
            record["features_added"] = added
            if added == 0:
                record["feature"] = {"returned": False}
                raise SolidWorksError("SolidWorks would not build the Boundary", diagnostics=record)
            if added != 1:
                raise SolidWorksError(f"Unexpected Boundary feature count change: {added}.", diagnostics=record)

            feature = call(call(doc, "Extension"), "GetLastFeatureAdded")
            if feature is None or call(feature, "GetTypeName2") != BOUNDARY_TYPE_NAME:
                raise SolidWorksError("Cannot identify the Boundary after one feature was added.", diagnostics=record)
            self._boundary_part()
            feature.Name = name
            actual = str(call(feature, "Name"))
            code, warning = _feature_error(feature)
            record["feature"] = {
                "returned": True, "name": actual, "type": BOUNDARY_TYPE_NAME,
                "error": code, "warning": warning,
            }
            if actual != name:
                raise SolidWorksError(f"SolidWorks would not name the Boundary {name}.", diagnostics=record)
            if code:
                raise SolidWorksError(f"SolidWorks built the Boundary with error {code}.", diagnostics=record)
            return record
        except SolidWorksError:
            raise
        except Exception as exc:
            raise SolidWorksError(str(exc), diagnostics=record) from exc
        finally:
            # Clear only our document, and only while it still owns the UI.
            self._boundary_part()
            call(doc, "ClearSelection2", True)

    def boundary_counts(self, name: str) -> Dict[str, Any]:
        """Read direction settings using the driver's selection-access scope."""
        doc = self._boundary_part()
        feature = self._curve_feature(name)
        if call(feature, "GetTypeName2") != BOUNDARY_TYPE_NAME:
            raise SolidWorksError(f"{name} is not a Boundary feature.")
        definition = call(feature, "GetDefinition")
        if definition is None or not call(definition, "AccessSelections", doc, _null_dispatch()):
            raise SolidWorksError(f"Cannot read the Boundary definition for {name}.")
        record: Dict[str, Any] = {}
        try:
            for direction in range(2):
                label = f"d{direction + 1}"
                prop = label.upper()
                count = int(call(definition, "GetCurvesCount", direction))
                record[f"{label}_count"] = count
                record[f"{label}_types"] = [
                    self._boundary_curve_type(item)
                    for item in (call(definition, f"{prop}Curves") or ())
                ]
                record[f"{label}_tangency"] = [
                    int(call(definition, "GetGuideTangencyType", direction, index))
                    for index in range(count)
                ]
                record[f"{label}_influence"] = int(call(definition, f"{prop}CurveInfluence"))
            record.update(
                merge_tangent_faces=bool(call(definition, "MergeTangentFaces")),
                merge_result=bool(call(definition, "MergeResult")),
                trim_by_d1=bool(call(definition, "TrimByD1")),
            )
        finally:
            call(definition, "ReleaseSelectionAccess")
        return record

    @staticmethod
    def _boundary_curve_type(item: Any) -> str:
        # Translate the selected COM interfaces to the pinned driver's .NET
        # class names. Python's late-bound wrapper has the same class for all.
        if item is None:
            return "null"
        if _try(item, "GetTypeName2") is not None:
            return "FeatureClass"
        if _try(item, "GetSketch") is not None:
            return "SketchPointClass"
        if _try(item, "GetCurve") is not None:
            return "EdgeClass"
        return "unknown"

    def boundary_features(self) -> List[str]:
        """Feature name, type and error, in top-level tree order."""
        feature = call(self._boundary_part(), "FirstFeature")
        rows = []
        while feature is not None:
            kind = call(feature, "GetTypeName2")
            if kind in (BOUNDARY_TYPE_NAME, LOFT_TYPE_NAME, LOFT_SURFACE_TYPE_NAME):
                code, warning = _feature_error(feature)
                suffix = "|warn" if warning else ""
                rows.append(f"{call(feature, 'Name')}|{kind}|{code}{suffix}")
            feature = call(feature, "GetNextFeature")
        return rows

    def body_census(self) -> Dict[str, Any]:
        doc = self._boundary_part()
        census: Dict[str, Any] = {}
        for kind, label in ((SOLID_BODY, "solid"), (SHEET_BODY, "sheet")):
            bodies = []
            for body in call(doc, "GetBodies2", kind, False) or ():
                faults = call(body, "Check3")
                bodies.append({
                    "name": str(call(body, "Name")),
                    "faces": int(call(body, "GetFaceCount")),
                    "edges": int(call(body, "GetEdgeCount")),
                    "vertices": int(call(body, "GetVertexCount")),
                    "faults": int(call(faults, "Count")) if faults is not None else -1,
                })
            census[label] = bodies
        return census

    def whats_wrong(self) -> List[Dict[str, Any]]:
        extension = call(self._boundary_part(), "Extension")
        if int(call(extension, "GetWhatsWrongCount")) <= 0:
            return []
        outs = [VARIANT(pythoncom.VT_BYREF | pythoncom.VT_VARIANT, None) for _ in range(3)]
        returned = call(extension, "GetWhatsWrong", *outs)
        ok, features, codes, warnings = returned if isinstance(returned, tuple) else (
            returned, *(out.value for out in outs),
        )
        if not ok or not features:
            raise SolidWorksError("SolidWorks would not read back the What's Wrong census.")
        codes, warnings = codes or (), warnings or ()
        return [
            {
                "feature": call(feature, "Name") if feature is not None else None,
                "code": int(codes[index]) if index < len(codes) else None,
                "warning": bool(warnings[index]) if index < len(warnings) else None,
            }
            for index, feature in enumerate(features)
        ]

    def save_copy(self, path: str) -> Dict[str, Any]:
        """Write the native part as an unused-path silent copy."""
        return self._save_boundary_artifact(path, "SaveAs3", (".sldprt",))

    def export_artifact(self, path: str) -> Dict[str, Any]:
        """Write a STEP copy with the pinned driver's file evidence."""
        return self._save_boundary_artifact(path, "ok", (".step", ".stp"))

    def _save_boundary_artifact(
        self, path: str, result_key: str, extensions: Sequence[str],
    ) -> Dict[str, Any]:
        doc = self._boundary_part()
        path = os.path.abspath(path)
        record: Dict[str, Any] = {"path": path, "passed": False}
        if os.path.splitext(path)[1].lower() not in extensions:
            raise SolidWorksError(f"Unexpected Boundary artifact extension in {path}.", diagnostics=record)
        if os.path.lexists(path):
            raise SolidWorksError(f"Output already exists: {path}", diagnostics=record)
        before = call(doc, "GetPathName")
        errors, warnings = _out_long(), _out_long()
        started = time.perf_counter()
        try:
            returned = call(
                call(doc, "Extension"), "SaveAs3", path, 0, SAVE_SILENT | SAVE_AS_COPY,
                _null_dispatch(), _null_dispatch(), errors, warnings,
            )
            ok, error, warning = returned if isinstance(returned, tuple) else (
                returned, errors.value, warnings.value,
            )
            exists = os.path.isfile(path)
            path_unchanged = before == call(doc, "GetPathName")
            record.update({
                result_key: bool(ok), "errors": int(error), "warnings": int(warning),
                "seconds": time.perf_counter() - started, "exists": exists,
                "doc_path_unchanged": path_unchanged,
            })
            if exists:
                digest = hashlib.sha256()
                with open(path, "rb") as saved:
                    record["bytes"] = os.fstat(saved.fileno()).st_size
                    for chunk in iter(lambda: saved.read(1024 * 1024), b""):
                        digest.update(chunk)
                record["sha256"] = digest.hexdigest()
            if not ok or error or not path_unchanged or record.get("bytes", 0) <= 0:
                raise SolidWorksError("SaveAs3 did not produce a verified copy.", diagnostics=record)
            record["passed"] = True
            return record
        except Exception as exc:
            record["error"] = str(exc)
            if isinstance(exc, SolidWorksError):
                raise
            raise SolidWorksError(str(exc), diagnostics=record) from exc

    # -- reading what the user clicked --------------------------------------

    def editing_sketch(self) -> bool:
        """Is a sketch open for editing in the active document?

        Selecting and deselecting from outside while one is open can crash
        SolidWorks outright, so the operations that must select things refuse
        to start then.
        """
        doc = self._active()
        return _try(_try(doc, "SketchManager"), "ActiveSketch") is not None

    def read_selection(self) -> Optional[Picked]:
        """What was most recently selected, read and left exactly as it is.

        **Never clear the selection here.** This is called while the user is
        clicking in SolidWorks — often in a sketch, with the Point property
        page open on the very point just clicked. ``ClearSelection2`` then
        pulls that point out from under the page, and SolidWorks 2026 dies with
        an access violation in its own ``ClearSelectionsNotify``: twice, on
        2026-09-16, both times with this read and that clear as the last API
        calls. Telling a new click from one still selected is done by the
        caller instead, by noticing when the selection changes.

        ``None`` means nothing is selected.
        """
        doc = self._active()
        manager = call(doc, "SelectionManager")
        if manager is None:
            return None
        count = int(call(manager, "GetSelectedObjectCount2", -1) or 0)
        if count < 1:
            return None
        # The last one is the latest click, when several are held with Ctrl.
        return _interpret(manager, count)


def connect(*, pid: Optional[int] = None, require_single: bool = False) -> Session:
    """Attach to an exact running PID, or choose among the supported sessions."""
    if pid is None and not require_single:
        chosen = choose(find_candidates())
    else:
        unreachable: List[Tuple[str, str]] = []
        candidates = find_candidates(unreachable, pid=pid, require_single=require_single)
        if not candidates and pid is not None:
            if unreachable:
                raise NotRunning(f"SolidWorks PID {pid} could not be reached: {unreachable[0][1]}")
            raise NotRunning(f"No running SolidWorks ROT entry matches PID {pid}.")
        chosen = choose(candidates)
    return Session(chosen.app, chosen.revision, chosen.pid)


# -- the apartment ----------------------------------------------------------


class Worker:
    """One dedicated apartment-threaded thread, and everything COM on it.

    A COM object belongs to the apartment that made it. Keeping every call on
    a single thread means no interface ever has to be marshalled — and nothing
    COM-shaped is allowed back across the queue, only plain data. It also keeps
    a slow call off the interface: a modal dialog open in SolidWorks blocks a
    call for as long as it stays open, and there is no safe way to cancel one.
    """

    def __init__(self, connect_fn: Callable[[], Any] = connect) -> None:
        self._connect = connect_fn
        self._jobs: "queue.Queue[Optional[Tuple[Callable[[Any], Any], queue.Queue]]]" = queue.Queue()
        self._session: Any = None
        self._busy = threading.Event()
        self._thread = threading.Thread(target=self._pump, name="solidworks", daemon=True)
        self._thread.start()

    def _pump(self) -> None:
        if pythoncom is not None:  # pragma: no branch
            pythoncom.CoInitializeEx(pythoncom.COINIT_APARTMENTTHREADED)
        try:
            while True:
                job = self._jobs.get()
                if job is None:
                    return
                work, outbox = job
                self._busy.set()
                try:
                    if self._session is None:
                        self._session = self._connect()
                    outbox.put((work(self._session), None))
                except BaseException as exc:  # noqa: BLE001 - reported, never swallowed
                    self._session = None
                    outbox.put((None, exc))
                finally:
                    self._busy.clear()
        finally:
            self._session = None
            if pythoncom is not None:  # pragma: no branch
                pythoncom.CoUninitialize()

    def busy(self) -> bool:
        return self._busy.is_set() or not self._jobs.empty()

    def submit(self, work: Callable[[Any], T]) -> "Call":
        outbox: queue.Queue = queue.Queue(maxsize=1)
        self._jobs.put((work, outbox))
        return Call(outbox)

    def shutdown(self, timeout: float = 5.0) -> None:
        self._jobs.put(None)
        self._thread.join(timeout)


class Call:
    """A submitted job, collected without blocking the interface."""

    def __init__(self, outbox: "queue.Queue") -> None:
        self._outbox = outbox
        self._result: Optional[Tuple[Any, Optional[BaseException]]] = None

    def poll(self) -> Optional[Tuple[Any, Optional[BaseException]]]:
        if self._result is None:
            try:
                self._result = self._outbox.get_nowait()
            except queue.Empty:
                return None
        return self._result

    def wait(self, timeout: Optional[float] = None) -> Tuple[Any, Optional[BaseException]]:
        if self._result is None:
            self._result = self._outbox.get(timeout=timeout)
        return self._result


# -- diagnostic -------------------------------------------------------------

EXIT_OK = 0
EXIT_NOT_AVAILABLE = 2
EXIT_NOT_RUNNING = 3
EXIT_WRONG_VERSION = 4
EXIT_COM_ERROR = 5


def probe_selection(session: "Session") -> None:
    """Print what is selected in SolidWorks, and every way of reading it.

    Run as ``python -m airfoil_converter.swcom --selection`` with something
    clicked. The pick works out what was clicked by asking the object what
    members it has, so it does not depend on any of these numbers — but two
    layouts underneath it are conventions rather than deductions, and this is
    what settles them on a real machine: whether a plane's parameters run
    normal-then-root, and whether a transform's rotation is stored by rows.
    A face reports its normal both ways at once, so a reference plane read that
    disagrees with a flat face on the same plane is the transform being
    transposed.
    """
    doc = call(session._app, "ActiveDoc")
    if doc is None:
        print("no active document, so nothing can be selected")
        return
    manager = call(doc, "SelectionManager")
    count = int(call(manager, "GetSelectedObjectCount2", -1) or 0)
    print(f"\nselected: {count}")
    if count < 1:
        print("Click something in SolidWorks and run this again.")
        return

    for index in range(1, count + 1):
        type_id = int(_try(manager, "GetSelectedObjectType3", index, -1) or 0)
        name = SELECTION_NAMES.get(type_id, "not in the table")
        obj = call(manager, "GetSelectedObject6", index, -1)
        print(f"\n  [{index}] type={type_id} ({name})")
        print(f"      read as: {_interpret(manager, index)}")

        surface = _try(obj, "GetSurface")
        if surface is not None:
            print(f"      IsPlane={_try(surface, 'IsPlane')}  PlaneParams={_try(surface, 'PlaneParams')}")
        curve = _try(obj, "GetCurve")
        if curve is not None:
            print(f"      IsLine={_try(curve, 'IsLine')}  LineParams={_try(curve, 'LineParams')}")
        for member in ("GetPoint", "X", "Y", "Z"):
            value = _try(obj, member)
            if value is not None:
                print(f"      {member}={value}")
        specific = _try(obj, "GetSpecificFeature2")
        if specific is not None:
            data = _try(_try(specific, "Transform"), "ArrayData")
            print(f"      GetSpecificFeature2 Transform.ArrayData={data}")
        sketch = _try(manager, "GetSelectedObjectsSketch", index) or _try(obj, "GetSketch")
        if sketch is not None:
            forward = _try(_try(sketch, "ModelToSketchTransform"), "ArrayData")
            inverse = _try(_try(_try(sketch, "ModelToSketchTransform"), "Inverse"), "ArrayData")
            print(f"      ModelToSketchTransform={forward}")
            print(f"      its Inverse={inverse}")


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Report what this machine's SolidWorks looks like from here.

    Run as ``python -m airfoil_converter.swcom``. Everything the live link
    depends on is printed by this one command, which is what makes a failure
    somewhere later cheap to place. Add ``--selection`` to have it describe
    what is clicked in SolidWorks instead of the curves in the part.
    """
    arguments = list(sys.argv[1:] if argv is None else argv)
    if not is_available():
        print(f"pywin32 is not usable here: {unavailable_reason()}")
        print("Install it with: pip install pywin32")
        return EXIT_NOT_AVAILABLE

    unreachable: List[Tuple[str, str]] = []
    try:
        candidates = find_candidates(unreachable)
    except SolidWorksError as exc:
        print(f"error: {exc}")
        return EXIT_COM_ERROR

    for moniker, reason in unreachable:
        print(f"unreachable: {moniker}  {reason}")

    if not candidates:
        print("No running SolidWorks was found in the Running Object Table.")
        return EXIT_NOT_RUNNING

    print(f"sessions found: {len(candidates)}")
    for candidate in candidates:
        print(f"  {candidate.moniker}  {version_label(candidate.revision)}")

    try:
        chosen = choose(candidates)
    except WrongVersion as exc:
        print(f"\n{exc}")
        return EXIT_WRONG_VERSION
    except NotRunning as exc:
        print(f"\n{exc}")
        return EXIT_NOT_RUNNING

    session = Session(chosen.app, chosen.revision, chosen.pid)
    note = " — newer than tested" if is_newer_than_tested(chosen.revision) else ""
    print(f"\nusing {session.label}, PID {session.pid}{note}")

    documents = session.documents()
    if not documents:
        print("no documents open")
        return EXIT_OK

    active = session.active_document()
    for doc in documents:
        mark = "*" if active and doc.title == active.title else " "
        where = doc.path or "(never saved)"
        print(f"{mark} {doc.title}  type={doc.doc_type}  {where}")

    if active is None:
        print("\nno active document, so no features listed")
        return EXIT_OK
    if "--selection" in arguments:
        probe_selection(session)
        return EXIT_OK

    if not active.is_part:
        print(f"\n{active.title} is not a part, so it can hold no curves")
        return EXIT_OK

    try:
        features = session.features()
    except SolidWorksError as exc:
        print(f"\nerror walking {active.title}: {exc}")
        return EXIT_COM_ERROR

    curves = [f for f in features if f.is_curve]
    print(f"\n{active.title}: {len(features)} features, {len(curves)} curve(s)")
    for curve in curves:
        print(f"    {curve.name}  ({curve.type_name})")
    return EXIT_OK


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
