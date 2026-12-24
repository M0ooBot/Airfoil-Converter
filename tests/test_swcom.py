"""The parts of the SolidWorks link that are decidable without SolidWorks.

The version gate and the session choice are pure functions over plain data
precisely so they can be tested here, on a machine with no CAD package at all.
"""

import threading
import time

import pytest

from airfoil_converter import swcom
from airfoil_converter.swcom import (
    Candidate,
    NotRunning,
    SolidWorksError,
    WrongVersion,
    choose,
    is_solidworks_moniker,
    parse_revision,
    pid_from_moniker,
    release_year,
)


def session(major, minor=0, patch=0, pid=1000, has_doc=False):
    return Candidate(
        moniker=f"SolidWorks_PID_{pid}",
        pid=pid,
        revision=(major, minor, patch),
        has_active_doc=has_doc,
    )


# -- reading a version ------------------------------------------------------


@pytest.mark.parametrize(
    "text,expected",
    [("34.0.0", (34, 0, 0)), ("34", (34,)), ("34.1.0", (34, 1, 0)), (" 33.3.0 ", (33, 3, 0))],
)
def test_parse_revision(text, expected):
    assert parse_revision(text) == expected


@pytest.mark.parametrize("text", ["", "   ", "twenty-six", "34.x.0"])
def test_parse_revision_refuses_what_is_not_a_version(text):
    with pytest.raises(SolidWorksError, match="Could not read a version"):
        parse_revision(text)


@pytest.mark.parametrize("major,year", [(32, 2024), (33, 2025), (34, 2026), (35, 2027)])
def test_release_year_follows_the_yearly_convention(major, year):
    assert release_year(major) == year


# -- recognising a session --------------------------------------------------


@pytest.mark.parametrize("name", ["SolidWorks_PID_31392", "solidworks_pid_7"])
def test_a_session_moniker_is_recognised(name):
    assert is_solidworks_moniker(name)


@pytest.mark.parametrize(
    "name", ["", "!SolidWorks", "SolidWorksDocMgr", "SolidWorks_PID_", "SolidWorks_PID_x"]
)
def test_anything_else_is_not_a_session(name):
    assert not is_solidworks_moniker(name)


def test_the_pid_comes_out_of_the_moniker():
    """No round-trip to a session we may be about to discard."""
    assert pid_from_moniker("SolidWorks_PID_31392") == 31392


# -- choosing which session to drive ----------------------------------------


def test_nothing_running_says_so():
    with pytest.raises(NotRunning, match="No running SolidWorks"):
        choose([])


def test_only_older_versions_are_refused_by_name():
    with pytest.raises(WrongVersion) as raised:
        choose([session(32), session(33)])
    message = str(raised.value)
    assert "SolidWorks 2024" in message
    assert "SolidWorks 2025" in message
    assert "2026" in message


def test_the_supported_version_is_taken():
    assert choose([session(34)]).revision == (34, 0, 0)


def test_an_older_session_alongside_a_supported_one_is_ignored():
    assert choose([session(33), session(34)]).revision == (34, 0, 0)


def test_a_newer_release_is_used_not_refused():
    """The whole point of a floor rather than an equality: 2027 must just work."""
    assert choose([session(34), session(35)]).revision == (35, 0, 0)


def test_a_service_pack_beats_the_base_release():
    assert choose([session(34, 0, 0), session(34, 1, 0)]).revision == (34, 1, 0)


def test_a_session_with_a_document_open_wins_a_tie():
    """Almost certainly the window the user is looking at."""
    quiet = session(34, pid=100, has_doc=False)
    busy = session(34, pid=200, has_doc=True)
    assert choose([quiet, busy]).pid == 200


def test_the_choice_is_deterministic_when_nothing_separates_them():
    assert choose([session(34, pid=300), session(34, pid=100)]).pid == 100


def test_a_release_newer_than_tested_is_flagged_but_still_chosen():
    chosen = choose([session(36)])
    assert chosen.revision == (36, 0, 0)
    assert swcom.is_newer_than_tested(chosen.revision)
    assert not swcom.is_newer_than_tested((34, 0, 0))


@pytest.mark.parametrize("revision,ok", [((33, 9, 9), False), ((34, 0, 0), True), ((40, 0), True)])
def test_the_floor_is_a_floor(revision, ok):
    assert swcom.meets_minimum(revision) is ok


# -- degrading without pywin32 ----------------------------------------------


def test_finding_sessions_without_pywin32_says_why(monkeypatch):
    monkeypatch.setattr(swcom, "pythoncom", None)
    assert swcom.is_available() is False
    assert swcom.unavailable_reason()
    with pytest.raises(swcom.NotAvailable):
        swcom.find_candidates()


def test_the_diagnostic_reports_a_missing_pywin32_rather_than_crashing(monkeypatch, capsys):
    monkeypatch.setattr(swcom, "pythoncom", None)
    assert swcom.main([]) == swcom.EXIT_NOT_AVAILABLE
    assert "pip install pywin32" in capsys.readouterr().out


# -- sketch coordinates -----------------------------------------------------


IDENTITY = [1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1]
# A quarter turn about Z, then 10 along X. Stored by columns, so the first
# three values are where local X ends up and the next three where local Y does.
TURNED = [0, 1, 0, -1, 0, 0, 0, 0, 1, 10, 0, 0, 1]
# What SolidWorks 2026 really reported for the Top and Right planes, with the
# normals they are known to have.
TOP_PLANE = [1, 0, 0, 0, 0, -1, 0, 1, 0, 0, 0, 0, 1]
RIGHT_PLANE = [0, 0, -1, 0, 1, 0, 1, 0, 0, 0, 0, 0, 1]


def test_an_identity_transform_leaves_a_point_where_it_was():
    assert swcom.transform_point(IDENTITY, (1.0, 2.0, 3.0)) == (1.0, 2.0, 3.0)


def test_a_transform_turns_and_then_moves():
    """Rotation first, translation second. The other order puts a sketch point
    somewhere plausible but wrong, which is the whole risk of a pick."""
    assert swcom.transform_point(TURNED, (1.0, 0.0, 0.0)) == (10.0, 1.0, 0.0)
    assert swcom.transform_point(TURNED, (0.0, 1.0, 0.0)) == (9.0, 0.0, 0.0)


@pytest.mark.parametrize(
    "data,normal",
    [(IDENTITY, (0.0, 0.0, 1.0)), (TOP_PLANE, (0.0, 1.0, 0.0)), (RIGHT_PLANE, (1.0, 0.0, 0.0))],
)
def test_the_rotation_is_stored_by_columns_not_rows(data, normal):
    """The three reference planes, as SolidWorks 2026 actually reported them.

    Reading the rotation as rows transposes it, which is silent on the Front
    plane because its transform is the identity, and turns the other two
    normals round. That is exactly what the first probe found."""
    assert swcom.transform_point(data, (0.0, 0.0, 1.0)) == normal


def test_the_translation_alone_places_the_sketch_origin():
    assert swcom.transform_point(TURNED, (0.0, 0.0, 0.0)) == (10.0, 0.0, 0.0)


def test_the_scale_at_the_end_is_applied():
    doubled = list(IDENTITY)
    doubled[12] = 2.0
    assert swcom.transform_point(doubled, (1.0, 2.0, 3.0)) == (2.0, 4.0, 6.0)


def test_a_transform_without_a_scale_is_still_read():
    """Twelve values is a valid answer; the scale is only the thirteenth."""
    assert swcom.transform_point(IDENTITY[:12], (1.0, 2.0, 3.0)) == (1.0, 2.0, 3.0)


# -- the worker thread ------------------------------------------------------


class FakeSession:
    def __init__(self):
        self.calls = []


def test_the_worker_runs_work_on_its_own_thread_and_returns_plain_data():
    worker = swcom.Worker(connect_fn=FakeSession)
    try:
        call = worker.submit(lambda s: "answer")
        value, error = call.wait(timeout=5)
        assert (value, error) == ("answer", None)
    finally:
        worker.shutdown()


def test_a_failure_comes_back_as_a_value_not_a_dead_thread():
    def explode(_session):
        raise RuntimeError("SolidWorks said no")

    worker = swcom.Worker(connect_fn=FakeSession)
    try:
        value, error = worker.submit(explode).wait(timeout=5)
        assert value is None
        assert isinstance(error, RuntimeError)

        # The thread must still be alive and usable afterwards.
        assert worker.submit(lambda s: 1).wait(timeout=5) == (1, None)
    finally:
        worker.shutdown()


def test_a_failed_call_drops_the_session_so_the_next_one_reconnects():
    made = []

    def connect_fn():
        made.append(object())
        return made[-1]

    def explode(_session):
        raise RuntimeError("connection lost")

    worker = swcom.Worker(connect_fn=connect_fn)
    try:
        worker.submit(lambda s: None).wait(timeout=5)
        assert len(made) == 1
        worker.submit(explode).wait(timeout=5)
        worker.submit(lambda s: None).wait(timeout=5)
        assert len(made) == 2
    finally:
        worker.shutdown()


def test_a_connection_failure_is_reported_not_raised_on_the_thread():
    def refuse():
        raise swcom.NotRunning("nothing there")

    worker = swcom.Worker(connect_fn=refuse)
    try:
        value, error = worker.submit(lambda s: 1).wait(timeout=5)
        assert value is None
        assert isinstance(error, swcom.NotRunning)
    finally:
        worker.shutdown()


def test_polling_returns_at_once_whether_or_not_the_answer_is_ready():
    """The interface polls this on a timer, so it must never wait for anything."""
    started = threading.Event()
    release = threading.Event()

    def slow(_session):
        started.set()
        release.wait(5)
        return 42

    worker = swcom.Worker(connect_fn=FakeSession)
    try:
        call = worker.submit(slow)
        assert started.wait(5)

        # The job is definitely still running, so poll must say "not yet"
        # rather than block until it finishes.
        began = time.monotonic()
        assert call.poll() is None
        assert time.monotonic() - began < 0.5

        release.set()
        assert call.wait(timeout=5) == (42, None)
        assert call.poll() == (42, None)
    finally:
        release.set()
        worker.shutdown()


def test_the_worker_reports_being_busy_while_a_call_is_in_flight():
    """Two interleaved refresh sequences would corrupt a part, so the window
    disables Export on this rather than queueing a second one."""
    started = threading.Event()
    release = threading.Event()

    def slow(_session):
        started.set()
        release.wait(5)
        return None

    worker = swcom.Worker(connect_fn=FakeSession)
    try:
        call = worker.submit(slow)
        assert started.wait(5)
        assert worker.busy() is True
        release.set()
        call.wait(timeout=5)
        for _ in range(100):
            if not worker.busy():
                break
            time.sleep(0.01)
        assert worker.busy() is False
    finally:
        release.set()
        worker.shutdown()


# -- reaching a member ------------------------------------------------------


def test_a_member_that_comes_back_as_a_method_is_called():
    """GetEdges and ReleaseSelectionAccess come back uncalled through late
    binding; a value never does, so a method object is the one to call."""

    class Body:
        @property
        def Name(self):
            return "Surface-Loft1"

        def GetEdges(self):
            return ["e1", "e2"]

        def Select4(self, append, data):
            return (append, data)

    assert swcom.call(Body(), "Name") == "Surface-Loft1"
    assert swcom.call(Body(), "GetEdges") == ["e1", "e2"]
    assert swcom.call(Body(), "Select4", True, "data") == (True, "data")


# -- rebuilding -------------------------------------------------------------


class FakeEdge:
    """One edge of a body. Its two ends are what tells the loops apart."""

    def __init__(self, calls, tag, start, end):
        self.calls = calls
        self.tag = tag
        self.start = start        # in metres, as SolidWorks holds them
        self.end = end

    @property
    def GetCurve(self):
        # Reading the parameters without this first is what the help warns of.
        self.calls.append(("GetCurve", self.tag))
        return object()

    @property
    def GetCurveParams2(self):
        return list(self.start) + list(self.end) + [0.0, 1.0, 0.0, 0.0, 0.0]

    def Select4(self, append, data):
        self.calls.append(("Select4", self.tag, append))
        return True


class FakeBody:
    def __init__(self, name, edges):
        self.Name = name
        self.edges = edges

    @property
    def GetEdges(self):
        return list(self.edges)


class FakeFace:
    def __init__(self, body, area=0.0):
        self.body = body
        self.area = area          # square millimetres, as the tests think

    @property
    def GetBody(self):
        return self.body

    @property
    def GetArea(self):
        return self.area / 1e6    # square metres, as SolidWorks answers


class FakeDefinition:
    def __init__(self, points):
        # Metres, flat, as a curve feature hands them back.
        self.PointArray = [c / 1000.0 for p in points for c in p]


class FakeFeature:
    """A feature in the tree. Its name is a property both ways, as COM's is."""

    def __init__(self, name, type_name="RefCurve", body=None, points=None, area=0.0):
        self._name = name
        self._type = type_name
        self.body = body
        self.points = points
        self.area = area
        self.suppressed = False
        self.doc = None
        self.next = None

    @property
    def GetFaces(self):
        return [FakeFace(self.body, self.area)] if self.body else None

    @property
    def IsSuppressed(self):
        return self.suppressed

    def SetSuppression2(self, action, configuration, names):
        self.doc.calls.append(("SetSuppression2", self._name, action))
        if self._name in self.doc.wont_unsuppress and action == swcom.UNSUPPRESS:
            return False
        self.suppressed = action == swcom.SUPPRESS
        # What a body feature carries with it, and does not bring back.
        if action == swcom.SUPPRESS:
            for child in self.doc.children.get(self._name, ()):
                child.suppressed = True
        return True

    def Select2(self, append, mark):
        self.doc.calls.append(("Select2", self._name))
        self.doc.selected = self
        return True

    @property
    def GetDefinition(self):
        return FakeDefinition(self.points) if self.points else None

    @property
    def Name(self):
        return self._name

    @Name.setter
    def Name(self, value):
        self._name = value

    @property
    def GetTypeName2(self):
        return self._type

    @property
    def GetNextFeature(self):
        return self.next


class FakeLastFeature:
    """The last feature in the tree, which is the one worth asking whether any
    of the tree is still rolled back."""

    def __init__(self, doc):
        self.doc = doc

    @property
    def IsRolledBack(self):
        self.doc.calls.append(("IsRolledBack",))
        return self.doc.rolled_back


class FakeCompositeData:
    """A composite curve's definition: reading it rolls the model back, and
    the release is a Sub — no arguments, no result — that rolls it forward
    again, unless ``release_restores`` says this SolidWorks does not."""

    def __init__(self, doc, sources, release_restores=True):
        self.doc = doc
        self.sources = sources
        self.release_restores = release_restores

    def AccessSelections(self, top_doc, component):
        self.doc.calls.append(("AccessSelections",))
        self.doc.rolled_back = True
        return True

    def GetEntitiesToJoin(self, kinds):
        self.doc.calls.append(("GetEntitiesToJoin",))
        return [FakeEntity(name) for name in self.sources]

    def ReleaseSelectionAccess(self):
        self.doc.calls.append(("ReleaseSelectionAccess",))
        if self.release_restores:
            self.doc.rolled_back = False


class FakeEntity:
    def __init__(self, name):
        self.Name = name


class FakeCompositeFeature:
    """A composite in the tree walk ``_curve_feature`` does, carrying the
    definition that takes and releases the selection access."""

    def __init__(self, doc, name, sources, release_restores=True):
        self._name = name
        self.next = None
        self.doc = doc
        self.suppressed = False
        self.GetDefinition = FakeCompositeData(doc, sources, release_restores)
        self.sources = list(sources)

    @property
    def GetParents(self):
        # In an order of SolidWorks' own, and without touching the rollback.
        return [FakeFeature(name) for name in reversed(self.sources)]

    @property
    def IsSuppressed(self):
        return self.suppressed

    @property
    def Name(self):
        return self._name

    @property
    def GetTypeName2(self):
        return swcom.COMPOSITE_TYPE_NAME

    @property
    def GetNextFeature(self):
        return self.next


class FakeManager:
    """The feature manager: the rollback bar, the tree listing, and the call
    that knits a capped loft into a solid.

    ``lies`` is SolidWorks 2026 as observed: ``EditRollback`` answering True
    for a position it did not move the bar to.
    """

    def __init__(self, doc, refuse=(), lies=()):
        self.doc = doc
        self.calls = doc.calls
        self.refuse = set(refuse)
        self.lies = set(lies)
        self.refuse_knit = False

    def EditRollback(self, position, name):
        self.doc.calls.append(("EditRollback", position, name))
        if position in self.refuse:
            return False
        if position not in self.lies:
            self.doc.rolled_back = position != swcom.ROLLBACK_TO_END
        return True

    def GetFeatures(self, top_only):
        return list(self.doc.features)

    def InsertSewRefSurface(self, gap_filters, form_solid, merge, tolerance, gap_range):
        self.calls.append(
            ("InsertSewRefSurface", gap_filters, form_solid, merge, tolerance, gap_range)
        )
        if self.refuse_knit:
            return None
        if form_solid and self.doc.knit_makes_solid:
            self.doc.solids += 1
        return self.doc.add("Surface-Knit1", "SewRefSurface",
                            body=FakeBody("Surface-Knit1", []))


class FakeExtension:
    def __init__(self, doc):
        self.doc = doc
        self.calls = doc.calls
        self.refuse = set()

    def SelectByID2(self, name, kind, x, y, z, append, mark, callout, options):
        self.calls.append(("SelectByID2", name, kind, append, mark))
        return name not in self.refuse

    @property
    def GetLastFeatureAdded(self):
        return self.doc.features[-1] if self.doc.features else None

    def DeleteSelection2(self, options):
        gone = self.doc.selected
        self.calls.append(("DeleteSelection2", gone._name if gone else None))
        if gone is None:
            return False
        self.doc.features = [f for f in self.doc.features if f is not gone]
        for a, b in zip(self.doc.features, self.doc.features[1:] + [None]):
            a.next = b
        self.doc.selected = None
        return True


class FakeDoc:
    """A document that records what was asked of it, as late binding would.

    A member taking no arguments is reached as an attribute, so ``EditRebuild3``
    and ``FeatureManager`` have to be properties here and ``ForceRebuild3`` a
    method — which is the distinction :func:`swcom.call` exists to make.
    """

    def __init__(self, refuse=(), lies=(), features=()):
        self.calls = []
        self.features = []
        self.rolled_back = False
        self.refuse_cap = False
        self.cap_area = 4046.8       # square millimetres the next cap comes out at
        self.solids = 16             # what a real part already holds
        self.knit_makes_solid = True
        self.selected = None
        self.children = {}           # what a feature's suppression carries with it
        self.wont_unsuppress = set()
        self.manager = FakeManager(self, refuse, lies)
        self.extension = FakeExtension(self)
        self.GetTitle = "Wing.SLDPRT"
        for name in features:
            self.add(name)

    def add(self, name, type_name="RefCurve", body=None, points=None, area=0.0):
        return self._append(FakeFeature(name, type_name, body, points, area))

    def GetBodies2(self, kind, visible_only):
        self.calls.append(("GetBodies2", kind, visible_only))
        return [object()] * (self.solids if kind == swcom.SOLID_BODY else 0)

    def add_composite(self, name, sources, release_restores=True):
        """A composite curve in the tree, whose definition is the thing that
        takes the selection access and gives it back."""
        return self._append(FakeCompositeFeature(self, name, sources, release_restores))

    def _append(self, made):
        made.doc = self
        if self.features:
            self.features[-1].next = made
        self.features.append(made)
        return made

    @property
    def FirstFeature(self):
        return self.features[0] if self.features else None

    def FeatureByName(self, name):
        self.calls.append(("FeatureByName", name))
        return next((f for f in self.features if f._name == name), None)

    @property
    def GetFeatureCount(self):
        return len(self.features)

    def FeatureByPositionReverse(self, number):
        self.calls.append(("FeatureByPositionReverse", number))
        return FakeLastFeature(self)

    @property
    def SelectionManager(self):
        return self

    @property
    def CreateSelectData(self):
        return "select-data"

    @property
    def InsertPlanarRefSurface(self):
        self.calls.append(("InsertPlanarRefSurface",))
        if self.refuse_cap:
            return False
        self.add("Surface-Plane1", "RefSurface",
                 body=FakeBody("Surface-Plane1", []), area=self.cap_area)
        return True

    @property
    def Extension(self):
        return self.extension

    def ClearSelection2(self, whole):
        self.calls.append(("ClearSelection2", whole))
        return True

    @property
    def FeatureManager(self):
        return self.manager

    @property
    def EditRebuild3(self):
        self.calls.append(("EditRebuild3",))
        return True

    def ForceRebuild3(self, top_only):
        self.calls.append(("ForceRebuild3", top_only))
        return True


class FakeApp:
    def __init__(self, doc):
        self.ActiveDoc = doc


def rebuilding_session(refuse=(), lies=(), features=()):
    doc = FakeDoc(refuse, lies, features)
    return swcom.Session(FakeApp(doc), (34, 0, 0), 1000), doc


@pytest.fixture
def no_variants(monkeypatch):
    """A typed COM null needs pythoncom, which is not here. Everything else in
    the two calls below is the real thing."""
    monkeypatch.setattr(swcom, "_null_dispatch", lambda: None)


def test_a_rebuild_regenerates_only_what_changed():
    """ForceRebuild3 redoes all 397 features of the real part, 25 seconds'
    worth; EditRebuild3 redoes the ones a reloaded curve feeds, in 0.8, and
    the geometry it left was identical."""
    session, doc = rebuilding_session()
    assert session.rebuild() is True
    assert doc.calls == [("EditRebuild3",)]


def test_a_forced_rebuild_is_still_reachable():
    session, doc = rebuilding_session()
    assert session.rebuild(force=True) is True
    assert doc.calls == [("ForceRebuild3", False)]


# -- the rollback bar -------------------------------------------------------


def test_the_bar_is_rolled_back_to_just_after_a_feature():
    """Reloading a curve on a live tree cost 25 seconds a curve on the real
    part, and half a second with the bar sitting just after the curves."""
    session, doc = rebuilding_session()
    session.roll_back_to("wing_root_upper")
    assert doc.calls == [("EditRollback", swcom.ROLLBACK_AFTER_FEATURE, "wing_root_upper")]


def test_a_bar_that_will_not_move_is_an_error_not_a_silence():
    session, doc = rebuilding_session(refuse=[swcom.ROLLBACK_AFTER_FEATURE])
    with pytest.raises(SolidWorksError, match="could not be rolled back"):
        session.roll_back_to("wing_root_upper")


def test_rolling_forward_goes_to_the_end_and_checks_it_got_there():
    """Never "previous position": on SolidWorks 2026 it answers True and moves
    nothing, and the return of the call that does move it is not trusted
    either — the last feature is asked."""
    session, doc = rebuilding_session()
    session.roll_back_to("wing_root_upper")
    assert doc.rolled_back
    session.roll_forward()
    assert not doc.rolled_back
    assert doc.calls[1:] == [
        ("EditRollback", swcom.ROLLBACK_TO_END, ""),
        ("FeatureByPositionReverse", 0),
        ("IsRolledBack",),
    ]
    assert not any(c[0] == "EditRollback" and c[1] == swcom.ROLLBACK_TO_PREVIOUS
                   for c in doc.calls)


@pytest.fixture
def win32(monkeypatch):
    """pywin32's typed nulls and by-ref variants, which the read needs to
    build even though nothing here marshals them: this suite runs on Linux."""
    import types

    stub = types.SimpleNamespace(VT_DISPATCH=9, VT_BYREF=0x4000, VT_VARIANT=12, VT_I4=3, VT_BOOL=11)
    monkeypatch.setattr(swcom, "pythoncom", stub, raising=False)
    monkeypatch.setattr(swcom, "VARIANT", lambda kind, value: (kind, value), raising=False)


def test_reading_what_a_composite_joins_releases_the_access_it_took(win32):
    """AccessSelections rolls the model back to just before the feature, and
    ReleaseSelectionAccess is the Sub that puts it forward. Reached as an
    attribute it never ran, and every push left the part rolled back."""
    session, doc = rebuilding_session()
    doc.add_composite("rib_joined", ["rib_airfoil", "rib_airfoil_te"])
    assert session.composite_sources("rib_joined") == ["rib_airfoil", "rib_airfoil_te"]
    assert ("ReleaseSelectionAccess",) in doc.calls
    assert not doc.rolled_back
    assert not any(c[0] == "EditRollback" for c in doc.calls)   # the release was enough


def test_a_composite_s_parents_are_read_without_rolling_back():
    session, doc = rebuilding_session()
    doc.add_composite("rib_joined", ["rib_airfoil", "rib_airfoil_te"])
    assert sorted(session.composite_parents("rib_joined")) == ["rib_airfoil", "rib_airfoil_te"]
    assert not [c for c in doc.calls if c[0] in ("EditRollback", "AccessSelections")]

def test_a_release_that_leaves_the_tree_rolled_back_is_followed_by_a_roll_forward(win32):
    session, doc = rebuilding_session()
    doc.add_composite("rib_joined", ["a", "b"], release_restores=False)
    assert session.composite_sources("rib_joined") == ["a", "b"]
    assert not doc.rolled_back
    assert ("EditRollback", swcom.ROLLBACK_TO_END, "") in doc.calls


def test_a_tree_the_user_had_rolled_back_is_left_rolled_back_by_a_read(win32):
    session, doc = rebuilding_session()
    doc.add_composite("rib_joined", ["a", "b"], release_restores=False)
    doc.rolled_back = True
    session.composite_sources("rib_joined")
    assert doc.rolled_back
    assert not any(c[0] == "EditRollback" for c in doc.calls)


def test_each_feature_says_whether_the_bar_rolled_it_back():
    """What tells whether the bar landed after every curve: a listing of the
    tree does not come in the tree's order."""
    import types

    session, _ = rebuilding_session()
    behind = {"wing_s01": False, "wing_s02": True, "wing_s03": True}
    session._curve_feature = lambda name: types.SimpleNamespace(IsRolledBack=behind[name])
    assert session.rolled_back(["wing_s01", "wing_s02", "wing_s03"]) == ["wing_s02", "wing_s03"]


def test_a_tree_that_answers_yes_and_stays_rolled_back_is_an_error():
    """The one state worse than a slow export: half a part, handed back."""
    session, doc = rebuilding_session(lies=[swcom.ROLLBACK_TO_END])
    session.roll_back_to("wing_root_upper")
    with pytest.raises(SolidWorksError, match="could not be rolled forward"):
        session.roll_forward()
    assert doc.rolled_back


# -- capping a surface loft into a solid ------------------------------------
#
# The construction these pin was run on SolidWorks 2026 on 2026-09-22; what is
# pinned here is what the app sends it.


def wing_body(tip_edges=3):
    """A surface loft's body: a loop at each end and the seams between them.

    Metres. The root loop stands in the plane x = 0 and the tip loop in
    x = -0.998, which is where a wing a metre long puts them. A fourth edge at
    the tip is the sliver face the real loft grew.
    """
    root = [FakeEdge([], f"root{k}", (0.0, 0.0, -0.05 * k), (0.0, 0.0, -0.05 * (k + 1)))
            for k in range(3)]
    tip = [FakeEdge([], f"tip{k}", (-0.998, 0.0, -0.05 * k), (-0.998, 0.0, -0.05 * (k + 1)))
           for k in range(tip_edges)]
    seams = [FakeEdge([], f"seam{k}", (0.0, 0.0, -0.05 * k), (-0.998, 0.0, -0.05 * k))
             for k in range(3)]
    return root, tip, seams


# A wing's end profile is a composite of three curves, and the loop they make
# encloses 1,500 mm²: a triangle 20 mm deep over a 150 mm chord.
def profile_pieces(x):
    return (
        ("upper", [(x, 0.0, 0.0), (x, 20.0, -30.0)]),
        ("lower", [(x, 20.0, -30.0), (x, 0.0, -150.0)]),
        ("te", [(x, 0.0, -150.0), (x, 0.0, 0.0)]),
    )


PROFILE_AREA = 1500.0


def capping_session(refuse_cap=False, tip_edges=3, cap_area=4046.8):
    root, tip, seams = wing_body(tip_edges)
    session, doc = rebuilding_session()
    for edge in root + tip + seams:
        edge.calls = doc.calls
    doc.add("wing_loft_surface", "BlendRefSurface",
            body=FakeBody("Surface-Loft1", root + tip + seams))
    for end, x in (("root", 0.0), ("tip", -998.0)):
        for tag, points in profile_pieces(x):
            doc.add(f"{end}_{tag}", "CurveInFile", points=points)
        doc.add_composite(f"{end}_joined", [f"{end}_{tag}" for tag, _ in profile_pieces(x)])
    doc.refuse_cap = refuse_cap
    doc.cap_area = cap_area
    return session, doc


def test_a_cap_takes_the_end_edges_that_lie_in_the_profile_s_plane(win32):
    """The loft's own end edges, told apart by the plane the profile lies in.
    Neither a composite curve nor the curves it joins will do as a boundary —
    SolidWorks refuses those outright, which is what sent this here."""
    session, doc = capping_session()
    assert session.cap_end("wing_loft_surface", "root_joined", "root_cap") == "root_cap"

    assert [c for c in doc.calls if c[0] == "Select4"] == [
        ("Select4", "root0", False), ("Select4", "root1", True), ("Select4", "root2", True),
    ]
    assert ("InsertPlanarRefSurface",) in doc.calls
    # The curve has to be asked for before its parameters can be read.
    assert [c[0] for c in doc.calls].index("GetCurve") < [c[0] for c in doc.calls].index("Select4")
    assert [f.Name for f in doc.features][-1] == "root_cap"


def test_a_cap_at_the_other_end_takes_the_other_loop(win32):
    session, doc = capping_session()
    session.cap_end("wing_loft_surface", "tip_joined", "tip_cap")
    assert [c[1] for c in doc.calls if c[0] == "Select4"] == ["tip0", "tip1", "tip2"]


def test_a_composite_profile_is_read_through_the_curves_it_joins(win32):
    """A wing's end profile is a composite of three curves, and a composite has
    no points of its own to read."""
    session, doc = capping_session()
    assert len(session.profile_pieces("root_joined")) == 3
    assert ("GetEntitiesToJoin",) in doc.calls
    assert ("ReleaseSelectionAccess",) in doc.calls
    assert session.profile_points("root_joined")[0] == (0.0, 0.0, 0.0)


def test_an_end_with_no_edges_in_that_plane_says_so(win32):
    session, doc = capping_session()
    doc.add("nowhere_only", "CurveInFile",
            points=[(500.0, 0.0, 0.0), (500.0, 20.0, -30.0), (500.0, 0.0, -150.0)])
    doc.add_composite("nowhere", ["nowhere_only"])
    with pytest.raises(SolidWorksError, match="No edge of wing_loft_surface lies in the plane"):
        session.cap_end("wing_loft_surface", "nowhere", "root_cap")


def test_an_end_with_more_edges_than_the_profile_has_pieces_is_the_sliver(win32):
    """What a fourth edge at the tip means: the loft has grown a sliver face
    there, and the surface SolidWorks puts across its little loop is not the
    end of the wing. Refused before anything is made."""
    session, doc = capping_session(tip_edges=4)
    with pytest.raises(SolidWorksError, match="has 4 edges where the profile has 3 pieces"):
        session.cap_end("wing_loft_surface", "tip_joined", "tip_cap")
    assert ("InsertPlanarRefSurface",) not in doc.calls


def test_a_cap_that_does_not_span_the_end_is_taken_out_again(win32):
    """0.078 mm² against 4,046.8 on the real part: a face across a sliver's own
    loop, which SolidWorks made and answered True to."""
    session, doc = capping_session(cap_area=0.078)
    with pytest.raises(SolidWorksError, match=r"0\.078 mm² against the section's 1500\.0 mm²"):
        session.cap_end("wing_loft_surface", "root_joined", "root_cap")
    assert ("DeleteSelection2", "Surface-Plane1") in doc.calls
    assert "Surface-Plane1" not in [f.Name for f in doc.features]


def test_a_cap_just_under_the_section_is_taken_for_the_section(win32):
    """The face is bounded by splines and the area compared with it is the
    polygon through the profile's points, so they are not equal; the line is
    half, which nothing real comes near."""
    session, _ = capping_session(cap_area=PROFILE_AREA * 0.99)
    assert session.cap_end("wing_loft_surface", "root_joined", "root_cap") == "root_cap"


def test_a_cap_solidworks_refuses_says_how_many_edges_it_was_given(win32):
    """What a sliver face at the tip used to look like from here: the loop is
    there, and nothing will put a surface across it."""
    session, _ = capping_session(refuse_cap=True)
    with pytest.raises(SolidWorksError, match="would not put a planar surface across the 3 edges"):
        session.cap_end("wing_loft_surface", "root_joined", "root_cap")


def knitting_session(makes_solid=True):
    session, doc = rebuilding_session()
    for feature, body in (("wing_loft_surface", "Surface-Loft1"),
                          ("root_cap", "Surface-Plane1"),
                          ("tip_cap", "Surface-Plane2")):
        doc.add(feature, "RefSurface", body=FakeBody(body, []))
    doc.knit_makes_solid = makes_solid
    return session, doc


def test_a_knit_selects_the_bodies_by_name_and_asks_for_a_solid(no_variants):
    """Bodies, not features: IBody2 has no Select4 and Select2 raises through
    pywin32, so each one is picked out by the name it carries."""
    session, doc = knitting_session()

    assert session.knit_to_solid(
        ["wing_loft_surface", "root_cap", "tip_cap"], "wing_loft") == "wing_loft"
    assert [c for c in doc.calls if c[0] == "SelectByID2"] == [
        ("SelectByID2", "Surface-Loft1", "SURFACEBODY", False, 1),
        ("SelectByID2", "Surface-Plane1", "SURFACEBODY", True, 1),
        ("SelectByID2", "Surface-Plane2", "SURFACEBODY", True, 1),
    ]
    assert [c for c in doc.calls if c[0] == "InsertSewRefSurface"] == [
        ("InsertSewRefSurface", True, True, False, swcom.KNIT_TOLERANCE, swcom.KNIT_GAP_RANGE)
    ]
    # Counted either side, because the call answers the same way whichever it did.
    assert [c for c in doc.calls if c[0] == "GetBodies2"] == [
        ("GetBodies2", swcom.SOLID_BODY, False), ("GetBodies2", swcom.SOLID_BODY, False),
    ]


def test_a_knit_that_sews_a_sheet_is_not_a_solid_and_says_so(no_variants):
    """The 1.30 set at every guide: three sheets went in, one sheet came out,
    the feature was there and the call answered True."""
    session, doc = knitting_session(makes_solid=False)
    before = doc.solids

    with pytest.raises(swcom.NotASolid, match="sewed them into a sheet rather than a solid"):
        session.knit_to_solid(["wing_loft_surface", "root_cap", "tip_cap"], "wing_loft")
    assert doc.solids == before
    assert ("DeleteSelection2", "Surface-Knit1") in doc.calls
    assert "Surface-Knit1" not in [f.Name for f in doc.features]


def test_a_sewn_sheet_is_still_a_solidworks_error_to_anything_that_cares():
    """So that every handler that already catches one keeps working."""
    assert issubclass(swcom.NotASolid, SolidWorksError)


def test_a_knit_can_be_asked_for_a_plain_surface_instead(no_variants):
    session, doc = knitting_session(makes_solid=False)
    session.knit_to_solid(["wing_loft_surface", "root_cap"], "knitted", solid=False)
    assert [c[2] for c in doc.calls if c[0] == "InsertSewRefSurface"] == [False]
    # Nothing to count: a surface knit was never going to make a body.
    assert not [c for c in doc.calls if c[0] == "GetBodies2"]


def test_a_knit_that_will_not_form_a_solid_says_what_it_was_given(no_variants):
    session, doc = knitting_session()
    doc.manager.refuse_knit = True
    with pytest.raises(SolidWorksError, match="would not knit wing_loft_surface and root_cap"):
        session.knit_to_solid(["wing_loft_surface", "root_cap"], "knitted")


def test_a_knit_of_one_surface_is_refused_before_solidworks_sees_it():
    session, _ = rebuilding_session(features=["a"])
    with pytest.raises(SolidWorksError, match="at least two surfaces"):
        session.knit_to_solid(["a"], "knitted")



# -- finding features without listing the tree ------------------------------


class NamelessDoc(FakeDoc):
    """A document that will not answer by name: the walk has to find it."""

    def FeatureByName(self, name):
        raise AttributeError("FeatureByName")


class UnwalkableDoc(FakeDoc):
    @property
    def FirstFeature(self):
        raise AssertionError("the tree was walked")


def test_a_feature_is_found_by_name_without_walking_the_tree():
    """One call against a walk of the whole tree: three seconds on a real part."""
    doc = UnwalkableDoc(features=["a", "b", "c"])
    session = swcom.Session(FakeApp(doc), (34, 0, 0), 1000)
    assert session._curve_feature("c").Name == "c"
    assert ("FeatureByName", "c") in doc.calls


def test_a_document_that_will_not_answer_by_name_is_walked():
    doc = NamelessDoc(features=["a", "b", "c"])
    session = swcom.Session(FakeApp(doc), (34, 0, 0), 1000)
    assert session._curve_feature("c").Name == "c"
    with pytest.raises(SolidWorksError, match="No feature called 'd'"):
        session._curve_feature("d")


def test_an_insert_that_adds_two_features_cannot_be_told_apart(win32):
    session, doc = capping_session()
    refuse = doc.__class__.InsertPlanarRefSurface.fget

    def twice(self):
        self.add("Surface-Plane0", "RefSurface")
        return refuse(self)

    doc.__class__ = type("Twice", (FakeDoc,), {"InsertPlanarRefSurface": property(twice)})
    with pytest.raises(SolidWorksError, match="added 2 features"):
        session.cap_end("wing_loft_surface", "root_joined", "root_cap")


# -- putting a suppression cascade back -------------------------------------


def suppression_session():
    """A body feature with what was built on it, in tree order."""
    session, doc = rebuilding_session()
    for name in ("wing_loft", "Split1", "Sketch9<3>", "Insert1", "Plane7", "other_loft"):
        doc.add(name)
    doc.children["wing_loft"] = [f for f in doc.features if f.Name != "wing_loft"][:4]
    return session, doc


class FolderFeature(FakeFeature):
    """A feature with features under it, as SolidWorks has them: the first
    reached by GetFirstSubFeature, the rest by GetNextSubFeature, and
    GetNextFeature from any of them running on down the main tree."""

    def __init__(self, name, subs=()):
        super().__init__(name)
        self.subs = [FolderFeature(sub) for sub in subs]
        for a, b in zip(self.subs, self.subs[1:] + [None]):
            a.next_sub = b

    next_sub = None

    @property
    def GetFirstSubFeature(self):
        return self.subs[0] if self.subs else None

    @property
    def GetNextSubFeature(self):
        return self.next_sub


def test_the_walk_takes_each_feature_under_a_folder_once():
    doc = FakeDoc()
    for made in (FolderFeature("Folder1", ["Curve1", "Curve2"]), FolderFeature("Loft1"),
                 FolderFeature("Split1", ["Sketch9<3>"])):
        doc._append(made)
    for sub in doc.features[0].subs + doc.features[2].subs:
        sub.next = doc.features[1]     # where the main tree carries on
    session = swcom.Session(FakeApp(doc), (34, 0, 0), 1000)
    assert [f.Name for f in session._walk_objects(doc.FirstFeature)] == [
        "Folder1", "Curve1", "Curve2", "Loft1", "Split1", "Sketch9<3>",
    ]

class TreeFolder(FakeFeature):
    """A folder or its closing tag: both answer with what the folder holds."""

    def __init__(self, name, held):
        super().__init__(name, swcom.FOLDER_TYPE_NAME)
        self.held = held

    @property
    def GetSpecificFeature2(self):
        return self

    @property
    def GetFeatures(self):
        return list(self.held)


def folder_doc(*layout):
    """``("[", name)`` opens a folder, ``("]", name)`` closes the one open."""
    doc, stack = FakeDoc(), []
    for kind, name in layout:
        if kind == "[":
            made = TreeFolder(name, [])
            stack.append(made)
            doc._append(made)
        elif kind == "]":
            opened = stack.pop()
            doc._append(TreeFolder(name, opened.held))
        else:
            made = doc.add(name)
        if kind != "]" and len(stack) > (kind == "["):
            stack[-2 if kind == "[" else -1].held.append(made)
    return swcom.Session(FakeApp(doc), (34, 0, 0), 1000)


def test_a_closing_tag_with_a_number_after_it_still_closes_its_folder():
    """Measured in SolidWorks 2026 (E91): with ``Folder1___EndTag___`` taken by a
    folder since renamed, a part opened again names the next folder
    ``Folder1`` and its tag ``Folder1___EndTag___0``. Read as a folder, that
    tag took the lofts after it, and arranging went wrong from there."""
    session = folder_doc(
        ("[", "Wing Curves"),
        ("[", "wing"), ("", "wing_s01"), ("]", "Folder1___EndTag___"),
        ("[", "wing_cut"), ("", "wing_cut_s01"), ("]", "Folder1___EndTag___0"),
        ("]", "Folder2___EndTag___"),
        ("", "wing_loft"),
    )
    assert session.folders() == {
        "Wing Curves": ["wing", "wing_cut"],
        "wing": ["wing_s01"],
        "wing_cut": ["wing_cut_s01"],
    }


def test_a_folder_named_like_a_tag_is_still_read_as_a_folder():
    """What the misreading left in the user's part: a folder that opens, called
    ``Folder4___EndTag___0``."""
    session = folder_doc(
        ("[", "Folder4___EndTag___0"), ("", "cut_s01"), ("]", "Folder6___EndTag___"),
        ("", "cut_loft"),
    )
    assert session.folders() == {"Folder4___EndTag___0": ["cut_s01"]}


def test_the_state_of_every_feature_is_read_in_tree_order():
    session, doc = suppression_session()
    state = session.suppression_state()
    assert [item.name for item in state] == [
        "wing_loft", "Split1", "Sketch9<3>", "Insert1", "Plane7", "other_loft"]
    assert not any(item.suppressed for item in state)


def test_suppressing_a_body_feature_carries_what_was_built_on_it():
    """Which is the whole difficulty: unsuppressing the parent brings none of
    them back, and one of them is named ``Sketch9<3>``, which cannot be looked
    up again."""
    session, doc = suppression_session()
    state = session.suppression_state()
    session.set_suppressed("wing_loft", True)
    assert [f.Name for f in doc.features if f.suppressed] == [
        "wing_loft", "Split1", "Sketch9<3>", "Insert1", "Plane7"]

    session.set_suppressed("wing_loft", False)
    assert [f.Name for f in doc.features if f.suppressed] == [
        "Split1", "Sketch9<3>", "Insert1", "Plane7"]

    assert session.restore_suppression(state) == []
    assert not [f.Name for f in doc.features if f.suppressed]


def test_what_was_already_suppressed_is_left_where_it_was():
    session, doc = suppression_session()
    doc.features[-1].suppressed = True          # the user had this one off
    state = session.suppression_state()
    session.set_suppressed("wing_loft", True)
    assert session.restore_suppression(state) == []
    assert [f.Name for f in doc.features if f.suppressed] == ["other_loft"]
    # Nothing was said to the feature that had not moved.
    assert not [c for c in doc.calls if c[0] == "SetSuppression2" and c[1] == "other_loft"]


def test_the_restore_works_down_the_tree_from_the_parent():
    session, doc = suppression_session()
    state = session.suppression_state()
    session.set_suppressed("wing_loft", True)
    doc.calls.clear()
    session.restore_suppression(state)
    assert [c[1] for c in doc.calls if c[0] == "SetSuppression2"] == [
        "wing_loft", "Split1", "Sketch9<3>", "Insert1", "Plane7"]


def test_a_feature_that_will_not_come_back_is_named():
    """A part handed back with features suppressed is worth saying out loud."""
    session, doc = suppression_session()
    state = session.suppression_state()
    session.set_suppressed("wing_loft", True)
    doc.wont_unsuppress = {"Sketch9<3>"}
    assert session.restore_suppression(state) == ["Sketch9<3>"]
    assert [f.Name for f in doc.features if f.suppressed] == ["Sketch9<3>"]


# -- SolidWorks Boundary recipe ---------------------------------------------


class _BoundaryFeature:
    def __init__(self, name, kind, specific=None):
        self.Name = name
        self.GetTypeName2 = kind
        self.GetSpecificFeature2 = specific
        self.GetNextFeature = None

    def GetErrorCode2(self, warning):
        warning.value = False
        return 0


class _BoundaryPoint:
    def __init__(self, doc):
        self.doc = doc
        self.X, self.Y, self.Z = 0.025, -0.05, 0.0775

    def Select4(self, append, data):
        mark = 0 if data is None else data.Mark
        self.doc.select(self, append, mark, 25)
        return True


class _BoundaryVertex:
    def __init__(self, doc, position):
        self.doc = doc
        self.GetPoint = position

    def Select4(self, append, data):
        assert append and data is None
        self.doc.select(self, True, 0, 3)
        return True


class _BoundaryEdge:
    def __init__(self, start, end, derivative):
        from types import SimpleNamespace

        self.GetStartVertex, self.GetEndVertex = start, end
        self.derivative = derivative
        self.GetCurveParams3 = SimpleNamespace(UMinValue=0.0, UMaxValue=1.0)
        self.GetCurve = self

    def Evaluate2(self, parameter, derivatives):
        assert derivatives == 1
        vertex = self.GetStartVertex if parameter == 0.0 else self.GetEndVertex
        return vertex.GetPoint + self.derivative


class _BoundaryDefinition:
    D1CurveInfluence = D2CurveInfluence = 32
    MergeTangentFaces = True
    MergeResult = TrimByD1 = False

    def __init__(self, doc):
        self.doc = doc
        self.D1Curves = (doc.profile, doc.sketch_feature)
        self.D2Curves = (doc.guide,)

    def AccessSelections(self, doc, component):
        assert doc is self.doc and component is None
        doc.calls.append("access")
        return True

    def ReleaseSelectionAccess(self):
        self.doc.calls.append("release")

    def GetCurvesCount(self, direction):
        return (2, 1)[direction]

    def GetGuideTangencyType(self, direction, index):
        assert index < self.GetCurvesCount(direction)
        return 0


class _BoundaryDoc:
    def __init__(self, title="New part", path=""):
        from types import SimpleNamespace

        self.GetTitle, self.GetPathName, self.GetType = title, path, 1
        self.GetNext = None
        self.calls = []
        self.selected = []
        self.points = _BoundaryPoint(self)
        self.sketch = SimpleNamespace(GetSketchPoints2=(self.points,), GetConstrainedStatus=2)
        self.sketch_feature = _BoundaryFeature("tip_point", "3DProfileFeature", self.sketch)
        self.sketch_feature.Select2 = self._select_sketch
        self.ActiveSketch = None
        self.profile = _BoundaryFeature("station", swcom.CURVE_TYPE_NAME)
        tip = _BoundaryVertex(self, (0.025, -0.05, 0.0775))
        near_root = _BoundaryVertex(self, (0.125, -0.05, 0.0775))
        far_root = _BoundaryVertex(self, (-0.125, -0.05, 0.0775))
        self.edge = _BoundaryEdge(near_root, tip, (-0.1, 0.0, 0.0))
        self.guide = _BoundaryFeature("guide", swcom.CURVE_TYPE_NAME, SimpleNamespace(GetSegments=(self.edge,)))
        reverse = _BoundaryEdge(tip, far_root, (-0.15, 0.0, 0.0))
        self.reverse = _BoundaryFeature("reverse", swcom.CURVE_TYPE_NAME, SimpleNamespace(GetSegments=(reverse,)))
        self.features = {"station": self.profile, "guide": self.guide, "reverse": self.reverse}
        self.GetLastFeatureAdded = None
        self.SketchManager = self.FeatureManager = self.SelectionManager = self.Extension = self
        self.refuse = False
        self.wrong_mark = False

    def SetUnits(self, *settings):
        self.calls.append(("units", settings))

    def ClearSelection2(self, all_):
        assert all_
        self.selected.clear()

    def FeatureByName(self, name):
        return self.features.get(name) or next((f for f in self.features.values() if f.Name == name), None)

    def GetFeatureCount(self):
        return len(self.features)

    def EditSketch(self):
        assert self.selected[0][0] is self.sketch_feature
        self.ActiveSketch = self.sketch

    def CreatePoint(self, *pos):
        assert self.ActiveSketch is self.sketch
        assert pos == (self.points.X, self.points.Y, self.points.Z)
        return self.points

    def Insert3DSketch(self, update):
        self.calls.append(("sketch", update))
        if self.ActiveSketch is None:
            self.ActiveSketch = self.sketch
        else:
            self.ActiveSketch = None
            if not update:
                self.features["tip_point"] = self.sketch_feature
                self.GetLastFeatureAdded = self.sketch_feature

    def _select_sketch(self, append, mark):
        self.select(self.sketch_feature, append, mark, 9)
        return True

    def SketchAddConstraints(self, relation):
        self.calls.append(relation)
        assert [row[2] for row in self.selected] == [25, 3]
        self.sketch.GetConstrainedStatus = 3

    def select(self, obj, append, mark, kind):
        if not append:
            self.selected.clear()
        self.selected.append((obj, mark, kind))

    def CreateSelectData(self):
        from types import SimpleNamespace

        return SimpleNamespace(Mark=0)

    def SelectByID2(self, name, kind, x, y, z, append, mark, callout, options):
        self.calls.append(("pick", name, x, y, z, append, mark))
        assert kind == "REFERENCECURVES"
        assert callout is None and options == 0
        self.select(self.features[name], append, mark + self.wrong_mark, 26)
        return True

    def GetSelectedObjectCount2(self, mark):
        assert mark == -1
        return len(self.selected)

    def GetSelectedObjectType3(self, index, mark):
        assert mark == -1
        return self.selected[index - 1][2]

    def GetSelectedObject6(self, index, mark):
        assert mark == -1
        return self.selected[index - 1][0]

    def GetSelectedObjectMark(self, index):
        return self.selected[index - 1][1]

    def SetNetBlendCurveData(self, *args):
        self.calls.append(("curve", args))

    def SetNetBlendDirectionData(self, *args):
        self.calls.append(("direction", args))

    def InsertNetBlend2(self, *args):
        self.calls.append(("InsertNetBlend2", args))
        if not self.refuse:
            count = sum(f.GetTypeName2 == swcom.BOUNDARY_TYPE_NAME for f in self.features.values()) + 1
            feature = _BoundaryFeature(f"Boundary{count}", swcom.BOUNDARY_TYPE_NAME)
            feature.GetDefinition = _BoundaryDefinition(self)
            self.GetLastFeatureAdded = self.features[f"Boundary{count}"] = feature
        return None

    def SaveAs3(self, path, version, options, export, advanced, errors, warnings):
        from pathlib import Path

        self.calls.append("SaveAs3")
        assert (version, options, export, advanced) == (0, 3, None, None)
        errors.value, warnings.value = 0, 4
        Path(path).write_bytes(b"part evidence")
        return True


class _BoundaryApp:
    def __init__(self, template, fresh, foreign):
        self.template = template
        self.fresh = fresh
        self.ActiveDoc = self.GetFirstDocument = foreign

    def GetDocumentTemplate(self, *args):
        assert args == (1, "", 0, 0.0, 0.0)
        return self.template

    def NewDocument(self, template, size, width, height):
        assert (template, size, width, height) == (self.template, 0, 0.0, 0.0)
        self.ActiveDoc = self.fresh
        return self.fresh

    def IsSame(self, left, right):
        return int(left is right)


@pytest.fixture
def boundary_session(tmp_path, monkeypatch):
    from types import SimpleNamespace

    template = tmp_path / "part.prtdot"
    template.touch()
    foreign = _BoundaryDoc(title="Same title")
    doc = _BoundaryDoc(title="Same title")
    app = _BoundaryApp(str(template), doc, foreign)
    session = swcom.Session(app, (34, 0, 0), 123)
    monkeypatch.setattr(swcom, "_null_dispatch", lambda: None)
    monkeypatch.setattr(swcom, "VARIANT", lambda kind, value: SimpleNamespace(value=value))
    monkeypatch.setattr(swcom, "pythoncom", SimpleNamespace(VT_BYREF=0x4000, VT_BOOL=11, VT_I4=3,
                                                         VT_VARIANT=12, IID_IUnknown=object()))
    # These doubles stand in for distinct returned COM wrappers.
    for item in (foreign, doc):
        identity = object()
        item._oleobj_ = SimpleNamespace(QueryInterface=lambda iid, token=identity: token)
    return session, app, doc, foreign


def test_new_boundary_part_guards_identity_with_foreign_part_open(boundary_session):
    sw, app, doc, foreign = boundary_session
    assert sw.new_part() == swcom.DocInfo("Same title", "", 1)
    assert doc.calls == [("units", (0, 1, 0, 6, False))]
    assert not foreign.calls
    app.ActiveDoc = foreign
    with pytest.raises(SolidWorksError, match="no longer active"):
        sw.rebuild(force=True)
    assert not foreign.calls
    app.ActiveDoc = doc
    doc.GetPathName = "foreign-path.sldprt"
    with pytest.raises(SolidWorksError, match="no longer unsaved"):
        sw.insert_sketch_point((25, -50, 77.5), "tip_point")


def test_new_boundary_part_rejects_existing_identity(boundary_session):
    sw, app, _, foreign = boundary_session
    app.fresh = foreign
    with pytest.raises(SolidWorksError, match="did not create a new part"):
        sw.new_part()
    with pytest.raises(SolidWorksError, match="no verified new"):
        sw.rebuild(force=True)
    assert not foreign.calls


def _build_tip(sw):
    point = (25, -50, 77.5)
    assert sw.insert_sketch_point(point, "tip_point") == "tip_point"
    return sw.tie_point_to_guide_end("tip_point", ["guide"], point)


def test_boundary_tip_requires_a_guide_vertex_entity(boundary_session):
    sw, _, doc, _ = boundary_session
    sw.new_part()
    doc.edge.GetEndVertex = _BoundaryVertex(doc, (0.0, 0.0, 0.0))
    with pytest.raises(SolidWorksError, match="No guide end vertex") as exc:
        _build_tip(sw)
    assert exc.value.diagnostics["vertex_pick"] is False
    assert exc.value.diagnostics["passed"] is False
    assert doc.ActiveSketch is None
    assert doc.calls == [
        ("units", (0, 1, 0, 6, False)), ("sketch", False), ("sketch", False), ("sketch", True),
    ]


@pytest.mark.parametrize("outcome", ["success", "refusal", "wrong mark"])
def test_boundary_uses_native_picks_indexed_marks_and_feature_count(boundary_session, outcome):
    sw, _, doc, _ = boundary_session
    sw.new_part()
    tip = _build_tip(sw)
    assert tip == {
        "status_before": 2, "status_after": 3, "method": "relation",
        "vertex_guide": "guide", "vertex_error_mm": 0.0, "point_pick": True, "vertex_pick": True,
        "selected": 2, "second_type": 3, "tip_mm": [25.0, -50.0, 77.5],
        "expected_mm": [25.0, -50.0, 77.5], "error_mm": 0.0, "passed": True,
    }
    tangent = sw.guide_end_tangents(
        [{"first": "guide", "second": "reverse", "gated": True}], tip["tip_mm"],
    )
    assert tangent["guide_ends"]["reverse"]["at_minimum_parameter"]
    assert tangent["guide_ends"]["reverse"]["arrival_unit"] == [1.0, 0.0, 0.0]
    assert tangent["tangent_pairs"][0]["angle_deg"] == 0.0
    assert tangent["tangent_pairs"][0]["passed"] is True
    doc.refuse, doc.wrong_mark = outcome == "refusal", outcome == "wrong mark"
    args = (
        [{"curve": "station"}, {"point": "tip_point"}], [{"curve": "guide"}],
        "tip_boundary", {"station": (25, -50, 77.5)},
    )
    if outcome == "success":
        rec = sw.insert_boundary(*args)
        assert rec["features_added"] == 1
        assert rec["feature"] == {
            "name": "tip_boundary", "type": "NetBlend", "error": 0, "warning": False, "returned": True,
        }
        assert sw.boundary_counts("tip_boundary") == {
            "d1_count": 2, "d1_types": ["FeatureClass", "FeatureClass"], "d1_tangency": [0, 0],
            "d2_count": 1, "d2_types": ["FeatureClass"], "d2_tangency": [0],
            "d1_influence": 32, "d2_influence": 32, "merge_tangent_faces": True,
            "merge_result": False, "trim_by_d1": False,
        }
        assert doc.calls[-2:] == ["access", "release"]
    else:
        message = "would not build the Boundary" if doc.refuse else "read back incomplete"
        with pytest.raises(SolidWorksError, match=message) as exc:
            sw.insert_boundary(*args)
        rec = exc.value.diagnostics
    assert not doc.selected
    assert ("pick", "station", 0.025, -0.05, 0.0775, False, 8193) in doc.calls
    assert ("pick", "guide", 0.0, 0.0, 0.0, True, 8194) in doc.calls
    assert rec["selection"][1]["name"] == "tip_point"
    assert rec["selection"][1]["mark"] == 16385
    assert rec["selection_complete"] is not doc.wrong_mark
    native = [(action, value) for action, value in
              (entry for entry in doc.calls if isinstance(entry, tuple) and len(entry) == 2)
              if action in {"curve", "direction", "InsertNetBlend2"}]
    if doc.wrong_mark:
        assert native == []
    else:
        assert rec["returned_non_null"] is False
        assert rec["features_added"] == int(not doc.refuse)
        assert native == [
            ("curve", (0, 0, 0, 0.0, 1.0, True)),
            ("curve", (0, 1, 0, 0.0, 1.0, True)),
            ("curve", (1, 0, 0, 0.0, 1.0, True)),
            ("direction", (0, 32, 0, False, False)),
            ("direction", (1, 32, 0, False, False)),
            ("InsertNetBlend2", (1, 2, 1, False, 0.0001, True, False, True, True, False,
                                -1, -1, False, -1, False, False, -1, False, -1, False, False)),
        ]


def test_a_second_boundary_goes_in_the_same_part_and_both_read_back(boundary_session):
    """The inner (offset) Boundary is inserted into the part that already holds the outer one."""
    from types import SimpleNamespace

    sw, _, doc, _ = boundary_session
    sw.new_part()
    _build_tip(sw)
    outer = sw.insert_boundary([{"curve": "station"}, {"point": "tip_point"}], [{"curve": "guide"}],
                               "tip_boundary", {"station": (25, -50, 77.5)})
    # the inner bundle's own curves and tip sketch, by their inner_ names
    doc.features["inner_station"] = _BoundaryFeature("inner_station", swcom.CURVE_TYPE_NAME)
    doc.features["inner_guide"] = _BoundaryFeature("inner_guide", swcom.CURVE_TYPE_NAME)
    doc.features["inner_tip_point"] = _BoundaryFeature("inner_tip_point", "3DProfileFeature", doc.sketch)
    doc.calls.clear()
    inner = sw.insert_boundary([{"curve": "inner_station"}, {"point": "inner_tip_point"}],
                               [{"curve": "inner_guide"}], "inner_tip_boundary", {"inner_station": (24, -50, 77.5)})
    assert outer["features_added"] == inner["features_added"] == 1
    assert inner["feature"]["name"] == "inner_tip_boundary" and inner["feature"]["error"] == 0
    assert inner["selection_complete"] is True
    assert [(row["name"], row["expected_name"]) for row in inner["selection"]] == [
        ("inner_station", "inner_station"), ("inner_tip_point", "inner_tip_point"), ("inner_guide", "inner_guide")]
    assert ("pick", "inner_station", 0.024, -0.05, 0.0775, False, 8193) in doc.calls
    assert ("pick", "inner_guide", 0.0, 0.0, 0.0, True, 8194) in doc.calls
    for name in ("tip_boundary", "inner_tip_boundary"):
        assert sw.boundary_counts(name)["merge_result"] is False
    solid = lambda name: SimpleNamespace(Name=name, GetFaceCount=3, GetEdgeCount=4, GetVertexCount=3,  # noqa: E731
                                         Check3=SimpleNamespace(Count=0))
    doc.GetBodies2 = lambda kind, visible: [solid("tip_boundary"), solid("inner_tip_boundary")] if kind == 0 else None
    assert [body["name"] for body in sw.body_census()["solid"]] == ["tip_boundary", "inner_tip_boundary"]


def test_boundary_save_copy_verifies_evidence_and_refuses_overwrite(boundary_session, tmp_path):
    sw, _, doc, _ = boundary_session
    sw.new_part()
    part = tmp_path / "boundary.SLDPRT"
    step = tmp_path / "boundary.STEP"
    saved = sw.save_copy(part)
    exported = sw.export_artifact(step)
    assert saved["SaveAs3"] and exported["ok"]
    assert saved["passed"] and saved["doc_path_unchanged"]
    assert saved["bytes"] == len(b"part evidence")
    assert saved["sha256"] == exported["sha256"]
    assert saved["warnings"] == 4 and saved["errors"] == 0
    assert not doc.GetPathName
    with pytest.raises(SolidWorksError, match="already exists"):
        sw.save_copy(part)
    assert doc.calls.count("SaveAs3") == 2


def test_boundary_census_reads_native_faults_and_whats_wrong(boundary_session):
    from types import SimpleNamespace

    sw, _, doc, _ = boundary_session
    sw.new_part()
    solid = SimpleNamespace(
        Name="tip_boundary", GetFaceCount=2, GetEdgeCount=1, GetVertexCount=1,
        Check3=SimpleNamespace(Count=0),
    )
    doc.GetBodies2 = lambda kind, visible_only: [solid] if (kind, visible_only) == (0, False) else None
    assert sw.body_census() == {
        "solid": [{"name": "tip_boundary", "faces": 2, "edges": 1, "vertices": 1, "faults": 0}],
        "sheet": [],
    }
    doc.GetWhatsWrongCount = 1

    def get_whats_wrong(features, codes, warnings):
        features.value = (doc.profile,)
        codes.value, warnings.value = (47,), (True,)
        return True

    doc.GetWhatsWrong = get_whats_wrong
    assert sw.whats_wrong() == [{"feature": "station", "code": 47, "warning": True}]


@pytest.fixture
def two_running_sessions(monkeypatch):
    from types import SimpleNamespace

    class ComError(Exception):
        pass

    class Moniker:
        def __init__(self, pid):
            self.pid = pid

        def GetDisplayName(self, context, left):
            return f"SolidWorks_PID_{self.pid}"

    class Rot:
        def __init__(self):
            self.monikers = [Moniker(100), Moniker(200)]
            self.bound = []
            self.inaccessible = set()

        def EnumRunning(self):
            return self.monikers

        def GetObject(self, moniker):
            self.bound.append(moniker.pid)
            if moniker.pid in self.inaccessible:
                raise ComError("Access denied")
            return SimpleNamespace(RevisionNumber="34.1.1", ActiveDoc=object())

    rot = Rot()
    monkeypatch.setattr(swcom, "is_available", lambda: True)
    monkeypatch.setattr(swcom, "pythoncom", SimpleNamespace(
        com_error=ComError, GetRunningObjectTable=lambda: rot, CreateBindCtx=lambda _: None,
    ))
    monkeypatch.setattr(swcom, "_dispatch", lambda app: app)
    return rot


def test_connect_exact_pid_binds_only_target(two_running_sessions):
    assert swcom.connect(pid=200).pid == 200
    assert two_running_sessions.bound == [200]


def test_connect_exact_pid_fails_without_fallback(two_running_sessions):
    two_running_sessions.inaccessible.add(200)
    with pytest.raises(swcom.NotRunning, match="PID 200.*Access denied"):
        swcom.connect(pid=200)
    assert two_running_sessions.bound == [200]
    with pytest.raises(swcom.NotRunning, match="ROT entry matches PID 999"):
        swcom.connect(pid=999)
    assert two_running_sessions.bound == [200]


def test_connect_boundary_default_refuses_ambiguity_without_binding(two_running_sessions):
    with pytest.raises(swcom.SolidWorksError, match="PIDs 100, 200.*--pid"):
        swcom.connect(require_single=True)
    assert not two_running_sessions.bound
    # The prior API still selects a reachable session when callers ask it to.
    assert swcom.connect().pid == 100
    assert two_running_sessions.bound == [100, 200]
    two_running_sessions.bound.clear()
    two_running_sessions.monikers.pop()
    assert swcom.connect(require_single=True).pid == 100
    assert two_running_sessions.bound == [100]
