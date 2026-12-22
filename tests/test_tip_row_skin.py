"""Inner bodies of a wing given as outer sections: the file's refusals, the true offset, its end, added stations."""

import copy
import json
import math
from hashlib import sha256
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
optimize = pytest.importorskip("scipy.optimize")

from airfoil_converter.tip import inner, offset, outer_file, row_skin

FRACTIONS = (0.01, 0.02, 0.05, 0.10, 0.20, 0.30, 0.45, 0.60, 0.75, 0.90, 0.95)
# SolidWorks axes as S3F has them: starboard -x, up +y, aft -z.
OUTBOARD, UP, AFT = np.array([-1.0, 0, 0]), np.array([0, 1.0, 0]), np.array([0, 0, -1.0])
HALF = 80                                          # points from the nose to a trailing edge
X = 0.5 * (1 - np.cos(np.pi * np.arange(HALF + 1) / HALF))


def thickness(x):
    """NACA 0012's half thickness, closed at the tail."""
    return 0.6 * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)


def loop(chord, strip=0.0, camber=0.0, thick=1.0):
    """(aft, up) of a section, upper trailing edge to nose to lower trailing edge; strip in mm."""
    sides = []
    for sign in (1, -1):
        y = sign * (thick * chord * thickness(X) + 0.5 * strip * X) + chord * camber * 4 * X * (1 - X)
        y[-1] = sign * 0.5 * strip
        sides.append(np.column_stack([chord * X, y]))
    return np.vstack([sides[0][::-1], sides[1][1:]])


def place(outline, nose, lean=0.0):
    """The outline on a plane through nose, its up axis leaning inboard by lean (rad): 0 stands on the wing."""
    up = math.cos(lean) * UP - math.sin(lean) * OUTBOARD
    return np.asarray(nose, float) + outline[:, :1] * AFT + outline[:, 1:] * up


def document(sections, kinds=None, tip=None):
    kinds = kinds or ["wing"] * len(sections)
    return {
        "format": "wing-outer-sections", "version": 1, "units": "mm", "name": "Test",
        "source": {"generator": "test", "files": {}},
        "axes": {"outboard": OUTBOARD.tolist(), "up": UP.tolist(), "aft": AFT.tolist()},
        "nose_index": HALF,
        "sections": [{"name": f"s{n:02d}", "kind": kind, "points": np.asarray(points).tolist()}
                     for n, (kind, points) in enumerate(zip(kinds, sections))],
        "tip_point": tip,
    }


def read(document):
    return outer_file.parse_outer_sections(json.dumps(document).encode())


def wing_of(sections, kinds=None):
    return row_skin.OuterWing(read(document(sections, kinds)))


def wing_of_document(document):
    return row_skin.OuterWing(read(document))


def straight(spans, chord=lambda s: 100.0, sweep=0.0, **shape):
    """Sections square to the span at each of spans; every shape value may be a function of the span."""
    at = lambda value, s: value(s) if callable(value) else value  # noqa: E731
    return [place(loop(chord(s), **{k: at(v, s) for k, v in shape.items()}), s * OUTBOARD + sweep * s * AFT)
            for s in spans]


def flat_distance(points2, outline, strip=False):
    """Distance in the plane from each point to the natural cubic through an outline."""
    from scipy.spatial import cKDTree

    dense = inner._dense(np.column_stack([outline, np.zeros(len(outline))]), 400)[:, :2]
    if strip:
        dense = np.vstack([dense, np.linspace(outline[0], outline[-1], 400)])
    return cKDTree(dense).query(points2)[0]


# ---------------------------------------------------------------- the file
GOOD = document(straight((0.0, 10.0, 20.0)), ["wing", "winglet", "cap"], tip=[-25.0, 0.0, -50.0])


def test_the_file_is_read_as_written():
    outer = read(GOOD)
    assert (outer.name, outer.names, outer.kinds) == ("Test", ("s00", "s01", "s02"), ("wing", "winglet", "cap"))
    assert np.array_equal(outer.points, [s["points"] for s in GOOD["sections"]])          # to the last digit
    assert np.array_equal(outer.tip_point, [-25.0, 0.0, -50.0]) and np.array_equal(outer.aft, AFT)
    for plane, points in zip(outer.planes, outer.points):
        assert np.array_equal(plane.origin, points[HALF])
        assert np.allclose([plane.a, plane.b, plane.n], [AFT, UP, -OUTBOARD], atol=1e-12)
    assert read({**GOOD, "tip_point": None}).tip_point is None


def change(path, value):
    def apply(document):
        for key in path[:-1]:
            document = document[key]
        document[path[-1]] = value
    return apply


def shift(n, by):
    def apply(document):
        document["sections"][n]["points"] = (np.array(document["sections"][n]["points"]) + by).tolist()
    return apply


def swap_points(n):
    return lambda document: document["sections"][n]["points"].reverse()


def roll(n, by):
    def apply(document):
        section = document["sections"][n]
        section["points"] = np.roll(section["points"], by, axis=0).tolist()
    return apply


def swap_two(n, i):
    def apply(document):
        points = document["sections"][n]["points"]
        points[i], points[i + 1] = points[i + 1], points[i]
    return apply


def figure_eight(document, n=1):
    """Upper and lower change places over the aft 25 points of a section."""
    points = np.array(document["sections"][n]["points"])
    upper, lower = np.arange(25), len(points) - 1 - np.arange(25)
    up = points[:, 1].copy()
    points[upper, 1], points[lower, 1] = up[lower], up[upper]
    document["sections"][n]["points"] = points.tolist()


def flip_up_and_aft(document):
    for key in ("up", "aft"):
        document["axes"][key] = [-v for v in document["axes"][key]]


def lean_back(document):
    """Turn the last section about an upright line through its middle until it cuts the one before."""
    points = np.array(document["sections"][2]["points"])
    middle, turn = points.mean(axis=0), math.radians(15)
    aft = (points - middle) @ AFT
    document["sections"][2]["points"] = (
        points + aft[:, None] * ((math.cos(turn) - 1) * AFT + math.sin(turn) * OUTBOARD)).tolist()


@pytest.mark.parametrize("spoil, message", [
    (change(["format"], "other"), "Not a wing-outer-sections file"),
    (change(["version"], 2), "version 2 is unknown"),
    (change(["version"], True), "version True is unknown"),
    (change(["units"], "in"), "units must be mm"),
    (change(["name"], ""), "no name"),
    (change(["source"], None), "source"),
    (change(["axes", "aft"], [0, 0.6, 0.8]), "axes aft is not a unit vector along"),
    (change(["axes", "outboard"], [1, 0, 0]), "starboard half"),
    (change(["nose_index"], 0), "nose_index 0"),
    (change(["sections"], GOOD["sections"][:1]), "at least two sections"),
    (change(["sections", 1, "name"], "s00"), "Two sections are named s00"),
    (change(["sections", 1, "kind"], "fin"), "s01 is of unknown kind 'fin'"),
    (change(["sections", 0, "kind"], "winglet"), "s00, must be of kind wing"),
    (change(["sections", 2, "kind"], "wing"), r"s02 \(wing\) comes after a winglet"),
    (change(["sections", 1, "points", 7, 2], math.nan), "s01 holds a number that is not finite"),
    (change(["sections", 2, "points", 7, 2], math.inf), "s02 holds a number that is not finite"),
    (change(["sections", 1, "points", 7, 2], "3.5"), "s01 holds something other"),
    (change(["sections", 1, "points", 7], [0.0, 1.0]), "s01 holds something other"),
    (change(["sections", 1, "points"], GOOD["sections"][1]["points"][1:]), "s01 has 160 points where s00 has 161"),
    (change(["sections", 1, "points", 8], GOOD["sections"][1]["points"][7]), "s01 repeats its point 7"),
    (change(["sections", 1, "points", 7, 0], -10.00001), "s01 is not planar"),
    (change(["sections", 2, "points"], GOOD["sections"][1]["points"]), "s02 repeats s01"),
    (shift(1, 12.0 * OUTBOARD), "s02 repeats s01 or does not stand outboard of it"),
    (shift(0, 0.001 * OUTBOARD), "s00, stands up to 0.001 mm off the centre plane"),
    (swap_points(0), "s00 does not run from its upper trailing edge"),
    (swap_points(1), "s01 repeats s00 or does not stand outboard"),
    (lean_back, "Sections s01 and s02 cross"),
    (change(["nose_index"], HALF - 10), "In section s00, point 70 \\(nose_index\\) is not the most forward point: "
                                        "point 80"),
    (change(["nose_index"], HALF + 25), "In section s00, point 105 \\(nose_index\\) is not the most forward"),
    (swap_two(1, 30), "s01 does not run from its upper trailing edge to the nose to the lower one: point 30 turns "
                      "back"),
    (figure_eight, "Section s01 crosses itself"),
    (flip_up_and_aft, "The axes do not match the sections: aft points forward along s00"),
    (change(["tip_point"], [-5.0, 0.0, -50.0]), "tip_point does not lie beyond the last section, s02"),
    (change(["tip_point"], [-20.0, 0.0, -50.0]), "tip_point does not lie beyond the last section, s02"),
    (change(["tip_point"], [1.0, 2.0]), "tip_point must be one point"),
    (change(["tip_point"], [1.0, 2.0, math.nan]), "tip_point holds a number that is not finite"),
])
def test_a_bad_file_is_refused_naming_the_section(spoil, message):
    bad = copy.deepcopy(GOOD)
    spoil(bad)
    with pytest.raises(outer_file.OuterFileError, match=message):
        read(bad)


@pytest.mark.parametrize("by, message", [
    (5, "point 80 .* point 85"), (-8, "point 80 .* point 72"),
    (1, "point .* of the chord from its place on s00"), (-1, "point .* of the chord from its place on s00"),
])
def test_points_moved_round_a_blunt_section_are_refused(by, message):
    bad = document(straight((0.0, 10.0, 20.0), strip=1.0))
    roll(1, by)(bad)
    with pytest.raises(outer_file.OuterFileError, match="In section s01, " + message):
        read(bad)


@pytest.mark.parametrize("sections, point, start, limit, message", [
    ((0, 1, 2), 79, 80, 0.001, "point 80 .nose_index. is not the most forward point: point 79"),
    ((0, 1, 2), 81, 80, 0.001, "point 80 .nose_index. is not the most forward point: point 81"),
    ((0, 1, 2), 60, 61, 0.001, "point 60 turns back along the chord"),
    ((0, 1, 2), 100, 99, 0.001, "point 100 turns back along the chord"),
    ((1,), 40, 40, 0.005, "In section s01, point 40 stands 0.0051 of the chord from its place on s00"),
    ((1,), 120, 120, 0.005, "In section s01, point 120 stands 0.0051 of the chord from its place on s00"),
])
def test_a_point_may_stand_a_little_out_of_place_along_the_chord(sections, point, start, limit, message):
    # as far as Wing Builder's exporter lets it: ahead of the nose, behind the point before it, or off its place
    def moved(by):
        document_ = document(straight((0.0, 10.0, 20.0), chord=lambda s: 100.0))
        for n in sections:
            points = document_["sections"][n]["points"]
            points[point][2] = points[start][2] + 100.0 * by                   # forward is +z
        return document_

    assert len(read(moved(limit - 0.0001)).points) == 3
    with pytest.raises(outer_file.OuterFileError, match=message):
        read(moved(limit + 0.0001))


def test_an_airfoil_may_change_along_the_span_but_not_turn_by_a_point(monkeypatch):
    # S1221 and USA 35B at Wing Builder's 481 places: point for point they stand up to 0.0038 of the chord apart
    monkeypatch.setitem(globals(), "HALF", 240)
    with np.load(Path(__file__).with_name("s1221-usa35b-profiles.npz")) as data:
        root, tip = data["s1221"], data["usa35b"]
    blend = document([place(100.0 * ((1 - f) * root + f * tip), 300.0 * f * OUTBOARD) for f in np.linspace(0, 1, 7)])
    outer = read(blend)
    along = np.array([p.to_2d(loop_)[:, 0] for p, loop_ in zip(outer.planes, outer.points)])
    along /= 0.5 * (along[:, :1] + along[:, -1:])
    assert 0.0037 < np.abs(along[-1] - along[0]).max() < 0.0039
    for n in (1, 6):
        for by in (1, -1):
            turned = copy.deepcopy(blend)
            roll(n, by)(turned)
            with pytest.raises(outer_file.OuterFileError, match=f"In section s0{n}, point .* from its place on s00"):
                read(turned)


@pytest.mark.parametrize("strip", [0.0, 0.004])
def test_the_skins_may_overlap_by_a_hair(strip):
    # as resampling a sharp trailing edge can leave them; Wing Builder's exporter allows the same 0.005 mm
    def overlapped(depth):
        document_ = document(straight((0.0, 10.0, 20.0), strip=strip))
        points = document_["sections"][1]["points"]
        for k in range(1, 6):
            points[k][1] = points[2 * HALF - k][1] - depth                     # the upper skin, just under the lower
        return document_

    assert len(read(overlapped(0.0045)).points) == 3
    with pytest.raises(outer_file.OuterFileError, match="s01 crosses itself .* by more than 0.005 mm"):
        read(overlapped(0.0055))


def test_a_skin_that_loops_over_itself_is_refused_at_any_size(monkeypatch):
    monkeypatch.setitem(globals(), "HALF", 240)
    with np.load(Path(__file__).with_name("s1221-usa35b-profiles.npz")) as data:
        sections = [place(150.0 * data["usa35b"], s * OUTBOARD) for s in (0.0, 10.0)]
    assert len(read(document(sections)).points) == 2
    sections[1][479] += 0.0009 * (0.5 * (sections[1][0] + sections[1][-1]) - sections[1][240])
    with pytest.raises(outer_file.OuterFileError, match="s01 crosses itself .between points 478 and 480"):
        read(document(sections))


def test_the_example_shared_with_wing_builder_reads():
    data = Path(__file__).with_name("fixtures").joinpath("wing-outer-sections-example.json").read_bytes()
    # the same bytes as Wing Builder's tests/fixtures: change both or neither
    assert sha256(data).hexdigest() == "7493be6b049c9b8ee983f7beea12194e4fcbbb9fedb3a20813f5f3e8b682ac12"
    outer = outer_file.parse_outer_sections(data)
    assert set(outer.kinds) == {"wing", "winglet", "cap"} and outer.tip_point is not None


def test_sections_whose_planes_meet_outside_them_do_not_cross():
    good = copy.deepcopy({**GOOD, "tip_point": None})
    shift(2, 40.0 * OUTBOARD)(good)
    lean_back(good)                                 # the same turn as the crossing case, clear of the section before
    assert len(read(good).planes) == 3


# ---------------------------------------------------------------- known offsets
def test_the_distance_finds_the_nearer_of_two_feet_round_a_creased_nose():
    # four sections of Wing B's winglet: round its creased nose at 0.8 mm the cloud's seeds all fell on the upper
    # skin while the foot was ten rows away on the lower one, and the wall read up to 0.0095 mm thick
    from types import SimpleNamespace

    data = np.load(Path(__file__).with_name("wing-b-winglet-s013-s016.npz"))
    nose, names = int(data["nose_index"]), [str(n) for n in data["names"]]
    planes = tuple(outer_file._plane(n, p, nose, None) for n, p in zip(names, data["points"]))
    wing = row_skin.OuterWing(SimpleNamespace(planes=planes, points=data["points"], nose_index=nose,
                                              aft=data["aft"], names=names))
    points = wing.station(1, 0.8)["points"]
    measured = wing.skin.distance(points)
    # every point of a trimmed offset is 0.8 mm from the skin
    assert np.abs(measured["distance"] - 0.8).max() < 1e-6
    # and against a search of the skin round each foot that does not start from the cloud
    surface = wing.patch.surface
    off = np.flatnonzero(np.abs(offset.OuterSkin.distance(wing.skin, points)["distance"] - 0.8) > 1e-6)
    assert len(off) > 20
    bounds = ((0.0, surface.M - 1.0), (-0.5, surface.K - 1.0))
    rows = np.arange(0.0, surface.M, 0.25)
    for n in off[::4]:
        sigma = measured["params"][n, 1] + np.linspace(-0.3, 0.3, 61)
        grid = np.array([surface.sample(s, rows) for s in sigma])
        k, i = np.unravel_index(np.linalg.norm(grid - points[n], axis=2).argmin(), grid.shape[:2])
        found = offset._station_foot(wing.skin._wing_eval, points[n:n + 1], rows[i:i + 1], sigma[k:k + 1], bounds)[2]
        assert abs(found[0] - abs(measured["distance"][n])) < 1e-9


def nearest(wing, point, rows, sigmas):
    """The distance from a point to a stretch of the skin, by closing in on the nearest of a grid."""
    surface = wing.patch.surface
    for _ in range(8):
        grid = np.array([surface.sample(s, rows) for s in sigmas])
        gap = np.linalg.norm(grid - point, axis=2)
        k, i = np.unravel_index(gap.argmin(), gap.shape)
        rows, sigmas = (np.linspace(x[max(n - 1, 0)], x[min(n + 1, len(x) - 1)], 41)
                        for x, n in ((rows, i), (sigmas, k)))
    return gap.min()


def test_the_distance_finds_the_nearer_side_of_a_kink_along_the_span(monkeypatch):
    # past 40 mm the wing climbs at 60 degrees: seen from inside, its lower skin is a valley with a foot on each side
    spans = (0.0, 20.0, 39.75, 40.0, 40.25, 60.0, 80.0)
    wing = wing_of([place(loop(100.0), s * OUTBOARD + 1.7 * max(0.0, s - 40.0) * UP) for s in spans])
    point = np.array([-39.568, -4.040, -57.404])
    true = min(nearest(wing, point, np.arange(110.0, 131.0), np.linspace(*ends, 101))
               for ends in ((1.8, 2.0), (2.0, 3.0), (3.0, 4.0), (4.0, 4.2)))
    assert abs(wing.skin.distance(point)["distance"][0] - true) < 1e-6
    monkeypatch.setattr(row_skin.RowSkin, "SPAN_SAMPLES", 0)
    assert wing.skin.distance(point)["distance"][0] > true + 0.04


def test_the_distance_finds_a_blunt_strip_nearer_than_the_skins(monkeypatch):
    # the strip's cloud stands wider apart than the skins', whose nearest sample can win though the strip is nearer
    half = 240
    monkeypatch.setitem(globals(), "HALF", half)
    monkeypatch.setitem(globals(), "X", 0.5 * (1 - np.cos(np.pi * np.arange(half + 1) / half)))
    wing = wing_of(straight((0.0, 30.0, 70.0, 100.0), strip=3.0, sweep=0.6))
    point = np.array([-35.45096, -1.25225, -121.00537])
    true = (0.6 * 35.45096 + 100.0 - 121.00537) / math.hypot(1.0, 0.6)          # to the flat, swept strip
    assert abs(wing.skin.distance(point)["distance"][0] - true) < 1e-6
    monkeypatch.setattr(row_skin.RowSkin, "STRIP_REACH_MM", -1e9)
    assert wing.skin.distance(point)["distance"][0] > true + 0.04


def test_a_constant_section_is_offset_as_in_2d_at_any_plane():
    wing = wing_of(straight((0.0, 30.0, 70.0, 100.0)))
    body = wing.offset(1.5)
    assert len(body.sections) == 3 and body.resumes_at is None
    assert not body.ran_out and abs(body.end_plane.origin @ OUTBOARD - 98.5) < 1e-4      # d short of the flat end
    for section in (body.sections[0], wing.section(wing.plane_at(1.3), 1.5), wing.section(body.end_plane, 1.5)):
        assert np.abs(flat_distance(section["outline"], loop(100.0)) - 1.5).max() < 1e-5
        assert not section["blunt"] and np.array_equal(section["points"][0], section["points"][-1])


def test_a_nose_about_as_round_as_the_offset_is_still_traced():
    # its offset folds back by less than one sample there; the whole section used to be dropped for it
    wing = wing_of(straight((0.0, 100.0)))
    for d in np.arange(1.50, 1.70, 0.01):
        section = wing.section(wing.planes[0], d, 0)
        assert np.abs(wing.skin.wall(section["points"]) - d).max() < 1e-4


def profiled(name, chords, span=300.0, opened=0.0):
    """A wing of one of the airfoils in odd-profiles.npz, sampled as Wing Builder does, its chord even from root to tip;
    opened lifts the upper skin off the lower at the trailing edge by that fraction of the chord. Needs HALF 240."""
    with np.load(Path(__file__).with_name("odd-profiles.npz")) as data:
        profile = data[name].copy()
    lift = np.where(np.arange(len(profile)) <= HALF, 0.5, -0.5) * opened
    profile[:, 1] += lift * np.clip(profile[:, 0] / profile[0, 0], 0.0, 1.0)
    where = np.linspace(0.0, 1.0, len(chords))
    return wing_of([place(c * profile, span * f * OUTBOARD + 0.2 * span * f * AFT) for c, f in zip(chords, where)])


def test_an_offset_that_folds_back_between_two_samples_is_still_trimmed(monkeypatch):
    # NACA 63-210 at 120 mm chord: a little aft of the nose the lower skin curves just tighter than 1.5 mm, and its
    # offset folds back 0.001 mm deep between two samples, away from where the skins' offsets meet
    monkeypatch.setitem(globals(), "HALF", 240)
    wing = profiled("n63210", np.linspace(150.0, 90.0, 7))
    section = wing.station(3, 1.5)
    assert [(c["where"], c["side"]) for c in section["corners"] if c["side"] == "lower"] == [("nose", "lower")]
    assert np.abs(wing.skin.wall(section["points"]) - 1.5).max() < 1e-5
    # left folded it is not passed as sound
    with pytest.raises(offset.OffsetRefusal, match="does not close"):
        offset.inner_section(wing.patch, wing.planes[3], 1.5, 3.0, wing.skin, samples=wing.samples, refold=0)


def test_a_fold_is_sampled_closely_enough(monkeypatch):
    # this fold needs more than five samples between two points of the offset
    monkeypatch.setitem(globals(), "HALF", 240)
    wing = profiled("n63215b", np.linspace(150.0, 90.0, 7))
    assert np.abs(wing.skin.wall(wing.station(0, 0.995)["points"]) - 0.995).max() < 1e-5
    monkeypatch.setattr(offset, "FOLD_SAMPLES", 5)
    with pytest.raises(offset.OffsetRefusal, match="could not be trimmed"):
        wing.station(0, 0.995)


def test_nothing_outside_crossed_skins_counts_as_inside(monkeypatch):
    # NACA 63-210's skins cross by a hair near the sharp trailing edge: under it the nearest skin is the upper one
    monkeypatch.setitem(globals(), "HALF", 240)
    crossed, opened = (profiled("n63210", (75.0, 60.0, 45.0, 30.0, 15.0), 150.0, gap) for gap in (0.0, 4e-4))
    assert crossed.skin.crossed and not opened.skin.crossed
    edge = crossed.outer.points[1][0]
    around = edge + 3.0 * np.array([math.cos(a) * AFT + math.sin(a) * UP for a in np.linspace(-1.6, 1.6, 15)])
    assert crossed.skin.wall(around).max() < -2.9
    assert abs(crossed.deepest(3) - opened.deepest(3)) < 0.01
    bodies = [wing.offset(1.5) for wing in (crossed, opened)]
    assert all(body.ran_out for body in bodies) and abs(bodies[0].end - bodies[1].end) < 0.01


def test_a_point_off_a_sharp_edge_is_outside():
    wing = wing_of(straight((0.0, 30.0, 70.0, 100.0)))
    around = np.array([30.0 * OUTBOARD + (100.0 + 2.0 * math.cos(a)) * AFT + 2.0 * math.sin(a) * UP
                       for a in np.linspace(-1.5, 1.5, 31)])
    assert np.abs(wing.skin.wall(around) + 2.0).max() < 0.01


def test_an_edge_the_span_takes_past_shut_between_stations_counts_as_crossed():
    # the edge shuts at the fifth station and stays shut; the spanwise cubic takes it past shut just before
    gaps = [2.0, 1.5, 1.0, 0.5, 0.0, 0.0, 0.0]
    wing = wing_of(straight(np.linspace(0.0, 300.0, 7), chord=lambda s: 150.0 - 0.45 * s, sweep=0.2, camber=0.03,
                            thick=0.5, strip=lambda s: gaps[round(s / 50.0)]))
    assert not any(outer_file._crossing(plane.to_2d(loop)) for plane, loop in zip(wing.planes, wing.outer.points))
    assert wing.skin.crossed
    plane = wing.plane_at(4.4)
    height = np.ptp(plane.to_2d(wing.skin.wing.surface.points_at(np.array([4.4]))[0])[:, 1])
    assert wing.deepest(4.4) <= 0.5 * height          # it read 3.91 mm in a section 3.59 mm thick


@pytest.mark.parametrize("flip", [False, True])
def test_an_edge_past_shut_only_near_one_station_counts_as_crossed(flip):
    # open a little again at the sixth station: past shut over less than half the gap, on the side of the shut one
    gaps = [2.0, 1.5, 1.0, 0.5, 0.0, 0.1, 0.2][::-1 if flip else 1]
    wing = wing_of(straight(np.linspace(0.0, 300.0, 7), chord=lambda s: 150.0, camber=0.03, thick=0.5,
                            strip=lambda s: gaps[round(s / 50.0)]))
    crossed = [at for at in np.linspace(0.05, 5.95, 119) if outer_file._crossing(
        wing.plane_at(at).to_2d(wing.skin.wing.surface.points_at(np.array([at]))[0]))]
    assert crossed and (min(crossed) > 1.5 if flip else max(crossed) < 4.5)
    assert wing.skin.crossed


def test_an_edge_past_shut_up_a_winglet_is_seen_in_its_own_frame():
    # the edge shuts on the upright part, which the root's plane sees end on
    sections, kinds = bent(6)
    nose, gaps = sections[-3][HALF], (1.0, 0.5, 0.0, 0.0, 0.0)
    sections = [*straight((0.0, 20.0, 40.0), chord=lambda s: 60.0, strip=1.5),
                *(place(loop(60.0, strip=1.5), points[HALF], turn)
                  for points, turn in zip(sections[3:9], np.linspace(0.0, math.pi / 2, 7)[1:])),
                *(place(loop(60.0, strip=gap), nose + 15.0 * (n + 1) * UP, math.pi / 2) for n, gap in enumerate(gaps))]
    wing = wing_of(sections, ["wing"] * 3 + ["winglet"] * 11)
    assert not any(outer_file._crossing(plane.to_2d(loop)) for plane, loop in zip(wing.planes, wing.outer.points))
    assert wing.skin.crossed


def test_a_section_leaning_past_upright_is_read_in_its_own_frame():
    # a winglet curling inboard past upright, its skins crossed by a hair at the edge
    leans = np.radians(np.linspace(0.0, 120.0, 7))
    wing = wing_of([place(loop(100.0, strip=-0.004), 100.0 * (math.sin(a) * OUTBOARD + (1 - math.cos(a)) * UP), a)
                    for a in leans])
    assert wing.skin.crossed
    rows = wing.skin.wing.surface.points_at(np.linspace(0.25, 5.75, 23))
    chord = np.arange(5, HALF - 10, 5)
    middles = 0.5 * (rows[:, chord] + rows[:, 2 * HALF - chord]).reshape(-1, 3)
    assert wing.skin.wall(middles).min() > 0.1


def test_a_point_off_a_twisted_blunt_edge_is_outside():
    # twisted 60 degrees by the tip: off the corners of its edge, the root's chord is no guide to which side is in
    def turned(outline, degrees):
        r = math.radians(degrees)
        return outline @ np.array([[math.cos(r), -math.sin(r)], [math.sin(r), math.cos(r)]])

    spans = (0.0, 30.0, 70.0, 100.0)
    wing = wing_of([place(turned(loop(100.0, strip=2.0), 0.6 * s), s * OUTBOARD) for s in spans])
    away = np.radians(np.linspace(0.0, 90.0, 19))
    for s in spans:
        outline, r = turned(loop(100.0, strip=2.0), 0.6 * s), math.radians(0.6 * s)
        for corner, side in ((outline[0], 1), (outline[-1], -1)):
            off = corner + 2.0 * turned(np.column_stack([np.cos(away), side * np.sin(away)]), 0.6 * s)
            assert wing.skin.wall(s * OUTBOARD + off[:, :1] * AFT + off[:, 1:] * UP).max() < -1.3


def test_the_deepest_that_works_is_found_by_halving(cone, monkeypatch):
    tried = []

    def station(self, k, d):
        tried.append(d)
        if d > 3.215:
            raise offset.OffsetRefusal("does not close")
        return {"lumps": 0}

    monkeypatch.setattr(row_skin.OuterWing, "station", station)
    assert cone._deepest_body() == 3.21 and len(tried) <= 11


def test_a_part_left_out_behind_a_waist_is_noted(monkeypatch):
    # S9104 with a thick trailing edge: 0.33 mm thin ahead of an edge 4 mm thick, which holds a lump of its own
    monkeypatch.setitem(globals(), "HALF", 240)
    wing = profiled("s9104BTE", (133.0, 130.0, 127.0), 40.0)
    body = wing.offset(0.8)
    assert len(body.notes) == len(body.sections) == 2
    assert body.notes[1].startswith("At s01 an offset of 0.8 mm falls into separate parts")
    assert wing.offset(1.5).notes == ()


def test_two_sections_are_wing_enough():
    wing = wing_of(straight((0.0, 100.0)))
    body = wing.offset(1.5)
    sections, _, wall = wing.written(body, wing.plane_at(0.9), FRACTIONS)
    assert [s["start"] for s in sections] == [0, 0.9] and max(abs(v) for v in wall.values()) <= 0.005


def test_a_plane_finds_its_own_place_along_the_wing():
    wing = wing_of(straight((0.0, 30.0, 70.0, 100.0), sweep=0.4))
    plane = wing.plane_at(1.25)
    assert np.allclose(plane.origin, 40.0 * OUTBOARD + 16.0 * AFT, atol=1e-12)
    assert abs(wing.position_of(plane) - 1.25) < 1e-12
    assert np.allclose(wing.section(plane, 1.5)["points"], wing.section(plane, 1.5, 1.25)["points"], atol=1e-9)


APEX = 400.0                                       # where the tapered wing's chord would reach nothing


def cone_chord(s):
    return 100.0 * (1 - s / APEX)


@pytest.fixture(scope="module")
def cone():
    """Straight taper toward a point: every section is the root's, scaled about that point."""
    return wing_of(straight((0.0, 60.0, 120.0, 180.0, 240.0, 300.0, 340.0, 370.0), chord=cone_chord))


def cone_distance(points):
    """Distance to the exact cone, from its formula alone: the least over the span of the distance to a section,
    each section refined on its own."""
    out = []
    for p in points:
        s0, x0, y0 = p @ OUTBOARD, p @ AFT, abs(p @ UP)

        def gap(v):
            c, x = cone_chord(v[0]), min(max(v[1], 0.0), 1.0) ** 2        # the square keeps the nose smooth
            return (v[0] - s0) ** 2 + (c * x - x0) ** 2 + (c * thickness(x) - y0) ** 2

        starts = [x0 / cone_chord(s0) + dx for dx in (-0.05, 0.0, 0.05)]
        least = min(optimize.minimize(gap, [s0, math.sqrt(min(max(x, 1e-6), 1.0))], method="Nelder-Mead",
                                      options={"xatol": 1e-9, "fatol": 1e-14, "maxiter": 2000}).fun for x in starts)
        out.append(math.sqrt(least))
    return np.array(out)


def test_a_tapered_wing_holds_the_3d_distance_to_the_exact_cone(cone):
    section = cone.section(cone.plane_at(2.5), 1.5)
    assert np.abs(cone_distance(section["points"][::9]) - 1.5).max() < 2e-4     # 81 points to a skin leave 1e-4
    assert flat_distance(section["outline"], loop(cone_chord(150.0))).max() > 1.5 + 5e-5     # more than a flat offset


def test_the_offset_runs_out_where_the_cone_gets_too_thin(cone):
    # the deepest point of a section scales with its chord, so the offset ends at the chord d / d0 of the root's
    deepest = cone.deepest(0)
    middle = [np.array([x, 0.0, 0.0]) @ np.array([AFT, UP, OUTBOARD]) for x in np.linspace(25, 36, 23)]
    assert abs(deepest - cone_distance(middle).max()) < 2e-3
    for d in (1.0, 1.6, 2.5):
        body = cone.offset(d)
        assert body.ran_out and body.resumes_at is None
        span = body.end_plane.origin @ OUTBOARD
        assert abs(span - APEX * (1 - d / deepest)) < 0.02
        assert len(body.sections) == math.floor(body.end) + 1
        assert cone.section(cone.plane_at(body.end - 1e-3), d) is not None
        assert cone.section(cone.plane_at(body.end + 1e-3), d) is None


def test_a_depth_that_leaves_nothing_names_the_deepest_that_works(cone):
    with pytest.raises(offset.OffsetRefusal, match="8 mm leaves no section at s00") as refusal:
        cone.offset(8.0)
    deepest = float(str(refusal.value).split("section there is ")[1].split(" mm")[0])
    assert cone.offset(deepest).end > 0
    with pytest.raises(offset.OffsetRefusal, match="no section at s00"):
        cone.offset(deepest + 0.02)
    with pytest.raises(offset.OffsetRefusal, match="above 0 mm"):
        cone.offset(math.nan)


def test_a_failed_section_ends_the_body_only_where_no_wing_follows(cone, monkeypatch):
    real, at = row_skin.OuterWing.station, {"k": 2}

    def station(self, k, d):
        if k == at["k"]:
            raise offset.OffsetRefusal("does not close")
        return real(self, k, d)

    monkeypatch.setattr(row_skin.OuterWing, "station", station)
    with pytest.raises(offset.OffsetRefusal, match="No inner section at s02 .* does not close"):
        cone.offset(2.5)
    at["k"] = 3                                     # the last station before 2.5 mm runs out, at 232 mm
    body = cone.offset(2.5)
    assert len(body.sections) == 3 and 3 < body.end < 4


@pytest.mark.parametrize("stations, message", [
    ((0,), "No inner section at s00 with an offset of 2.5 mm: does not close"),
    (range(8), "An offset of 2.5 mm is refused at s00, in the centre plane: does not close"),
])
def test_a_refusal_under_a_depth_that_builds_carries_it(cone, monkeypatch, stations, message):
    # refusals can come in a window under depths that build; the deepest that works, found by halving, is under it
    real = row_skin.OuterWing.station

    def station(self, k, d):
        if k in stations and d < 2.515:
            raise offset.OffsetRefusal("does not close")
        return real(self, k, d)

    monkeypatch.setattr(row_skin.OuterWing, "station", station)
    with pytest.raises(offset.OffsetRefusal) as refusal:
        cone.offset(2.5)
    assert str(refusal.value) == message
    assert refusal.value.station == 0 and refusal.value.past_window_mm == 2.52


@pytest.mark.parametrize("d", [2.9762, 2.9758281735059118])
def test_a_piece_between_two_crossings_that_reads_a_hair_short_is_kept(monkeypatch, d):
    # USA 35B at 130 mm, 2.98 mm in: just past the nose the offset folds back by about a micrometre, and the piece
    # left between two crossings reads short by a hair (under 0.5 um) on most of its points; dropping it left the
    # section open. At the first depth sampling the piece more closely is enough, at the second it has to be kept too.
    monkeypatch.setitem(globals(), "HALF", 240)
    with np.load(Path(__file__).with_name("s1221-usa35b-profiles.npz")) as data:
        profile = data["usa35b"]
    wing = wing_of([place(c * profile, f * (150.0 * OUTBOARD + 60.0 * AFT))
                    for c, f in zip((130.0, 120.0, 110.0, 100.0), np.linspace(0.0, 1.0, 4))])
    section = wing.station(0, d)
    assert np.abs(wing.skin.wall(section["points"]) - d).max() < offset.NEARLY_CLEAR_MM


def test_a_section_that_is_lost_is_not_taken_for_the_end(cone, monkeypatch):
    monkeypatch.setattr(offset, "inner_section", lambda *args, **kwargs: None)
    with pytest.raises(offset.OffsetRefusal, match="could not be trimmed"):
        cone.section(cone.plane_at(1.5), 1.5)
    assert cone.section(cone.plane_at(1.5), 8.0) is None


def test_a_search_the_secant_loses_is_bracketed():
    lost = np.array([20.0, -30.0])
    g = lambda s: np.tanh(5 * (s - np.array([2.3, 1.1])))  # noqa: E731
    at, miss = offset._bracketed(g, lost, np.ones(2), 2.0, -0.5, 10.0)
    assert np.abs(at - [2.3, 1.1]).max() < 1e-12 and miss.max() < 1e-11
    assert offset._bracketed(lambda s: 1 + 0 * s, lost, np.ones(2), 2.0, -0.5, 10.0)[0].tolist() == lost.tolist()


UNEVEN = (0.0, 40.0, 120.0, 120.5, 121.0, 200.0, 280.0)


def test_a_search_the_secant_loses_in_a_section_is_bracketed_there(monkeypatch):
    # stations 80 mm and 0.5 mm apart: the plane search's parameter jumps there and the secant loses some points
    wing = wing_of(straight(UNEVEN, chord=lambda s: 200.0 - 0.3 * s, sweep=0.5))
    rescued, real = [], offset._bracketed

    def spy(*args, **kwargs):
        found = real(*args, **kwargs)
        rescued.append(int((found[1] <= offset.PLANE_MISS_LIMIT_MM).sum()))
        return found

    monkeypatch.setattr(offset, "_bracketed", spy)
    section = wing.section(wing.plane_at(3.5), 1.5, 3.5)
    assert sum(rescued) > 10
    assert np.abs(wing.skin.wall(section["points"]) - 1.5).max() < 1e-6
    monkeypatch.setattr(offset, "_bracketed", lambda g, s, miss, *args, **kwargs: (s, miss))
    with pytest.raises(offset.OffsetRefusal):
        wing.section(wing.plane_at(3.5), 1.5, 3.5)


def test_a_piece_short_of_the_depth_anywhere_is_not_kept(monkeypatch):
    # a section crossing itself (the reader refuses it, so it is let through here) leaves an offset piece that is
    # clear at most points but 6e-3 mm short between them
    bad = document(straight((0.0, 30.0, 70.0, 100.0), camber=0.03))
    figure_eight(bad, 2)
    monkeypatch.setattr(outer_file, "_segment_crossings", lambda *args, **kwargs: [])
    wing = wing_of_document(bad)
    try:
        section = wing.section(wing.plane_at(1.5), 1.0)
    except offset.OffsetRefusal:
        return
    points = section["points"]
    dense = np.vstack([points, 0.5 * (points[1:] + points[:-1])])
    assert wing.skin.wall(dense).min() >= 1.0 - 5e-4


def test_a_body_stops_at_a_waist_and_says_so():
    wing = wing_of(straight((0.0, 40.0, 80.0, 120.0, 160.0), thick=lambda s: 0.3 if s == 80.0 else 1.0))
    body = wing.offset(3.0)
    assert 1 < body.end < 2 and body.ran_out and body.resumes_at == "s03"


# ---------------------------------------------------------------- trailing edges, camber, a bend, a cap
def test_a_blunt_edge_keeps_its_strip_until_the_offset_closes_it():
    wing = wing_of(straight((0.0, 30.0, 70.0, 100.0), strip=1.5))
    assert wing.skin.blunt
    for d, blunt in ((0.2, True), (1.5, False)):
        section = wing.section(wing.plane_at(1.5), d)
        assert section["blunt"] is blunt
        assert np.abs(flat_distance(section["outline"], loop(100.0, 1.5), strip=True) - d).max() < 1e-5
    body = wing.offset(0.2)
    _, drawn, wall = wing.written(body, wing.plane_at(2.5), FRACTIONS)
    assert all(item["blunt"] for item in drawn) and max(abs(v) for v in wall.values()) <= 0.005


def closing_strip(s):
    """1.2 mm wide at the root, shut smoothly by 60 mm and sharp from there out."""
    return 1.2 * max(0.0, 1 - s / 60.0) ** 3


@pytest.mark.parametrize("flip", [False, True])
def test_an_edge_that_changes_between_blunt_and_sharp(flip):
    strip = (lambda s: closing_strip(120.0 - s)) if flip else closing_strip
    wing = wing_of(straight(np.arange(0.0, 121.0, 10.0), strip=strip, thick=1.3))
    edges = np.linalg.norm(wing.outer.points[:, 0] - wing.outer.points[:, -1], axis=1)
    assert (edges == 0).sum() == 7 and (edges > 0).sum() == 6
    body = wing.offset(1.0)
    assert len(body.sections) == 12
    for k, section in enumerate(body.sections):
        # the strip tapers so gently that a flat offset of each section is within 1e-3 mm of the true one
        assert not section["blunt"]
        flat = flat_distance(section["outline"], loop(100.0, strip(10.0 * k), thick=1.3), strip=True)
        assert np.abs(flat - 1.0).max() < 1e-3
        halfway = wing.section(wing.plane_at(k + 0.4), 1.0)
        assert not halfway["blunt"] and np.abs(wing.skin.wall(halfway["points"]) - 1.0).max() < 1e-6
    _, _, wall = wing.written(body, wing.plane_at(11.0), FRACTIONS)
    assert max(abs(v) for v in wall.values()) <= 0.005
    # shallow enough to leave the strip open where it is wide, and closed where it has shut
    shallow = [wing.station(k, 0.05)["blunt"] for k in range(13)]
    assert shallow[::-1 if flip else 1] == sorted(shallow, reverse=True) and True in shallow and False in shallow


def test_a_cambered_section_stays_inside_and_holds_the_wall():
    wing = wing_of(straight((0.0, 30.0, 70.0, 100.0), camber=0.05))
    section = wing.section(wing.plane_at(1.5), 1.5)
    outline = section["outline"]
    # its frame runs along the section's own chord, as the test's does
    assert np.abs(flat_distance(outline, loop(100.0, camber=0.05)) - 1.5).max() < 1e-5
    upper, lower = (outline[section["skins"] == side] for side in (0, 1))
    at = lambda side, x: np.interp(x, *side[np.argsort(side[:, 0])].T)  # noqa: E731
    assert at(upper, 50.0) - at(lower, 50.0) < 12.0 and 0.5 * (at(upper, 50.0) + at(lower, 50.0)) > 4.5


def bent(steps, radius=30.0, chord=60.0):
    """A flat wing 40 mm long, then a constant section carried round a quarter circle to a winglet 30 mm high."""
    sections = straight((0.0, 20.0, 40.0), chord=lambda s: chord)
    kinds = ["wing"] * 3
    for turn in np.linspace(0.0, math.pi / 2, steps + 1)[1:]:
        nose = (40.0 + radius * math.sin(turn)) * OUTBOARD + radius * (1 - math.cos(turn)) * UP
        sections.append(place(loop(chord), nose, turn))
    for rise in (10.0, 30.0):
        sections.append(place(loop(chord), nose + rise * UP, math.pi / 2))
    return sections, kinds + ["winglet"] * (steps + 2)


def test_a_bend_keeps_the_2d_offset_in_its_own_planes():
    wing = wing_of(*bent(12))
    body = wing.offset(1.5)
    assert len(body.sections) == len(wing.planes) - 1
    # planes through the bend's axis hold the normals of the skin swept round it, so the true offset is the flat one
    turn = math.radians(6.5 * 7.5)                  # halfway between two stations
    nose = (40.0 + 30.0 * math.sin(turn)) * OUTBOARD + 30.0 * (1 - math.cos(turn)) * UP
    between = offset.Plane(nose, AFT, math.cos(turn) * UP - math.sin(turn) * OUTBOARD)
    for section in [*body.sections[5:13], wing.section(between, 1.5)]:
        assert np.abs(flat_distance(section["outline"], loop(60.0)) - 1.5).max() < 1e-3


def capped(rings=16, reach=20.0):
    """A straight wing closed by rings of a half ellipse, the last of them 1.5 mm short of the tip."""
    out = 60.0 + reach * np.sin(np.linspace(0.0, math.asin(1 - 1.5 / reach), rings + 1))[1:]
    size = lambda s: math.sqrt(1 - (max(s - 60.0, 0.0) / reach) ** 2)  # noqa: E731
    sections = [place(loop(80.0 * size(s)), s * OUTBOARD + 40.0 * (1 - size(s)) * AFT)
                for s in (0.0, 30.0, 60.0, *out)]
    return sections, ["wing"] * 3 + ["cap"] * rings


def test_the_offset_runs_out_inside_the_cap():
    wing = wing_of(*capped())
    shallow = wing.offset(1.5)                      # still whole at the last ring, so it ends that far below it
    assert not shallow.ran_out and abs(shallow.end_plane.origin @ OUTBOARD - 77.0) < 1e-4
    ends = [wing.offset(d) for d in (3.0, 4.0)]
    spans = [end.end_plane.origin @ OUTBOARD for end in ends]
    assert all(end.ran_out for end in ends) and 75.5 > spans[0] > spans[1] > 60.0
    for d, end, span in zip((3.0, 4.0), ends, spans):
        # no point of the end plane is deeper than d, and one is d deep
        size = math.sqrt(1 - ((span - 60.0) / 20.0) ** 2)
        x, y = np.meshgrid(np.linspace(0.02, 0.98, 120), np.linspace(-0.2, 0.2, 9))
        grid = end.end_plane.to_3d(np.column_stack([80.0 * size * x.ravel(), y.ravel()]))
        assert abs(wing.skin.wall(grid).max() - d) < 2e-3


# ---------------------------------------------------------------- added stations
def test_stations_are_added_until_the_wall_between_them_holds():
    wing = wing_of(*bent(3))                        # 30 degrees from one section to the next
    body = wing.offset(1.5)
    stop = wing.plane_at(wing.last - 0.5)
    raw = [inner.draw_section(s, FRACTIONS, FRACTIONS) for s in body.sections]
    assert np.abs(wing._between(raw, 1.5)[0]).max() > inner.WALL_LIMIT_MM
    sections, drawn, wall = wing.written(body, stop, FRACTIONS)
    assert any(s.get("refined") for s in sections) and len(sections) == len(drawn)
    assert -inner.WALL_LIMIT_MM <= wall["min_mm"] and wall["max_mm"] <= inner.WALL_LIMIT_MM
    assert sections[0]["start"] == 0 and sections[-1]["plane"] is stop
    starts = [s["start"] for s in sections]
    assert starts == sorted(starts)
    # read again elsewhere in every gap than where the stations were chosen
    upper, lower = (offset.RowSurface(np.array([inner._model_rows(item, side) for item in drawn]))
                    for side in ("upper", "lower"))
    points = np.vstack([surface.sample(k + f, np.arange(surface.M, dtype=float)) for surface in (upper, lower)
                        for k in range(len(drawn) - 1) for f in np.linspace(0.05, 0.95, 19)])
    assert np.abs(wing.skin.wall(points) - 1.5).max() < 1.05 * inner.WALL_LIMIT_MM


def test_every_gap_is_read_again_once_the_added_stations_hold(monkeypatch):
    # the wall strays in one gap on the first reading, and in another far from it on the third, the next full one
    wing = wing_of(straight(np.arange(0.0, 361.0, 40.0)))
    body = wing.offset(1.5)
    real, read_ = wing.skin.wall, []

    def wall(points):
        read_.append(len(points))
        span = {1: 60.0, 3: 260.0}.get(len(read_), -1.0)
        return real(points) + 0.006 * (np.abs(points @ OUTBOARD - span) < 1.0)

    monkeypatch.setattr(wing.skin, "wall", wall)
    sections, _, _ = wing.written(body, wing.plane_at(7.5), FRACTIONS)
    assert [s["start"] for s in sections if s.get("refined")] == [1.5, 6.5]
    first, near, second, near_too, last, _ = read_
    assert near < first < second < last and near_too < second


def test_the_wall_is_read_away_from_the_middle_of_a_gap(monkeypatch):
    # a wall 0.006 mm thick from a fifth to three tenths of the way between two sections, where no midpoint falls
    wing = wing_of(straight((0.0, 40.0, 80.0, 120.0)))
    body = wing.offset(1.5)
    real = wing.skin.wall

    def wall(points):
        span = points @ OUTBOARD
        return real(points) + 0.006 * ((span > 47.5) & (span < 52.5))

    monkeypatch.setattr(wing.skin, "wall", wall)
    with pytest.raises(offset.OffsetRefusal, match=r"The wall near s01 stays \+0.00"):
        wing.written(body, wing.plane_at(2.5), FRACTIONS)


def test_a_drawn_section_off_the_wall_is_refused(monkeypatch):
    wing = wing_of(straight((0.0, 40.0, 80.0, 120.0)))
    body = wing.offset(1.5)
    real = wing.skin.wall
    on_s02 = lambda points: np.abs(points @ OUTBOARD - 80.0) < 1e-9  # noqa: E731
    monkeypatch.setattr(wing.skin, "wall", lambda points: real(points) + 0.006 * on_s02(points))
    with pytest.raises(offset.OffsetRefusal, match=r"The drawn section near s02 is \+0.00"):
        wing.written(body, wing.plane_at(2.5), FRACTIONS)


def test_a_wall_that_cannot_be_held_is_refused_not_passed(monkeypatch):
    wing = wing_of(*bent(3))
    body = wing.offset(1.5)
    monkeypatch.setattr(inner, "WALL_LIMIT_MM", 1e-9)
    monkeypatch.setattr(inner, "REFINE_MIN_GAP_MM", 4.0)
    with pytest.raises(offset.OffsetRefusal, match="The wall near s0. stays .* off an offset of 1.5 mm"):
        wing.written(body, wing.plane_at(wing.last - 0.5), FRACTIONS)


def test_the_sections_stop_below_the_end(cone):
    body = cone.offset(2.5)
    with pytest.raises(offset.OffsetRefusal, match="cannot run past"):
        cone.written(body, cone.plane_at(body.end + 0.01), FRACTIONS)
