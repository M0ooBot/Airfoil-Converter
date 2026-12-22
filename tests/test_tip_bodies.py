"""The closing caps of inner bodies: where they start, how they shrink, nest and round, and what gets written."""

import dataclasses
import math
from types import SimpleNamespace

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("scipy")

from test_tip_row_skin import AFT, OUTBOARD, UP, bent, flat_distance, straight, thickness, wing_of

from airfoil_converter.tip import bodies, closing, inner, offset, rounding, row_skin


# ---------------------------------------------------------------- a body given by formulas, for the start's conditions
class Stub(closing.Depth):
    """A straight body along the span with a chord and a thickness given as functions of it, whole up to end."""

    def __init__(self, chord, thick, end, d=1.0, camber=0.0):
        plane_at = lambda p: offset.Plane(p * OUTBOARD, AFT, UP)  # noqa: E731
        self.wing = SimpleNamespace(plane_at=plane_at, position_of=lambda plane: plane.origin @ OUTBOARD)
        self.d, self.end, self.top, self.radius = d, end, end, None
        self.chord, self.thick, self.camber = chord, thick, camber

    length = position = staticmethod(float)
    highest = property(lambda self: self.top)

    def rows(self, base, heights):
        out, x = [], closing.FRACTIONS
        shape = thickness(x) / thickness(x).max() / 2
        for h in np.atleast_1d(heights):
            z = base.origin @ OUTBOARD + h
            camber = self.camber(z) if callable(self.camber) else self.camber
            middle = camber * 4 * x * (1 - x) * self.chord(z)
            along = z * OUTBOARD + np.outer(self.chord(z) * x, AFT)
            out.append([along + np.outer(middle + sign * self.thick(z) * shape, UP) for sign in (1, -1)])
        return np.array(out)


def turn_radius(points):
    """The least radius of the circles through each point of a plane curve and its neighbours."""
    a, b, c = points[:-2], points[1:-1], points[2:]
    sides = [np.linalg.norm(p - q, axis=1) for p, q in ((a, b), (b, c), (c, a))]
    area = np.abs((b - a)[:, 0] * (c - a)[:, 1] - (b - a)[:, 1] * (c - a)[:, 0]) / 2
    return float((sides[0] * sides[1] * sides[2] / (4 * area)).min())


def outline_radius(chord, reach):
    """The cap's outline on a constant chord, straight from rule 2."""
    s = np.linspace(-0.995, 0.995, 3001)
    k = np.sqrt(1 - (1 - s * s) ** 3)
    return turn_radius(np.column_stack([np.sign(s) * chord / 2 * k, -reach * s * s]))


def test_the_cap_shrinks_by_the_rule():
    for part in (0.0, 0.25, 0.5, 0.9, 1.0):
        assert closing.factor(math.sqrt(1 - part)) == pytest.approx(math.sqrt(1 - part**3), abs=1e-7)
    assert closing.factor(1.2) == 1.0


@pytest.mark.parametrize("camber", [False, True])
def test_a_section_shrinks_about_half_chord(camber):
    section = Stub(lambda z: 40.0, lambda z: 4.0, 90.0, camber=0.05).rows(offset.Plane(np.zeros(3), AFT, UP), [0.0])[0]
    middle = section[:, 30].mean(axis=0)
    assert abs(middle @ AFT - 20.0) < 1e-9 and abs(middle @ UP - 2.0) < 1e-9
    assert np.allclose(closing.shrink(section, 1.0, camber), section, atol=1e-9)
    assert np.allclose(closing.shrink(section, 0.0, camber), middle, atol=1e-9)
    half = closing.shrink(section, 0.5, camber)
    assert np.allclose(half @ AFT, 10.0 + 0.5 * (section @ AFT), atol=1e-9)
    assert np.allclose(half[0] - half[1], 0.5 * (section[0] - section[1]), atol=1e-6)      # half as thick everywhere
    if not camber:
        assert np.allclose(half, middle + 0.5 * (section - middle), atol=1e-9)


def test_the_outline_radius_is_that_of_the_rule():
    body = Stub(lambda z: 60.0, lambda z: 5.0, 100.0)
    base = body.wing.plane_at(20.0)
    for reach in (15.0, 21.0, 30.0):
        assert body.outline_radius(base, reach) == pytest.approx(outline_radius(60.0, reach), rel=5e-3)


def check_furthest(body, start, found, binding):
    assert found["thick_mm"] >= 1.0 and found["outline_radius_mm"] >= 5.0
    assert found["reach_mm"] == pytest.approx(0.35 * body.chord(start), rel=1e-6)
    assert body.end - start - found["reach_mm"] >= 0.3 - 1e-9 and not found["misses"]
    beyond = body.judge(body.wing.plane_at(start + 0.02))["misses"]          # hardly further out, one is missed
    assert len(beyond) == 1 and binding in beyond[0]


def test_the_default_start_stops_where_the_body_gets_thin():
    body = Stub(lambda z: 60.0, lambda z: 4.0 - 0.03 * z, 130.0)
    start, base, found, camber = closing.place([body])
    assert start == pytest.approx(100.0, abs=0.011) and start <= 100.0 and not camber
    check_furthest(body, start, found[1.0], "thick at the start")
    assert np.allclose(base.origin, start * OUTBOARD)


def test_the_default_start_leaves_room_under_the_end():
    body = Stub(lambda z: 60.0, lambda z: 5.0, 100.0)
    start, _, found, _ = closing.place([body])
    assert start == pytest.approx(100.0 - 0.3 - 21.0, abs=0.011)
    check_furthest(body, start, found[1.0], "below where the offset runs out")


def test_the_default_start_keeps_the_outline_round():
    body = Stub(lambda z: 60.0 - 0.4 * z, lambda z: 5.0, 130.0)
    start, _, found, _ = closing.place([body])
    assert found[1.0]["outline_radius_mm"] == pytest.approx(5.0, abs=0.01)
    check_furthest(body, start, found[1.0], "round, under 5")


def test_the_start_is_the_furthest_of_two_stretches_that_meet_the_conditions():
    # thick enough from 0 to 40 and again from 60 to 62 mm
    body = Stub(lambda z: 60.0, lambda z: 3.0 if z < 40 or 60 < z <= 62 else 0.9, 130.0)
    assert closing.place([body])[0] == pytest.approx(62.0, abs=0.011)


def test_no_cap_starts_below_the_top_print_seam():
    body = Stub(lambda z: 60.0, lambda z: 4.0 - 0.03 * z, 130.0)
    assert closing.place([body], seam=99.0)[0] == pytest.approx(100.0, abs=0.011)
    with pytest.raises(offset.OffsetRefusal, match="above the top print seam works.*0.97 mm thick at the start"):
        closing.place([body], seam=101.0)
    with pytest.raises(offset.OffsetRefusal, match="runs out below the top print seam"):
        closing.place([body], seam=131.0)


def test_a_pinned_start_is_taken_and_what_it_misses_is_said():
    body = Stub(lambda z: 60.0, lambda z: 4.0 - 0.03 * z, 130.0)
    start, _, found, _ = closing.place([body], start=104.0)
    assert start == 104.0 and len(found[1.0]["misses"]) == 1 and "0.88 mm thick" in found[1.0]["misses"][0]
    assert closing.place([body], start=50.0, seam=60.0)[2][1.0]["misses"] == ["the cap starts below the top print seam"]
    assert closing.place([body], start=50.0, reaches={1.0: 17.0})[2][1.0]["reach_mm"] == 17.0
    with pytest.raises(offset.OffsetRefusal, match="runs out 10.00 mm above the cap's start, short of its 21.00 mm"):
        closing.place([body], start=120.0)
    with pytest.raises(offset.OffsetRefusal, match="runs out below the cap's start"):
        closing.place([body], start=131.0)


@pytest.fixture(scope="module")
def nested():
    """Two depths 0.15 mm apart of a wing of constant chord."""
    wing = wing_of(straight((0.0, 50.0, 100.0), chord=lambda s: 60.0))
    return [closing.Depth(wing, d, wing.offset(d).end) for d in (1.0, 1.15)]


def test_a_pair_starts_as_far_out_as_its_shortened_caps_allow(monkeypatch):
    partners = frozenset([frozenset((1.0, 1.2))])
    monkeypatch.setattr(closing, "nested_reach", lambda shallower, deep, base, reach, camber: min(reach, 18.9))
    # the deeper body's end binds: its cap, a tenth shorter for nesting, may start that much further out
    pair = [Stub(lambda z: 60.0, lambda z: 5.0, 130.0, 1.0), Stub(lambda z: 60.0, lambda z: 5.0, 100.0, 1.2)]
    assert closing.place(pair)[0] == pytest.approx(100.0 - 0.3 - 21.0, abs=0.011)
    start, _, found, _ = closing.place(pair, partners)
    assert start == pytest.approx(100.0 - 0.3 - 18.9, abs=0.011) and not found[1.2]["misses"]
    monkeypatch.setattr(closing, "nested_reach", lambda shallower, deep, base, reach, camber: 0.9 * reach)
    # its outline binds, and a shorter cap on this taper has a tighter one: it must start further in
    pair = [Stub(lambda z: 70.0 - 0.4 * z, lambda z: 5.0, 130.0, 1.0),
            Stub(lambda z: 60.0 - 0.4 * z, lambda z: 5.0, 130.0, 1.2)]
    alone = closing.place(pair)[0]
    start, _, found, _ = closing.place(pair, partners)
    assert start < alone - 1.0 and found[1.2]["outline_radius_mm"] == pytest.approx(5.0, abs=0.01)
    assert not found[1.0]["misses"] and not found[1.2]["misses"]

    def never(*args):
        raise offset.OffsetRefusal("no cap keeps the clearance")

    monkeypatch.setattr(closing, "nested_reach", never)
    with pytest.raises(offset.OffsetRefusal, match="keeps the clearance"):
        closing.place(pair, partners, seam=80.0)


def tangent_gap(body, base, reach, camber):
    """A reading of the gap to a cap that shares nothing with closing.signed_gap: from the tangent plane at the nearest
    of its samples, away from its nose and tail."""
    from scipy.spatial import cKDTree

    rows = body.cap_rows(base, reach, np.linspace(1.02, 0.01, 400), camber)
    normal = np.cross(np.gradient(rows, axis=0), np.gradient(rows, axis=2))
    normal = (normal / np.linalg.norm(normal, axis=3)[..., None])[:, :, 3:-3].reshape(-1, 3)
    samples = rows[:, :, 3:-3].reshape(-1, 3)
    tree = cKDTree(samples)

    def least(points):
        near = tree.query(points)[1]
        return np.abs(((points - samples[near]) * normal[near]).sum(axis=1)).min()

    return least


def test_the_deeper_cap_of_a_pair_is_shortened_until_it_clears(nested):
    pair = nested
    partners, reaches = frozenset([frozenset((1.0, 1.15))]), {1.0: 15.0}      # a short cap for the deeper to go inside
    start, base, found, camber = closing.place(pair, partners, start=1.4, reaches=reaches)
    shallow, deep = found[1.0]["reach_mm"], found[1.15]["reach_mm"]
    assert shallow == 15.0 and deep < 14.85 < found[1.15]["shortened_from_mm"]
    least, levels = tangent_gap(pair[0], base, shallow, camber), np.linspace(1.0, 0.0, 50)
    gap = lambda reach: least(pair[1].cap_rows(base, reach, levels, camber)[:, :, 5:-5].reshape(-1, 3))  # noqa: E731
    assert gap(deep) >= 0.149 - 2e-4 and gap(1.01 * deep) < 0.1488
    # apart, the deeper one keeps its full reach
    alone = closing.place(pair, start=start, reaches=reaches)[2][1.15]
    assert alone["reach_mm"] == pytest.approx(0.35 * alone["chord_mm"])


def test_a_point_outside_the_shallower_cap_reads_a_negative_gap():
    body = Stub(lambda z: 60.0, lambda z: 5.0, 100.0)
    base = body.wing.plane_at(50.0)
    model = closing.model(body.cap_rows(base, 21.0, closing.MODEL_LEVELS, False))
    place = lambda up: (55.0 * OUTBOARD + 18.0 * AFT + up * UP)[None]  # noqa: E731
    assert closing.signed_gap(model, place(0.0))[0] > 2.0
    assert closing.signed_gap(model, place(2.4))[0] > 0 > closing.signed_gap(model, place(2.6))[0]


def test_the_least_gap_is_the_least_of_every_point(nested):
    base = nested[0].wing.plane_at(1.4)
    model = closing.model(nested[0].cap_rows(base, 15.0, closing.MODEL_LEVELS, False))
    for reach in (14.0, 14.8, 15.4):
        points = nested[1].cap_rows(base, reach, np.linspace(1.0, 0.0, 9), False).reshape(-1, 3)
        least, at = closing.least_gap(model, points)
        every = closing.signed_gap(model, points).min()
        assert least == pytest.approx(every, abs=1e-7) if every > 0 else least < 0
        assert (points == at).all(axis=1).any()


def test_a_drawn_gap_has_an_allowance_of_a_micrometre(monkeypatch):
    surface = SimpleNamespace(M=3, K=3, sample=lambda s, rows: np.zeros((len(rows), 3)))
    shallow, deep = (SimpleNamespace(d=d, model=SimpleNamespace(halves=[surface]), cap_points=1, tip=np.zeros(3))
                     for d in (1.5, 1.65))
    for gap, passes in ((0.1492, True), (0.1488, False)):
        monkeypatch.setattr(closing, "least_gap", lambda model, points, gap=gap: (gap, points[0]))
        assert bodies._pair(shallow, deep)["passes"] is passes


def test_a_drawn_cap_that_loses_the_clearance_is_shortened_again(monkeypatch):
    depth = Stub(lambda z: 60.0, lambda z: 5.0, 130.0, 1.15)
    base = depth.wing.plane_at(50.0)
    # the drawn gap is short while the reach is over 20 mm
    monkeypatch.setattr(bodies, "_pair", lambda other, body: {
        "passes": body <= 20.0, "least_gap_in_caps_mm": 0.149 - 0.01 * (body - 20.0)})

    def made(pinned=False, reach=20.3):
        measures = {1.15: depth.judge(base, reach)}
        close = lambda: measures[1.15]["reach_mm"]  # noqa: E731
        return bodies._nested(close, ["shallower"], depth, (50.0, base, measures, False), pinned, lambda text: None,
                              None), measures

    (body, gaps), measures = made()
    assert body == pytest.approx(0.99**2 * 20.3) and gaps[0]["passes"]
    assert measures[1.15]["shortened_from_mm"] == 20.3 and measures[1.15]["reach_mm"] == body
    (body, gaps), _ = made(pinned=True)
    assert body == 20.3 and not gaps[0]["passes"]
    with pytest.raises(bodies.ClearanceLost, match="1.15 mm cap as drawn does not keep the pair's clearance"):
        made(reach=25.0)


@pytest.mark.parametrize("holds_to, flag", [(19.8, True), (19.95, False)])
def test_a_shortened_caps_guides_are_checked_again(monkeypatch, holds_to, flag):
    depth = Stub(lambda z: 60.0, lambda z: 5.0, 130.0, 1.15)
    base = depth.wing.plane_at(50.0)
    monkeypatch.setattr(bodies, "_pair", lambda other, body: {"passes": body <= 20.0, "least_gap_in_caps_mm": 0.14})
    measures = {1.15: {**depth.judge(base, 20.1), "guides_as_built": True, "start_moved_in_mm": 30.0,
                       "start_moved_from_position": 80.0}}
    holds = lambda placed: placed[2][1.15]["reach_mm"] >= holds_to  # noqa: E731
    bodies._nested(lambda: measures[1.15]["reach_mm"], ["shallower"], depth, (50.0, base, measures, False), False,
                   lambda text: None, holds)
    assert measures[1.15]["shortened_from_mm"] == 20.1 and measures[1.15]["guides_as_built"] is flag
    assert (measures[1.15]["start_moved_in_mm"], measures[1.15]["start_moved_from_position"]) == (30.0, 80.0)


# ---------------------------------------------------------------- camber
def test_a_hollow_section_shrinks_along_its_camber_line():
    # 6 % camber on a thin section: its hollow lower side lies outside a plain scaling of itself
    body = Stub(lambda z: 60.0, lambda z: 2.0, 100.0, camber=0.06)
    section = body.rows(body.wing.plane_at(0.0), [0.0])[0]
    assert closing.stands_out(section, False) > 0.3
    assert closing.stands_out(section, True) <= closing.CONTAIN_MM
    assert closing.place([body])[3] is True
    assert closing.place([Stub(lambda z: 60.0, lambda z: 2.0, 100.0)])[3] is False


@pytest.fixture(scope="module")
def hollow():
    """A constant cambered wing, thin enough for its offset to be hollow underneath."""
    wing = wing_of(straight((0.0, 40.0, 80.0, 120.0), camber=0.06, thick=0.6))
    return closing.Depth(wing, 1.0, wing.offset(1.0).end)


def test_the_cap_stays_inside_the_true_section(hollow):
    plain, along = (closing.Cap(hollow, 1.5, 30.0, camber) for camber in (False, True))
    assert closing.needs_camber([hollow], plain.base)
    assert max(plain.leaves(s) for s in (0.8, 0.5, 0.3)) > 0.05
    assert max(along.leaves(s) for s in (0.95, 0.8, 0.5, 0.3, 0.1)) <= 0.001
    for s in (0.8, 0.4):
        section = along.section(s)
        assert hollow.wing.skin.wall(section["points"]).min() >= 1.0 - 1e-4
        assert section["closing_factor"] == pytest.approx(math.sqrt(1 - (1 - s * s) ** 3))
        assert section["plane"].origin @ OUTBOARD == pytest.approx(60.0 + 30.0 * (1 - s * s))
    assert np.allclose(along.tip, plain.tip, atol=1e-9)
    frame = along.true(0.0)[1]
    assert (along.tip - frame["nose"]) @ frame["axis"] / frame["chord"] == pytest.approx(0.5)


def test_outside_measures_how_far():
    square = np.array([[0.0, 0], [4, 0], [4, 4], [0, 4]])
    assert closing.outside(np.array([[2.0, 2.0], [3.9, 0.1]]), square) == 0.0
    assert closing.outside(np.array([[2.0, 2.0], [4.3, 1.0], [2.0, -0.1]]), square) == pytest.approx(0.3)


def test_the_sampled_sections_are_the_true_ones(hollow):
    base = hollow.wing.plane_at(1.2)
    for section, h in zip(hollow.rows(base, [0.0, 7.3]), (0.0, 7.3)):
        true = hollow.wing.section(offset.Plane(base.origin - h * base.n, base.a, base.b), 1.0)
        assert flat_distance(base.to_2d(section[:, 1:-1].reshape(-1, 3)), base.to_2d(true["points"])).max() < 2e-3


# ---------------------------------------------------------------- the nose
@pytest.fixture(scope="module")
def creased():
    """A constant wing 1.9 mm under whose skin the nose is creased."""
    wing = wing_of(straight((0.0, 50.0, 100.0)))
    return wing, wing.section(wing.plane_at(1.0), 1.9)


def test_a_creased_nose_is_rounded_to_the_radius(creased):
    wing, sharp = creased
    crease = next(c for c in sharp["corners"] if c["where"] == "nose")
    assert crease["turn_deg"] > 30
    section = rounding.round_nose(sharp, 0.2)
    assert not [c for c in section["corners"] if c["where"] == "nose"]
    assert np.allclose(section["points"][[0, -1]], np.asarray(sharp["points"])[[0, -1]], atol=1e-9)
    arc = section["plane"].to_2d(section["rounded"]["points"])
    assert turn_radius(arc) == pytest.approx(0.2, abs=1e-6)
    assert np.diff(section["skins"]).tolist().count(1) == 1
    # the nose has moved aft and no wall is thinner
    wall = wing.skin.wall(section["points"])
    assert wall.min() > 1.9 - 1e-4 and wall.max() > 1.91
    assert section["rounded"]["moved_aft_mm"] == pytest.approx(
        section["outline"][:, 0].min() - np.asarray(sharp["outline"])[:, 0].min(), abs=2e-3)
    assert section["rounded"]["moved_aft_mm"] > 0.005


def test_a_nose_already_round_enough_is_left_alone(creased):
    wing, _ = creased
    section = wing.section(wing.plane_at(1.0), 0.5)
    assert rounding.round_nose(section, 0.2) is section


def test_a_radius_that_does_not_fit_is_refused(creased):
    with pytest.raises(offset.OffsetRefusal, match="nose radius of 6 mm does not fit an inner section 8.* mm thick"):
        rounding.round_nose(creased[1], 6.0)


def test_two_rounded_noses_keep_the_clearance(creased):
    wing, sharp = creased
    shallow = rounding.round_nose(sharp, 0.3)
    deep = rounding.round_nose(wing.section(wing.plane_at(1.0), 2.05), 0.3)
    fore = deep["outline"][deep["outline"][:, 0] < 15.0]
    assert flat_distance(fore, shallow["outline"]).min() > 0.1495


def test_only_wall_beyond_the_rounding_counts_as_error():
    rounded = {"nose": np.zeros(3), "axis": np.array([1.0, 0, 0]), "back_mm": 1.0, "extra_mm": 0.10}
    points = np.array([[0.5, 0, 0], [0.5, 0, 0], [0.5, 0, 0], [2.0, 0, 0]])
    error = np.array([0.08, 0.13, -0.02, 0.08])
    left = row_skin.OuterWing._beyond_rounding(error, points, np.zeros(4, int), [{}, {"rounded": rounded}])
    assert np.allclose(left, [0.0, 0.03, -0.02, 0.08])
    left = row_skin.OuterWing._beyond_rounding(error, points, np.ones(4, int), [{"rounded": rounded}, {}, {}])
    assert np.array_equal(left, error)


@pytest.fixture(scope="module")
def rounded_bend():
    """A bend too coarse to hold the wall as given, written with its creased noses rounded to 0.2 mm."""
    wing = wing_of(*bent(3))
    body = wing.offset(1.5)
    depth = closing.Depth(wing, 1.5, body.end, 0.2)
    stop = wing.plane_at(wing.last - 0.5)
    return wing, body, depth, stop, wing.written(body, stop, bodies.FRACTIONS, depth.shape)


def test_every_written_section_is_rounded_added_ones_too(rounded_bend):
    _, body, _, stop, (sections, drawn, _) = rounded_bend
    added = [s for s in sections if s.get("refined")]
    assert added and len(sections) == len(drawn) > len(body.sections)
    assert all(s["rounded"]["radius_mm"] == 0.2 and s["rounded"]["extra_mm"] > 0.005 for s in sections)
    assert not any(c["where"] == "nose" for s in sections for c in s["corners"])
    starts = [s["start"] for s in sections]
    assert starts == sorted(starts) and sections[-1]["plane"] is stop
    assert not any("rounded" in s for s in body.sections)                    # the body's own stay as they were


def test_the_rounded_wall_is_thick_at_the_nose_and_nowhere_else(rounded_bend):
    wing, _, _, _, (sections, drawn, wall) = rounded_bend
    error, gap, points = wing._between(drawn, 1.5)
    assert set(gap) == set(range(len(drawn) - 1))                               # every gap, whichever were read again
    assert error.min() >= -0.005 and error.max() > 0.02                        # really thicker, never thinner
    thick = np.flatnonzero(error > 0.005)
    for n in thick:                                                            # and only over an arc of either section
        assert any((points[n] - s["rounded"]["nose"]) @ s["rounded"]["axis"] <= s["rounded"]["back_mm"] + 0.05
                   for s in sections[gap[n]:gap[n] + 2])
    left = wing._beyond_rounding(error, points, gap, sections)
    assert wall["min_mm"] <= left.min() and wall["max_mm"] >= left.max()
    assert -0.005 <= wall["min_mm"] and wall["max_mm"] <= 0.005


def test_gaps_read_again_are_judged_by_their_own_sections(rounded_bend):
    wing, _, _, _, (sections, drawn, _) = rounded_bend
    error, gap, points = wing._between(drawn, 1.5)
    some = [2, 5, 6]
    again, owner, where = wing._between(drawn, 1.5, some)
    mine = np.isin(gap, some)
    assert np.array_equal(owner, gap[mine]) and np.array_equal(where, points[mine])
    assert np.allclose(again, error[mine], atol=1e-9)
    assert np.allclose(wing._beyond_rounding(again, where, owner, sections),
                       wing._beyond_rounding(error, points, gap, sections)[mine], atol=1e-9)


def test_wall_beyond_what_the_rounding_took_off_is_refused(rounded_bend, monkeypatch):
    wing, body, depth, stop, _ = rounded_bend
    monkeypatch.setattr(inner, "REFINE_MIN_GAP_MM", 4.0)                        # give up on a gap sooner, for time
    real = wing.skin.wall
    # 0.02 mm more wall than the rounding explains, on the noses only
    monkeypatch.setattr(wing.skin, "wall", lambda points: real(points) + 0.02 * (points @ AFT < 1.8) * (
        points @ OUTBOARD < 30.0))
    monkeypatch.setattr(depth, "shape", lambda section: {**closing.Depth.shape(depth, section), "rounded": {
        **closing.Depth.shape(depth, section)["rounded"], "extra_mm": closing.Depth.shape(depth, section)["rounded"][
            "extra_mm"] - 0.02}})
    with pytest.raises(offset.OffsetRefusal, match=r"\+0\.0\d+ mm off an offset"):
        wing.written(body, stop, bodies.FRACTIONS, depth.shape)


def test_without_its_allowance_a_rounded_nose_would_be_refused(rounded_bend, monkeypatch):
    wing, body, depth, stop, _ = rounded_bend
    monkeypatch.setattr(inner, "REFINE_MIN_GAP_MM", 4.0)
    monkeypatch.setattr(row_skin.OuterWing, "_beyond_rounding", staticmethod(lambda error, *rest: error))
    with pytest.raises(offset.OffsetRefusal, match=r"stays \+0\.|is \+0\."):
        wing.written(body, stop, bodies.FRACTIONS, depth.shape)


# ---------------------------------------------------------------- requests
def anywhere(**more):
    wing = SimpleNamespace(outer=SimpleNamespace(names=("s0", "s1", "s2"), up=UP, outboard=OUTBOARD),
                           planes=[offset.Plane(z * OUTBOARD + z * z * UP, AFT, UP) for z in (0.0, 1.0, 2.0)])
    asked = {"pairs": (), "starts": None, "reaches": None, "nose_radius": None, "fractions": bodies.FRACTIONS, **more}
    return wing, asked


@pytest.mark.parametrize("depths, more, message", [
    ([], {}, "one or more different depths"),
    ([1.0, 1.0], {}, "one or more different depths"),
    ([-1.0], {}, "one or more different depths"),
    ([1.0, 2.0], {"pairs": [(1.0, 3.0)]}, "A pair is two of the depths"),
    ([1.0, 2.0], {"pairs": [(1.0, 1.0)]}, "A pair is two of the depths"),
    ([1.0], {"starts": {2.0: "s1"}}, "start is given for a depth not asked for"),
    ([1.0], {"starts": {1.0: "s9"}}, "no station s9"),
    ([1.0], {"starts": {1.0: {"up": 7.0}}}, "nowhere passes up 7 mm"),
    ([1.0], {"starts": {1.0: 80.0}}, "A place is a station's name"),
    ([1.0], {"reaches": {1.0: 0.0}}, "numbers of mm above 0"),
    ([1.0], {"nose_radius": -0.2}, "numbers of mm above 0"),
    ([1.0, 2.0], {"pairs": [(1.0, 2.0)], "starts": {1.0: "s1", 2.0: "s0"}}, "share one start"),
    ([1.0, 2.0], {"pairs": [(1.0, 2.0)], "nose_radius": {1.0: 0.2}}, "take one nose radius"),
    ([1.0], {"fractions": (0.1, 0.475, 0.9)}, "No guide may run at 47.5 %"),
    ([1.0], {"fractions": (0.1, 0.5, 0.9)}, "No guide may run at 50 %"),
    ([1.0], {"fractions": (0.1, 0.524, 0.9)}, "No guide may run at 52.4 %"),
])
def test_a_request_that_makes_no_sense_is_an_error(depths, more, message):
    wing, asked = anywhere(**more)
    with pytest.raises(ValueError, match=message):
        bodies._request(wing, depths, **asked)


def test_places_are_found_by_name_and_by_coordinate():
    wing, asked = anywhere(starts={1.5: {"up": 2.5}}, pairs=[(1.65, 1.5)], nose_radius=0.2)
    depths, partners, pins, _, radii = bodies._request(wing, [1.65, 1.5], **asked)
    assert depths == [1.5, 1.65] and pins == {1.5: 1.5} and radii == {1.5: 0.2, 1.65: 0.2}
    assert partners == {frozenset((1.5, 1.65))}
    assert closing.locate(wing, "s2") == 2.0 and closing.locate(wing, {"outboard": 0.25}) == 0.25
    assert bodies._groups([1.0, 1.5, 1.65, 2.0], frozenset(map(frozenset, ((1.5, 1.65), (1.0, 1.65))))) == [
        [1.0, 1.5, 1.65], [2.0]]
    assert [bodies.stem_of(d) for d in (1.5, 0.8, 2.65, 1.505)] == ["in150", "in080", "in265", "in150p5"]


# ---------------------------------------------------------------- whole bodies
def tapered():
    """A thin straight wing tapered to 16 mm of chord over 160 mm."""
    return wing_of(straight(np.arange(0.0, 161.0, 20.0), chord=lambda s: 80.0 - 0.4 * s, thick=0.8))


@pytest.fixture(scope="module")
def made():
    wing = tapered()
    return wing, bodies.build(wing, [0.8, 0.95, 2.9], pairs=[(0.8, 0.95)], top_seam={"outboard": 30.0})


def test_a_refused_depth_names_the_deepest_that_works_and_costs_no_other(made):
    wing, result = made
    assert sorted(result.bodies) == [0.8, 0.95] and list(result.refused) == [2.9]
    text = result.refused[2.9]
    assert text.startswith("2.9 mm: ") and "The deepest offset that works is " in text
    deepest = float(text.split("works is ")[1].split(" mm")[0])
    assert 0.95 < deepest < 2.9
    seam = closing.locate(wing, {"outboard": 30.0})

    def placed(d):                                   # the whole search for a start, not the quick answer
        body = wing.offset(d)
        return closing.place([closing.Depth(wing, d, body.end)], seam=seam)

    assert placed(deepest)[0] >= seam
    with pytest.raises(offset.OffsetRefusal, match="above the top print seam"):
        placed(deepest + 0.01)


def unmade(monkeypatch):
    """A wing for bodies.build with every step that measures a section or a gap left out."""
    monkeypatch.setattr(closing, "Depth", lambda wing, d, end, radius: SimpleNamespace(
        d=d, judge=lambda base, reach: {"reach_mm": reach}))
    monkeypatch.setattr(bodies, "_blunt_sections", lambda *args: [])
    monkeypatch.setattr(bodies, "_as_built", lambda placed, *args: placed)
    return SimpleNamespace(planes=[None], holds=lambda *args: True, outer=SimpleNamespace(names=("s0", "s1")),
                           offset=lambda d: SimpleNamespace(d=d, end=1.0, sections=[]))


def test_a_pair_that_cannot_share_a_start_is_split(monkeypatch):
    wing = unmade(monkeypatch)
    placed, closes = [], {1.5, 1.65}

    def place(depths, *args, **more):
        placed.append([depth.d for depth in depths])
        if 2.65 in placed[-1]:
            raise offset.OffsetRefusal("runs out too low")
        return 1.0, None, {depth.d: {} for depth in depths}, False

    def close(wing, body, depth, *args):
        if depth.d not in closes:
            raise offset.OffsetRefusal("fails its checks")
        return SimpleNamespace(d=depth.d, notes=())

    monkeypatch.setattr(closing, "place", place)
    monkeypatch.setattr(bodies, "_close", close)
    monkeypatch.setattr(bodies, "_pair", lambda a, b: {"depths_mm": [a.d, b.d], "passes": True})
    monkeypatch.setattr(bodies, "deepest_offset", lambda *args, **more: 2.6)
    build = lambda: bodies.build(wing, [2.65, 1.65, 1.5], pairs=[(1.5, 1.65), (1.65, 2.65)])  # noqa: E731
    result = build()
    # the three could not share a start: each is placed on its own, and only 2.65 is refused
    assert placed == [[1.5, 1.65, 2.65], [1.5], [1.65], [2.65]] and sorted(result.bodies) == [1.5, 1.65]
    assert result.refused == {2.65: "2.65 mm: runs out too low. The deepest offset that works is 2.60 mm"}
    assert [(pair["depths_mm"], pair["split"], pair["passes"]) for pair in result.pairs] == [
        ([1.5, 1.65], True, False), ([1.65, 2.65], True, False)]
    assert all(body.notes == ("Built on its own: its pair could not share a cap start",)
               for body in result.bodies.values())
    closes.remove(1.5)
    placed.clear()
    result = build()
    assert list(result.bodies) == [1.65] and sorted(result.refused) == [1.5, 2.65]
    assert "Depth is not the cause" in result.refused[1.5]
    # a pair that shares its start keeps its gap readings and its notes
    closes.add(1.5)
    result = bodies.build(wing, [1.5, 1.65], pairs=[(1.5, 1.65)])
    assert result.pairs == [{"depths_mm": [1.5, 1.65], "passes": True}] and result.bodies[1.65].notes == ()


def test_a_pair_whose_drawn_caps_lose_the_clearance_is_split(monkeypatch):
    wing, closed = unmade(monkeypatch), []
    monkeypatch.setattr(closing, "place", lambda depths, *args, **more: (
        1.0, None, {depth.d: {"reach_mm": 10.0} for depth in depths}, False))

    def close(wing, body, depth, placed, *rest):
        closed.append((depth.d, placed[2][depth.d]["reach_mm"]))
        return SimpleNamespace(d=depth.d, notes=())

    monkeypatch.setattr(bodies, "_close", close)
    monkeypatch.setattr(bodies, "_pair", lambda a, b: {"passes": False, "least_gap_in_caps_mm": 0.148})
    result = bodies.build(wing, [1.5, 1.65], pairs=[(1.5, 1.65)])
    assert not result.refused and closed[-2:] == [(1.5, 10.0), (1.65, 10.0)]         # each again, alone, at its own reach
    pair, = result.pairs
    assert pair["split"] and not pair["passes"] and "does not keep the pair's clearance" in pair["why"]
    assert [body.notes for body in result.bodies.values()] == [
        ("Built on its own: its pair could not share a cap start",)] * 2


def windowed(monkeypatch, station, low, high):
    """One station refuses every depth between two."""
    real = row_skin.OuterWing.station

    def refusing(self, k, d):
        if k == station and low < d < high:
            raise offset.OffsetRefusal("does not close")
        return real(self, k, d)

    monkeypatch.setattr(row_skin.OuterWing, "station", refusing)


def test_a_refusal_under_a_depth_that_works_names_that_depth(monkeypatch):
    windowed(monkeypatch, 5, 1.0, 1.115)
    wing = tapered()
    result = bodies.build(wing, [1.1])
    assert result.refused[1.1] == ("1.1 mm: No inner section at s05 with an offset of 1.1 mm: does not close. An offset "
                                   "of 1.12 mm works") and result.deepest[1.1] == 1.12
    assert bodies.works(wing, 1.12) and wing.offset(1.12).sections


@pytest.mark.parametrize("low, named", [(2.9, 2.76), (2.505, 2.50)])
def test_a_depth_past_a_window_is_not_named_when_its_cap_has_no_room(monkeypatch, low, named):
    # s01 builds again from 3.02 mm, where no cap has room; room begins at 2.76, which the wider window refuses too
    windowed(monkeypatch, 1, low, 3.015)
    wing, seam = tapered(), {"outboard": 30.0}
    result = bodies.build(wing, [3.0], top_seam=seam)
    assert result.deepest[3.0] == named
    assert result.refused[3.0].endswith(f"does not close. The deepest offset that works is {named:.2f} mm")
    assert "3.02" not in result.refused[3.0]
    assert bodies.works(wing, named, closing.locate(wing, seam)) and wing.builds(1, round(100 * named))


def test_a_pinned_pair_that_does_not_fit_builds_each_body_alone():
    # the shallower's pinned reach runs past its end, so the two cannot share a start: the deeper still builds
    wing = tapered()
    result = bodies.build(wing, [0.9, 1.05], pairs=[(0.9, 1.05)], starts={0.9: {"outboard": 120.0}},
                          reaches={0.9: 60.0})
    assert list(result.bodies) == [1.05] and "short of its 60.00 mm reach" in result.refused[0.9]
    assert result.pairs[0]["split"] and "no shared start" in result.pairs[0]["why"]


def test_the_deepest_offset_at_a_pinned_start_is_the_deepest_there():
    wing = tapered()
    start = closing.locate(wing, {"outboard": 120.0})
    deepest = bodies.deepest_offset(wing, start=start, below=3.0)
    assert bodies.has_room(wing, deepest, start=start) and not bodies.has_room(wing, deepest + 0.01, start=start)
    assert deepest < bodies.deepest_offset(wing, below=3.0)


@pytest.fixture(scope="module")
def waisted():
    """Thin at the root, thickest 110 mm out."""
    stations = np.arange(0.0, 201.0, 20.0)
    thick = lambda s: 0.7 + 0.9 * math.exp(-((s - 110) / 45) ** 2)  # noqa: E731
    return wing_of(straight(stations, chord=lambda s: 60.0, thick=thick))


def test_a_wing_thickest_mid_span_is_searched_along_the_span(waisted):
    assert not bodies.thins_outward(waisted, 0.0) and bodies.thins_outward(tapered(), 0.0)
    deepest = bodies.deepest_offset(waisted, below=2.9)
    assert deepest >= 2.4                            # the root alone has no room past about 2
    body = waisted.offset(deepest)
    closing.place([closing.Depth(waisted, deepest, body.end)])


def test_the_root_must_hold_the_offset_too(waisted):
    seam = closing.locate(waisted, {"outboard": 100.0})
    assert closing.fits_at(waisted, 3.0, seam) and not waisted.holds(waisted.planes[0], 3.0, 0.0)
    assert not bodies.has_room(waisted, 3.0, seam)


def test_a_depth_far_too_deep_is_refused_quickly(monkeypatch):
    wing, sections = tapered(), []
    real = offset.inner_section
    monkeypatch.setattr(offset, "inner_section", lambda *args, **more: sections.append(1) or real(*args, **more))
    text = bodies.build(wing, [6.0]).refused[6.0]
    assert "leaves no section in the centre plane. The deepest offset that works is" in text
    assert len(sections) < 40


def test_a_short_chord_is_held_to_the_outline_radius_too():
    # 22 mm of chord, thick enough for any of these depths: only the cap's outline is too tight
    wing = wing_of(straight((0.0, 30.0, 60.0), chord=lambda s: 22.0, thick=2.0))
    assert closing.fits_at(wing, 0.5, 0.0, outline=False) and not closing.fits_at(wing, 0.5, 0.0)
    assert closing.fits_at(wing, 0.5, 0.0, pinned=True)


def test_what_the_offset_has_to_say_is_passed_on(made, monkeypatch):
    wing, result = made
    assert all(body.notes == () for body in result.bodies.values())
    real = wing.offset
    monkeypatch.setattr(wing, "offset", lambda d: dataclasses.replace(real(d), notes=("At s01 a part is left out.",)))
    body = bodies.build(wing, [0.95], starts={0.95: {"outboard": 60.0}}).bodies[0.95]
    assert body.notes == ("At s01 a part is left out.",)


def test_a_pair_shares_its_start_and_keeps_its_gap(made):
    _, result = made
    shallow, deep = result.bodies[0.8], result.bodies[0.95]
    assert shallow.cap["start_mm"] == deep.cap["start_mm"]
    assert not shallow.cap["misses"] and not deep.cap["misses"]
    pair, = result.pairs
    assert pair["depths_mm"] == [0.8, 0.95] and pair["passes"] and pair["least_gap_in_caps_mm"] >= 0.149
    assert np.linalg.norm(shallow.tip - deep.tip) >= 0.149


def test_what_is_written_follows_the_proven_recipe(made):
    _, result = made
    for body in result.bodies.values():
        below = body.report["sections_below_cap"]
        assert [s["kind"] == "cap" for s in body.sections] == [False] * below + [True]          # one cap section
        assert 0 < body.sections[-1]["cap_s_mm"] <= 0.15 * body.cap["reach_mm"]
        for item in body.drawn:                                                  # halves joined at the nose and the tail
            assert np.array_equal(item["upper"][-1], item["lower"][0])
            assert np.array_equal(item["upper"][0], item["lower"][-1])
        assert len(body.guides) == 36 and not any(name.endswith(("_47p5", "_50", "_52p5")) for name in body.guides)
        for name, rows in body.guides.items():
            assert np.array_equal(rows[-1], body.tip)
            assert np.linalg.norm(np.diff(rows, axis=0), axis=1).min() >= 0.011
            for n, item in enumerate(body.drawn):                             # through a written point of each section
                both = np.vstack([item["upper"], item["lower"]])
                assert (both == rows[n]).all(axis=1).any(), (name, n)
        gated = [p for p in body.pairs if p["gated"]]
        assert len(gated) == 2 and {gated[0]["first"], gated[0]["second"]} == {f"{body.stem}_le", f"{body.stem}_te"}
        for pair in gated:                                                       # in line as SolidWorks draws them
            a, b = (inner._arrival(body.guides[pair[k]]) for k in ("first", "second"))
            assert offset._angle(a, -b) < 0.01
        assert body.report["guide_turn_near_tip"]["max_turn_deg"] <= 26.11
        # the rows past the ninth height close in by the ratio
        s = np.sqrt((body.tip - body.guides[f"{body.stem}_le"][-6:-2]) @ OUTBOARD / body.cap["reach_mm"])
        assert np.allclose(s[1:] / s[:-1], body.report["guide_row_ratio"], atol=2e-3)


def test_the_wall_holds_all_over(made):
    wing, result = made
    for d, body in result.bodies.items():
        dense = [inner._dense(item[side], 3) for item in body.drawn for side in ("upper", "lower")]
        guides = [inner._dense(rows, 5) for rows in body.guides.values()]
        assert (wing.skin.wall(np.vstack([*dense, *guides])) - d).min() >= -0.005
        cap = body.report["wall_error_in_cap"]
        assert cap["min_mm"] >= -0.005 and cap["max_mm"] > 0.05
        assert -0.005 <= body.report["wall_below_cap"]["min_mm"] <= body.report["wall_below_cap"]["max_mm"] <= 0.005


def measured(wing, body, wall=lambda points: 0.0, turn_limit=26.11, guides=None):
    """The failures bodies._measure finds in a made body, with wall(points) mm added to what the skin measures."""
    names = inner._guide_layout(body.stem, bodies.FRACTIONS, (None, None), False)[2]
    guides = guides or body.guides
    keyed = {key: guides[name] for key, (name, _) in names.items()}
    model = bodies._as_drawn(body.drawn, keyed, names, bodies.FRACTIONS, OUTBOARD)
    real = wing.skin.wall
    wing.skin.wall = lambda points: real(points) + wall(points)
    try:
        return bodies._measure(wing, body.d, body.sections, body.drawn, guides, model, body.tip,
                               body.report["sections_below_cap"], turn_limit, body.report["tangent_pairs"],
                               SimpleNamespace(up=OUTBOARD))[1]
    finally:
        del wing.skin.wall


def test_a_body_off_its_limits_is_named(made):
    wing, result = made
    body = result.bodies[0.95]
    start = np.array(body.cap["start_mm"]) @ OUTBOARD
    with bodies._minimum_step(1.01 * bodies.STEP_MM):
        assert measured(wing, body) == []
        # the wall: never thin, and thick only in the cap
        in_cap = lambda points: points @ OUTBOARD > start + 0.5  # noqa: E731
        thin = measured(wing, body, lambda points: -0.0062 * ~in_cap(points))
        assert len(thin) == 3 and all("under the depth" in text for text in thin)
        assert any("at the tip" in text for text in measured(wing, body, lambda points: -2.0 * (
            np.linalg.norm(points - body.tip, axis=1) < 1e-6)))
        assert any("on sections -0" in text for text in measured(wing, body, lambda points: -0.0062 * in_cap(points)))
        thick = measured(wing, body, lambda points: 0.0062 * ~in_cap(points))
        assert len(thick) == 3 and all("below the cap" in text and "over the depth" in text for text in thick)
        assert measured(wing, body, lambda points: 0.0062 * in_cap(points)) == []
        # the guides
        turn = body.report["guide_turn_near_tip"]["max_turn_deg"]
        assert any("deg near the tip" in text for text in measured(wing, body, turn_limit=turn - 0.01))
        name = f"{body.stem}_le"
        rows = body.guides[name]
        close = np.insert(rows, -3, rows[-4] + 0.009 * offset._unit(rows[-3] - rows[-4]), axis=0)
        assert any("rows 0.00900 mm apart" in text for text in measured(wing, body, guides={**body.guides, name: close}))
        shared = {**body.guides, name: np.vstack([body.guides[name][:-2], body.guides[f"{body.stem}_te"][-2:]])}
        assert any("share a row" in text for text in measured(wing, body, guides=shared))


def test_a_cap_out_of_the_true_section_is_refused(monkeypatch):
    wing = wing_of(straight((0.0, 40.0, 80.0, 120.0), camber=0.06, thick=0.6))
    monkeypatch.setattr(closing, "needs_camber", lambda *args: False)
    result = bodies.build(wing, [1.0], starts={1.0: {"outboard": 60.0}})
    assert "out of the true section" in result.refused[1.0] and "Depth is not the cause" in result.refused[1.0]


@pytest.mark.parametrize("turns, cut, chosen", [
    ({0.60: 26.11}, {}, 0.60), ({0.60: 27.0, 0.65: 26.0}, {}, 0.65), ({0.60: 27.0, 0.65: 28.0, 0.70: 25.0}, {}, 0.70),
    ({0.60: 36.0, 0.65: 35.0, 0.70: math.inf}, {0.65: 24.0}, 0.65),
    ({0.60: 36.0, 0.65: 35.0, 0.70: 29.0}, {0.65: 27.4, 0.60: 26.0}, 0.60),
    ({0.60: 36.0, 0.65: 35.0, 0.70: 29.0}, {0.65: 27.4, 0.60: 31.0, 0.70: 23.0}, 0.70),
    ({0.60: 36.0, 0.65: 35.0, 0.70: 29.0}, {0.65: 27.4, 0.60: 31.0, 0.70: 27.0}, 0.65)])
def test_the_proven_ratios_come_first_and_rows_are_dropped_last(turns, cut, chosen):
    # a KeyError here would be a ratio tried out of turn
    assert bodies._row_ratio(turns.__getitem__, cut.__getitem__, 26.11) == (chosen, turns)


def test_the_row_ratio_is_chosen_by_the_measured_turn(made):
    wing, _ = made
    pin = {0.95: {"outboard": 60.0}}
    build = lambda limit: bodies.build(wing, [0.95], starts=pin, turn_limit_deg=limit)  # noqa: E731
    report = build(90.0).bodies[0.95].report
    assert report["guide_row_ratio"] == 0.60 and report["guide_row_ratio_built_before"] and list(report["guide_turn_by_ratio_deg"]) == ["0.6"]
    first = report["guide_turn_by_ratio_deg"]["0.6"]
    report = build(first - 0.05).bodies[0.95].report
    assert report["guide_row_ratio"] == 0.65
    assert report["guide_turn_by_ratio_deg"]["0.65"] <= first - 0.05 < report["guide_turn_by_ratio_deg"]["0.6"]
    assert "deg near the tip, over 1" in build(1.0).refused[0.95]


def test_rounded_noses_are_reported_by_region_and_only_thicken_the_wall():
    wing = tapered()
    body = bodies.build(wing, [0.95], starts={0.95: {"outboard": 60.0}}, nose_radius=0.2).bodies[0.95]
    regions = body.report["nose_rounding"]["by_region"]
    assert body.report["nose_rounding"]["radius_mm"] == 0.2 and set(regions) == {"wing", "closing cap"}
    assert all(0.01 < r["extra_wall_mm"] < 0.4 and r["nose_moved_aft_mm"] > 0.01 for r in regions.values())
    dense = np.vstack([inner._dense(item[s], 3) for item in body.drawn[:-1] for s in ("upper", "lower")])
    error = wing.skin.wall(dense) - 0.95
    assert error.min() >= -0.005 and error.max() == pytest.approx(regions["wing"]["extra_wall_mm"], abs=0.002)


def test_a_blunt_inner_trailing_edge_is_refused_naming_where_it_is_sharp():
    wing = wing_of(straight((0.0, 30.0, 60.0, 90.0), strip=1.5))
    text = bodies.build(wing, [0.2], starts={0.2: {"outboard": 40.0}}).refused[0.2]
    assert text.startswith("0.2 mm: At 0.2 mm the inner trailing edge would be blunt") and "Depth" not in text
    sharp = float(text.split("It is sharp from ")[1].split(" mm")[0])
    assert 0.3 < sharp < 1.5
    assert wing.station(1, sharp)["blunt"] is False and wing.station(1, sharp - 0.03)["blunt"] is True


def test_a_blunt_edge_costs_no_other_depth_at_its_default_start():
    wing = wing_of(straight((0.0, 30.0, 60.0, 90.0), strip=1.5))
    result = bodies.build(wing, [0.2, 1.0])
    assert list(result.bodies) == [1.0] and list(result.refused) == [0.2]
    assert "the inner trailing edge would be blunt" in result.refused[0.2] and "sharp from 0.87 mm" in result.refused[0.2]


def test_an_edge_blunt_only_further_out_is_found_up_to_the_caps_end():
    # sharp at the root, and open from the third station out
    wing = wing_of(straight(np.arange(0.0, 121.0, 20.0), strip=lambda s: 0.0 if s < 40.0 else 1.5))
    body = wing.offset(0.3)
    assert [s["blunt"] for s in body.sections] == [False] * 2 + [True] * (len(body.sections) - 2)
    depth = closing.Depth(wing, 0.3, body.end)
    blunt = lambda start, reach: bodies._blunt_sections(body, depth, (  # noqa: E731
        start, None, {0.3: {"reach_mm": reach}}, False))
    assert not blunt(0.2, 10.0)
    found = blunt(0.2, 45.0)                               # from 4 to 49 mm out: one station and the top of the cap
    assert found[0]["name"] == "s02" and len(found) > 1 and all(s["blunt"] for s in found)
    text = bodies.build(wing, [0.3]).refused[0.3]
    assert "the inner trailing edge would be blunt" in text and "It is sharp from" in text


def test_a_pair_goes_on_without_the_body_whose_edge_is_blunt(monkeypatch):
    wing, placed = unmade(monkeypatch), []

    def place(depths, *args, **more):
        placed.append([depth.d for depth in depths])
        return 1.0, None, {depth.d: {} for depth in depths}, False

    def blunt(wing, d, sections):
        error = bodies.BluntEdge("blunt")
        error.depth_mm = d
        return error

    monkeypatch.setattr(closing, "place", place)
    monkeypatch.setattr(bodies, "_blunt_sections", lambda body, *args: [1] if body.d == 1.5 else [])
    monkeypatch.setattr(bodies, "_blunt", blunt)
    monkeypatch.setattr(bodies, "_close", lambda wing, body, depth, *args: SimpleNamespace(d=depth.d, notes=()))
    result = bodies.build(wing, [1.5, 1.65], pairs=[(1.5, 1.65)])
    assert placed == [[1.5, 1.65], [1.65]] and result.refused == {1.5: "1.5 mm: blunt."}
    assert result.bodies[1.65].notes == () and not result.pairs


def test_the_depth_an_edge_is_sharp_from_is_that_of_the_last_station_to_close():
    # a little narrower on the thick outer half, but the skins meet at a wider angle there, so it closes later
    wing = wing_of(straight(np.arange(0.0, 121.0, 20.0), strip=lambda s: 1.08 if s < 70.0 else 1.0,
                            thick=lambda s: 0.6 if s < 70.0 else 1.6))
    text = bodies.build(wing, [0.2], starts={0.2: {"outboard": 90.0}}).refused[0.2]
    sharp = round(100 * float(text.split("It is sharp from ")[1].split(" mm")[0]))
    blunt = lambda steps: [k for k in (0, 4, 5, 6) if wing.station(k, steps / 100)["blunt"]]  # noqa: E731
    assert blunt(sharp) == [] and blunt(sharp - 2) and 0 not in blunt(sharp - 2)
    # the root alone is enough to refuse it, and the depth named is still the last station's
    assert f"sharp from {sharp / 100:.2f} mm" in bodies.build(wing, [0.2]).refused[0.2]


def test_an_edge_that_never_closes_is_not_called_sharp():
    # a wedge, thickest at its edge: the edge is the last of it to go
    wing = wing_of(straight((0.0, 30.0, 60.0, 90.0), strip=2.0, thick=0.02))
    assert wing.station(0, 0.9)["blunt"] and wing.station(0, 1.2) is None
    assert bodies._sharp_from(wing, wing.planes[1], 1.0, 0.3) is None
    text = bodies.build(wing, [0.3]).refused[0.3]
    assert "The offset runs out before that edge is sharp" in text and "sharp from" not in text


def test_no_depth_with_a_blunt_edge_is_named():
    # a cap has room to 0.6 mm or so, but the edge is blunt to about 1 mm
    wing = wing_of(straight((0.0, 30.0, 60.0, 90.0), chord=lambda s: 60.0, strip=2.0, thick=0.2))
    result = bodies.build(wing, [1.1])
    assert bodies.has_room(wing, 0.4) and not bodies.works(wing, 0.4)
    assert result.deepest[1.1] is None and "a sharp trailing edge either" in result.refused[1.1]


# ---------------------------------------------------------------- fixes after review
def test_a_refusal_says_once_what_the_cap_misses():
    body = Stub(lambda z: 60.0, lambda z: 0.9, 20.0)
    with pytest.raises(offset.OffsetRefusal) as refusal:
        closing.place([body])
    assert str(refusal.value) == ("No cap start on the wing works. At the lowest, it is 0.90 mm thick at the start, under "
                                  "1, and the cap would end 1.00 mm past where the offset runs out")
    with pytest.raises(offset.OffsetRefusal, match="At the lowest, at 1 mm deep it is .* runs out; at 1.2 mm deep it"):
        closing.place([body, Stub(lambda z: 60.0, lambda z: 0.8, 20.0, 1.2)])
    assert body.judge(body.wing.plane_at(20.5))["misses"] == ["the offset runs out 0.50 mm below the start"]


def test_guides_that_turn_too_far_do_not_hold(made):
    wing, result = made
    body = result.bodies[0.8]
    depth, cap = closing.Depth(wing, 0.8, wing.offset(0.8).end), body.cap
    placed = cap["start_position"], None, {0.8: {"reach_mm": cap["reach_mm"]}}, False
    hold = lambda limit: bodies._guides_hold(placed, [depth], bodies.FRACTIONS, limit)  # noqa: E731
    with bodies._minimum_step(1.01 * bodies.STEP_MM):
        turn = body.report["guide_turn_by_ratio_deg"]["0.6"]
        assert hold(turn + 0.01) and hold(turn - 0.05)           # at 0.60, then at 0.65, whose guides turn less
        assert not hold(5.0)


@pytest.mark.parametrize("start, seam, holds, found", [
    (100.0, 0.0, lambda z: z <= 20.0, 20.0), (64.3, 35.4, lambda z: z <= 37.0, 37.0),
    (100.0, 0.0, lambda z: z <= inner.REFINE_MIN_GAP_MM + 2e-6, inner.REFINE_MIN_GAP_MM), (437.0, 100.0, lambda z: 160.0 <= z <= 200.0, 200.0),
    (100.0, 0.0, lambda z: 70.0 <= z <= 78.0, 78.0)])
def test_the_whole_way_down_is_searched_for_guides_drawn_as_built(start, seam, holds, found):
    depth = SimpleNamespace(position=float, length=float)
    at = lambda z: (z, None, {1.0: {"misses": []}}, False)  # noqa: E731
    placed = bodies._as_built(at(start), at, lambda p: holds(p[0]), depth, seam, lambda m: None)
    assert placed[0] == pytest.approx(found, abs=0.011) and holds(placed[0])
    told = placed[2][1.0]
    assert told["guides_as_built"] is True
    assert told["start_moved_in_mm"] == start - placed[0] and told["start_moved_from_position"] == start


@pytest.mark.parametrize("moved, reach, far", [(0.0, 5.0, False), (9.9, 5.0, False), (10.1, 5.0, True), (14.0, 15.0, False),
                                               (15.1, 15.0, True)])
def test_a_start_is_moved_far_past_10_mm_and_past_the_caps_reach(moved, reach, far):
    assert bodies.moved_far({"start_moved_in_mm": moved, "reach_mm": reach}) is far
    assert not bodies.moved_far({"reach_mm": reach})                      # a pinned start is never moved


def test_a_cap_may_start_on_the_top_seam_itself():
    # a start found at the seam, a rounding of its position under it, is not below it
    body = Stub(lambda z: 60.0, lambda z: 5.0, 100.0)
    assert closing.place([body], start=60.0 - 1e-13, seam=60.0)[2][1.0]["misses"] == []


def test_a_cap_is_moved_inboard_until_its_guides_are_drawn_as_built():
    depth = SimpleNamespace(position=float, length=float)
    measures = lambda: {1.0: {"misses": []}}  # noqa: E731
    place_at = lambda position: (position, None, measures(), False)  # noqa: E731
    tried = []
    holds = lambda found: tried.append(found[0]) or found[0] <= 80.3  # noqa: E731
    first = (81.83, None, measures(), False)
    start, _, found, _ = bodies._as_built(first, place_at, holds, depth, None, lambda m: None)
    assert 80.29 <= start <= 80.3 and found[1.0]["guides_as_built"] is True
    assert tried[:3] == [81.83, 81.58, 81.33]
    # a start that misses another condition is passed over
    start = bodies._as_built((81.83, None, measures(), False), lambda p: (p, None, {1.0: {"misses": ["thin"] if p > 79.0
                             else []}}, False), holds, depth, None, lambda m: None)[0]
    assert 78.99 <= start <= 79.0
    # none does: the four conditions' start, flagged
    start, _, found, _ = bodies._as_built((81.83, None, measures(), False), place_at, lambda found: False, depth, 75.0,
                                          lambda m: None)
    assert start == 81.83 and found[1.0]["guides_as_built"] is False and found[1.0]["start_moved_in_mm"] == 0.0


def test_the_default_start_draws_its_guides_as_built(made):
    _, result = made
    for body in result.bodies.values():
        assert body.cap["guides_as_built"] is True and body.report["guide_row_ratio"] in (0.60, 0.65)
        assert not body.report["last_rows_dropped"]
        assert body.report["guides_off_the_cap"]["max_mm"] > 1e-4


def test_camber_is_judged_up_the_whole_cap():
    # plain at the start, hollow from 10 mm up
    body = Stub(lambda z: 60.0, lambda z: 2.0, 130.0, camber=lambda z: 0.06 if z > 60.0 else 0.0)
    assert closing.needs_camber([body], body.wing.plane_at(55.0))
    assert closing.stands_out(body.rows(body.wing.plane_at(55.0), [0.0])[0], False) <= closing.CONTAIN_MM


def test_the_quick_check_leaves_room_under_the_end():
    wing = wing_of(straight((0.0, 50.0, 100.0), chord=lambda s: 60.0))
    depth = closing.Depth(wing, 1.0, wing.last)
    reach = 0.35 * closing._frame2(depth._sample(1.0))[3]
    last = 50.0 * wing._limit(1.0) - reach - 0.3                  # mm out at which the cap's end is 0.3 under run-out
    assert closing.fits_at(wing, 1.0, (last - 0.05) / 50.0, outline=False)
    assert not closing.fits_at(wing, 1.0, (last + 0.1) / 50.0, outline=False)


def test_an_arc_whose_disc_leaves_the_section_is_refused(creased, monkeypatch):
    _, sharp = creased
    # the crossing an aft part of the skins would give: its disc stands across the section
    monkeypatch.setattr(offset, "_segment_crossings", lambda a, b, same=False: [(2, len(a) - 4, 0.0, 0.0)])
    with pytest.raises(rounding.RoundingRefusal, match="does not fit the inner nose"):
        rounding.round_nose(sharp, 3.8)


def test_a_nose_radius_that_does_not_fit_is_the_reason_given():
    wing = tapered()
    result = bodies.build(wing, [2.0], nose_radius=3.0)
    assert "A nose radius of 3 mm does not fit" in result.refused[2.0]
    assert result.deepest[2.0] != bodies.deepest_offset(wing, below=2.0)


def test_a_wall_bent_by_the_cap_gets_a_station_and_is_measured_again(made, monkeypatch):
    wing, result = made
    real, calls = bodies._measure, []

    def measure(*args):
        report, failures, bad = real(*args)
        calls.append(len(args[2]))
        if len(calls) == 1:                      # as if the cap section had bent the last gap below it
            return report, ["wall on between sections below the cap 0.0052 mm over the depth"], [args[7] - 2]
        return report, failures, bad

    monkeypatch.setattr(bodies, "_measure", measure)
    body = bodies.build(wing, [0.95], starts={0.95: {"outboard": 60.0}}).bodies[0.95]
    assert calls[1] == calls[0] + 1 and body.report["sections_below_cap"] == calls[0]
