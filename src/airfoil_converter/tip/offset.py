"""Inward offset of a round-capped wing: the inner body's sections, tip point and wall readings.

Every cross-section of the outer tip bundle, wing and cap alike, is treated as a rib and offset by the true 3D
distance d to the outer skin, as the Wing tab offsets a wing (designer, 2026-12-07). Nothing here touches SolidWorks.

The outer skin model
--------------------
- **Wing** (the bundle's wing stations): the surface SolidWorks draws through sections and guides, taken as
  *dense guides*. Every point index of the written sections (build_law places every section on the same chord
  stations, so index i is the same chord station on every section) is joined along the span by a natural cubic
  spline through that index's points on every section, wing and cap, parametrised by chord length: at a guide
  fraction this is the guide curve SolidWorks draws. Between sections the skin at a common spanwise parameter
  sigma (station number, each row's chord length mapped linearly within a station gap) is the natural cubic through
  the rows' points there, by chord length: at a station it is the section curve SolidWorks draws through its rows.
- **Cap** (the bundle's cap stations): the outer cap law itself (MorphLaw.evaluate, analytic), as the spec asks.
- **Blunt trailing-edge strip**: the straight line between the two corners, along the span.

The inner section in a station plane is the set of points in that plane at distance d from the skin: every skin
point is moved d along its inward normal, the spanwise position of its foot is solved so the moved point lies in the
plane, and the upper and lower offset curves are trimmed where they cross (a sharp inner trailing edge, a creased
nose). The inner tip point is the outermost point of the inner body along the cap span: the plane in which the upper
and lower offsets of the cap last meet.
"""

from __future__ import annotations

import math

import numpy as np

from .guides import to_direction, to_part

# SolidWorks built a blunt cap only with a strip of at least this fraction of the attachment chord (Wing Builder
# flared wing, "Why 0.6 mm"): a blunt inner body whose strip at the cap attachment is narrower is refused.
STRIP_MIN_FRACTION = 0.006
# An offset point is used only if, moved d along the normal of its foot, it lands within this of its plane (the
# foot's spanwise solve converged, not stopped at the end of the skin).
PLANE_MISS_LIMIT_MM = 1e-6


# ---------------------------------------------------------------- batched natural cubic splines
def natural_second(T, Y):
    """Second derivatives of the natural cubic splines through Y (B, M, D) at knots T (B, M)."""
    T = np.asarray(T, float)
    Y = np.asarray(Y, float)
    B, M = T.shape
    h = np.diff(T, axis=1)                                   # (B, M-1)
    out = np.zeros_like(Y)
    if M < 3:
        return out
    slope = np.diff(Y, axis=1) / h[..., None]
    rhs = 6.0 * (slope[:, 1:] - slope[:, :-1])               # (B, M-2, D)
    a = h[:, :-1].copy()                                      # sub
    b = 2.0 * (h[:, :-1] + h[:, 1:])                          # diag
    c = h[:, 1:].copy()                                       # super
    n = M - 2
    cp = np.empty((B, n))
    dp = np.empty_like(rhs)
    cp[:, 0] = c[:, 0] / b[:, 0]
    dp[:, 0] = rhs[:, 0] / b[:, 0, None]
    for i in range(1, n):
        m = b[:, i] - a[:, i] * cp[:, i - 1]
        cp[:, i] = c[:, i] / m
        dp[:, i] = (rhs[:, i] - a[:, i, None] * dp[:, i - 1]) / m[:, None]
    x = np.empty_like(rhs)
    x[:, -1] = dp[:, -1]
    for i in range(n - 2, -1, -1):
        x[:, i] = dp[:, i] - cp[:, i, None] * x[:, i + 1]
    out[:, 1:-1] = x
    return out


def _cubic(y0, y1, m0, m1, h, f):
    """Value, d/dT and d2/dT2 on one natural-cubic segment of length h at fraction f (all broadcast)."""
    A, Bf = 1.0 - f, f
    value = A * y0 + Bf * y1 + ((A**3 - A) * m0 + (Bf**3 - Bf) * m1) * h * h / 6.0
    first = (y1 - y0) / h + (-(3 * A * A - 1) * m0 + (3 * Bf * Bf - 1) * m1) * h / 6.0
    second = A * m0 + Bf * m1
    return value, first, second


def chord_knots(points):
    """Chord-length knots along axis -2 of points (..., M, 3)."""
    steps = np.linalg.norm(np.diff(points, axis=-2), axis=-1)
    return np.concatenate([np.zeros(steps.shape[:-1] + (1,)), np.cumsum(steps, axis=-1)], axis=-1)


class RowSurface:
    """The dense-guide model of a skin drawn through K sections of M points each (see the module notes).

    sigma runs 0 .. K - 1 (station numbers); t runs 0 .. M - 1 (point index along each section).
    """

    def __init__(self, points):
        pts = np.asarray(points, float)                       # (K, M, 3)
        if pts.ndim != 3 or pts.shape[0] < 2 or pts.shape[1] < 3:
            raise ValueError("A row surface needs at least two sections of three points")
        self.points = pts
        self.K, self.M = pts.shape[:2]
        rows = np.swapaxes(pts, 0, 1)                         # (M, K, 3)
        self.knots = chord_knots(rows)                        # (M, K)
        if np.any(np.diff(self.knots, axis=1) <= 0):
            raise ValueError("Two successive sections share a point")
        self.rows = rows
        self.second = natural_second(self.knots, rows)        # (M, K, 3)

    def rows_at(self, sigma, which=slice(None)):
        """Every row's point and first and second sigma derivatives at each sigma: (N, M, 3) each."""
        sigma = np.atleast_1d(np.asarray(sigma, float))
        k = np.clip(np.floor(sigma).astype(int), 0, self.K - 2)
        f = (sigma - k)[:, None, None]
        kn = self.knots[which]
        rows, second = self.rows[which], self.second[which]
        h = (kn[:, k + 1] - kn[:, k]).T[..., None]            # (N, M, 1)
        y0, y1 = np.swapaxes(rows[:, k], 0, 1), np.swapaxes(rows[:, k + 1], 0, 1)
        m0, m1 = np.swapaxes(second[:, k], 0, 1), np.swapaxes(second[:, k + 1], 0, 1)
        value, first, curvature = _cubic(y0, y1, m0, m1, h, f)
        return value, first * h, curvature * h * h

    def points_at(self, sigma):
        """Every row's point at each sigma: rows_at's first answer alone."""
        k = np.clip(np.floor(sigma).astype(int), 0, self.K - 2)
        B = (sigma - k)[:, None]
        A = 1.0 - B
        h = (self.knots[:, k + 1] - self.knots[:, k]).T
        rows = A[..., None] * np.swapaxes(self.rows[:, k], 0, 1) + B[..., None] * np.swapaxes(self.rows[:, k + 1], 0, 1)
        return rows + ((A**3 - A) * h * h / 6.0)[..., None] * np.swapaxes(self.second[:, k], 0, 1) + (
            (B**3 - B) * h * h / 6.0)[..., None] * np.swapaxes(self.second[:, k + 1], 0, 1)

    def _rows_near(self, sigma, take):
        """rows_at for the rows take[n] of each sigma[n] only: (N, width, 3) each, the same numbers."""
        k = np.clip(np.floor(sigma).astype(int), 0, self.K - 2)
        f = (sigma - k)[:, None, None]
        k = k[:, None]
        h = (self.knots[take, k + 1] - self.knots[take, k])[..., None]
        value, first, curvature = _cubic(self.rows[take, k], self.rows[take, k + 1],
                                         self.second[take, k], self.second[take, k + 1], h, f)
        return value, first * h, curvature * h * h

    # A section's natural cubic is solved on this many points either side of the query only: the influence of a
    # point falls by about 0.27 per point along a cubic spline, so 12 leave about 1e-7 of it.
    WINDOW = 12

    def evaluate(self, t, sigma):
        """X and its t, sigma derivatives (first and second) at each (t, sigma): dict of (N, 3).

        X_sigma and its derivatives are exact up to a component along the section tangent X_t (the chord-length
        parametrisation of the section moves with sigma), which changes neither the normal nor a foot point.
        The section spline is solved on a window of rows round t (natural at the section's own ends).
        """
        t = np.atleast_1d(np.asarray(t, float))
        sigma = np.atleast_1d(np.asarray(sigma, float))
        width = min(2 * self.WINDOW + 2, self.M)
        i0 = np.clip(np.floor(t).astype(int) - self.WINDOW, 0, self.M - width)
        take = i0[:, None] + np.arange(width)
        # only the rows inside each point's window: all M of them for every point took gigabytes on a winglet
        data = np.concatenate(self._rows_near(sigma, take), axis=-1)  # (N, width, 9)
        T = chord_knots(data[..., :3])
        second = natural_second(T, data)
        i = np.clip(np.floor(t).astype(int), 0, self.M - 2) - i0
        t = t - i0
        f = (t - i)[:, None]
        n = np.arange(len(t))
        h = (T[n, i + 1] - T[n, i])[:, None]
        value, first, curv = _cubic(data[n, i], data[n, i + 1], second[n, i], second[n, i + 1], h, f)
        return {
            "X": value[:, :3], "Xt": first[:, :3] * h, "Xtt": curv[:, :3] * h * h,
            "Xs": value[:, 3:6], "Xts": first[:, 3:6] * h, "Xss": value[:, 6:9],
        }

    def section(self, sigma):
        """Points, chord-length knots and spline second derivatives of the section at one sigma."""
        P, _, _ = self.rows_at([sigma])
        T = chord_knots(P)
        return P[0], T[0], natural_second(T, P)[0]

    def sample(self, sigma, t):
        """Points at many t on the one section at sigma."""
        P, T, second = self.section(sigma)
        t = np.asarray(t, float)
        i = np.clip(np.floor(t).astype(int), 0, self.M - 2)
        f = (t - i)[:, None]
        h = (T[i + 1] - T[i])[:, None]
        return _cubic(P[i], P[i + 1], second[i], second[i + 1], h, f)[0]


def _unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


class OffsetRefusal(ValueError):
    """The inner body cannot be made as asked; the message says why."""


# ---------------------------------------------------------------- the outer skin's two patches
class WingPatch:
    """The outer wing's dense-guide model with its inward normal."""

    def __init__(self, sections, nose_at):
        self.surface = RowSurface(sections)
        self.nose_at = int(nose_at)
        M = self.surface.M
        probe = self.surface.evaluate([self.nose_at / 2.0], [0.5])
        other = self.surface.evaluate([M - 1 - self.nose_at / 2.0], [0.5])["X"]
        n = np.cross(probe["Xt"], probe["Xs"])
        self.sign = 1.0 if float(((other - probe["X"]) * n).sum()) > 0 else -1.0

    def branch_t(self, side, q):
        """Point index for a branch parameter q (0 at the nose, 1 at the trailing edge; side 0 upper)."""
        q = np.asarray(q, float)
        M = self.surface.M
        return self.nose_at * (1.0 - q) if side == 0 else self.nose_at + q * (M - 1 - self.nose_at)

    def frame(self, t, sigma):
        e = self.surface.evaluate(t, sigma)
        n = np.cross(e["Xt"], e["Xs"])
        e["N"] = self.sign * _unit(n)
        return e

    def strip_frame(self, lam, sigma):
        """The blunt trailing-edge strip, a straight line from the upper corner (lam 0) to the lower (lam 1)."""
        lam = np.atleast_1d(np.asarray(lam, float))
        sigma = np.atleast_1d(np.asarray(sigma, float))
        M = self.surface.M
        P, Ps, _ = self.surface.rows_at(sigma, which=[0, M - 1, self.nose_at])
        l = lam[:, None]
        X = (1 - l) * P[:, 0] + l * P[:, 1]
        along = (1 - l) * Ps[:, 0] + l * Ps[:, 1]
        n = np.cross(P[:, 1] - P[:, 0], along)
        shut = ~n.any(axis=1)                  # the edge is sharp here: no strip to stand square to, so face forward
        if shut.any():
            ahead, t = P[shut, 2] - X[shut], _unit(along[shut])
            n[shut] = ahead - (ahead * t).sum(1)[:, None] * t
        n = _unit(n)
        inward = np.sign(((P[:, 2] - X) * n).sum(1))[:, None]
        return {"X": X, "N": inward * n}


class CapPatch:
    """The outer cap law in part coordinates with its inward normal, one sign per skin."""

    def __init__(self, law):
        self.law = _quick(law)
        law = self.law
        self.matrix = np.asarray(law.source.frame["matrix"], float)
        self.span = to_direction(law, law.span)
        self.chord = to_direction(law, law.chord)
        self.up = to_direction(law, law.up)
        self.nose = to_part(law, law.nose)
        self.reach = float(law.reach)
        self.skins = (law.upper, law.lower)
        self.sign = {}
        for side, skin in enumerate(self.skins):
            e = self.evaluate(side, [0.5], [0.0])
            other = self.evaluate(1 - side, [0.5], [0.0])["X"]
            n = np.cross(e["Xu"], e["Xs"])
            self.sign[side] = 1.0 if float(((other - e["X"]) * n).sum()) > 0 else -1.0

    def evaluate(self, side, u, s):
        u, s = np.broadcast_arrays(np.atleast_1d(np.asarray(u, float)), np.atleast_1d(np.asarray(s, float)))
        e = self.law.evaluate(self.skins[side], np.clip(u, 0.0, 1.0), np.clip(s, 0.0, self.reach))
        rot = self.matrix.T
        return {"X": to_part(self.law, e["P"]), "Xu": e["Pu"] @ rot, "Xs": e["Ps"] @ rot,
                "Xuu": e["Puu"] @ rot, "Xus": e["Pus"] @ rot, "Xss": e["Pss"] @ rot}

    def frame(self, side, u, s):
        e = self.evaluate(side, u, s)
        n = np.cross(e["Xu"], e["Xs"])
        e["N"] = self.sign[side] * _unit(n)
        return e

    def strip_frame(self, lam, s):
        """The blunt strip between the two skins' trailing-edge corners (u = 1), upper (lam 0) to lower (lam 1)."""
        lam = np.atleast_1d(np.asarray(lam, float))
        a = self.evaluate(0, np.ones_like(lam), s)
        b = self.evaluate(1, np.ones_like(lam), s)
        l = lam[:, None]
        X = (1 - l) * a["X"] + l * b["X"]
        n = _unit(np.cross(b["X"] - a["X"], (1 - l) * a["Xs"] + l * b["Xs"]))
        inward = -np.sign(n @ self.chord)[:, None]          # the strip faces aft; inside is forward of it
        return {"X": X, "N": inward * n}


def _quick(law):
    """A copy of the law whose span-to-parameter inversion reuses its sliced grids.

    MorphLaw._side_parameter slices its 400001-point inversion grid on every call; the copy runs the same
    arithmetic on slices made once, so it returns the same numbers, several times faster per call.
    """
    import copy

    quick = copy.copy(law)
    le_s, le_u = law._spu[law._le_side], law._uu[law._le_side]
    te_s, te_u = law._spu[law._te_side][::-1], law._uu[law._te_side][::-1]

    def side_parameter(s, side):
        if side == 0:
            u = np.interp(s, le_s, le_u)
            lo, hi = 0.0, quick.tip_parameter
        else:
            u = np.interp(s, te_s, te_u)
            lo, hi = quick.tip_parameter, 1.0
        for _ in range(4):
            d = np.polyval(quick._dsp, u)
            ok = np.abs(d) > 1e-9
            u = np.where(ok, u - (np.polyval(quick._span_poly, u) - s) / np.where(ok, d, 1), u)
            u = np.clip(u, lo, hi)
        return u

    quick._side_parameter = side_parameter
    return quick


# ---------------------------------------------------------------- one plane's inner offset
class Plane:
    """A section plane: origin, chord axis a, up axis b (unit, perpendicular), normal a x b."""

    def __init__(self, origin, a, b):
        self.origin = np.asarray(origin, float)
        self.a = _unit(np.asarray(a, float))
        b = np.asarray(b, float)
        b = b - (b @ self.a) * self.a
        self.b = _unit(b)
        self.n = np.cross(self.a, self.b)

    def to_2d(self, points):
        rel = np.asarray(points, float) - self.origin
        return np.stack([rel @ self.a, rel @ self.b], axis=-1)

    def to_3d(self, points2):
        p = np.asarray(points2, float)
        return self.origin + p[..., :1] * self.a + p[..., 1:2] * self.b


def _secant(g, s0, s1, lo, hi, tol=1e-12, iterations=60):
    """Vectorised secant search for g(s) = 0 from two starts, kept within [lo, hi]."""
    f0, f1 = g(s0), g(s1)
    for _ in range(iterations):
        denom = f1 - f0
        step = np.where(np.abs(denom) > 0, f1 * (s1 - s0) / np.where(np.abs(denom) > 0, denom, 1.0), 0.0)
        s2 = np.clip(s1 - step, lo, hi)
        # a point held at a bound, or no longer moving, is as solved as it will get
        moving = np.abs(s2 - s1) > 1e-15 * (hi - lo)
        s0, f0, s1 = s1, f1, s2
        f1 = g(s1)
        if np.all((np.abs(f1) < tol) | ~moving):
            break
    return s1, np.abs(f1)


def _bracketed(g, s, miss, start, lo, hi, reach=3.0, step=0.125):
    """Solve again the searches that _secant lost, as it can in a tight bend: bisect the change of sign of g nearest
    start, within reach stations. One with no change of sign there keeps what it had."""
    at = np.clip(start + np.arange(-reach, reach + step, step), lo, hi)
    values = np.array([g(np.full(len(s), x)) for x in at])                      # (steps, searches)
    change = (values[:-1] < 0) != (values[1:] < 0)
    away = np.where(change, np.abs(0.5 * (at[:-1] + at[1:]) - start)[:, None], np.inf)
    k = away.argmin(axis=0)
    found = np.isfinite(away.min(axis=0))
    a, b, n = at[k], at[k + 1], np.arange(len(s))
    below = values[k, n] < 0
    for _ in range(60):
        mid = 0.5 * (a + b)
        same = (g(mid) < 0) == below
        a, b = np.where(same, mid, a), np.where(same, b, mid)
    mid = 0.5 * (a + b)
    return np.where(found, mid, s), np.where(found, np.abs(g(mid)), miss)


class Branch:
    """One skin's inward offset in a plane, as a function of q (0 nose, 1 trailing edge); side 2 is the blunt
    strip, q running from its upper corner to its lower."""

    def __init__(self, patch, side, plane, d, start):
        self.patch, self.side, self.plane, self.d, self.start = patch, side, plane, d, float(start)

    def at(self, q):
        q = np.atleast_1d(np.asarray(q, float))
        plane, d, patch, side = self.plane, self.d, self.patch, self.side
        if side == 2:
            t = q
            wing = isinstance(patch, WingPatch)
            lo, hi = (-0.5, patch.surface.K - 1.0 - 1e-9) if wing else (0.0, patch.reach * (1 - 1e-9))

            def frame(s, pick=slice(None)):
                return patch.strip_frame(q[pick], s)
        elif isinstance(patch, WingPatch):
            t = patch.branch_t(side, q)
            lo, hi = -0.5, patch.surface.K - 1.0 - 1e-9

            def frame(s, pick=slice(None)):
                return patch.frame(t[pick], s)
        else:
            t = q
            lo, hi = 0.0, patch.reach * (1 - 1e-9)

            def frame(s, pick=slice(None)):
                return patch.frame(side, q[pick], s)

        def g(s, pick=slice(None)):
            e = frame(s, pick)
            return (e["X"] + d * e["N"] - plane.origin) @ plane.n

        s0 = np.full(len(q), self.start)
        s, miss = _secant(g, s0, s0 + (1e-3 if self.start < hi - 1e-3 else -1e-3), lo, hi)
        lost = np.flatnonzero(miss > PLANE_MISS_LIMIT_MM)
        if len(lost) and isinstance(patch, WingPatch):
            s[lost], miss[lost] = _bracketed(lambda x: g(x, lost), s[lost], miss[lost], self.start, lo, hi)
        e = frame(s)
        point = e["X"] + d * e["N"]
        point = point - np.outer((point - plane.origin) @ plane.n, plane.n)
        return {"q": q, "t": t, "s": s, "miss": miss, "point": point, "xy": plane.to_2d(point),
                "foot": e["X"], "normal": e["N"]}


# ---------------------------------------------------------------- distance to a skin
def _newton_foot(evaluate, p, a, b, bounds, iterations=50):
    """Closest points on a two-parameter patch from seeds (a, b): Newton on half the squared distance.

    evaluate(a, b) returns X, Xa, Xb, Xaa, Xab, Xbb. Steps fall back to Gauss-Newton where the Hessian is not
    positive definite, and are kept in bounds.
    """
    (alo, ahi), (blo, bhi) = bounds
    a, b = a.astype(float).copy(), b.astype(float).copy()
    active = np.ones(len(a), bool)
    held = [np.array(v) for v in evaluate(a, b)]          # the patch at each point's (a, b), kept as they move
    for _ in range(iterations):
        if not active.any():
            break
        idx = np.flatnonzero(active)
        X, Xa, Xb, Xaa, Xab, Xbb = (v[idx] for v in held)
        r = X - p[idx]
        F = (r * r).sum(1)
        ga, gb = (r * Xa).sum(1), (r * Xb).sum(1)
        gaa, gbb, gab = (Xa * Xa).sum(1), (Xb * Xb).sum(1), (Xa * Xb).sum(1)
        haa, hab, hbb = gaa + (r * Xaa).sum(1), gab + (r * Xab).sum(1), gbb + (r * Xbb).sum(1)
        det = haa * hbb - hab * hab
        bad = (det <= 1e-12 * gaa * gbb) | (haa <= 0) | (hbb <= 0)
        haa = np.where(bad, np.maximum(gaa * 1.01, 1e-300), haa)    # gaa is 0 on a strip that has shut
        hbb = np.where(bad, gbb * 1.01, hbb)
        hab = np.where(bad, gab, hab)
        det = haa * hbb - hab * hab
        da = -(hbb * ga - hab * gb) / det
        db = -(haa * gb - hab * ga) / det
        # backtrack until the distance does not grow: near a nose whose radius is about d the distance is
        # nearly flat along the section and a full step can land on a worse point
        # Gauss-Newton under-steps where the skin curves at about 1 / d: try long steps first there
        scale = np.where(bad, 16.0, 1.0)
        pending = np.ones(len(idx), bool)
        na, nb = a[idx].copy(), b[idx].copy()
        for _ in range(10):
            if not pending.any():
                break
            j = np.flatnonzero(pending)
            ta = np.clip(a[idx[j]] + scale[j] * da[j], alo, ahi)
            tb = np.clip(b[idx[j]] + scale[j] * db[j], blo, bhi)
            tried = evaluate(ta, tb)
            Ft = ((tried[0] - p[idx[j]]) ** 2).sum(1)
            ok = Ft <= F[j] * (1 + 1e-15) + 1e-300
            for v, new in zip(held, tried):
                v[idx[j[ok]]] = new[ok]
            na[j[ok]], nb[j[ok]] = ta[ok], tb[ok]
            pending[j[ok]] = False
            scale[j[~ok]] *= 0.5
        moved = np.abs(na - a[idx]) / (ahi - alo) + np.abs(nb - b[idx]) / (bhi - blo)
        a[idx], b[idx] = na, nb
        # done when the point stops moving or no step along the Newton direction lowers the distance
        active[idx[(moved < 1e-13) | pending]] = False
    return a, b, np.linalg.norm(held[0] - p, axis=1), held[0]


# A foot whose residual leans more than this (mm) along the surface is not a foot: the search stopped short.
FOOT_SLACK_MM = 1e-5


def _foot_slack(evaluate, p, a, b, bounds):
    """How far (mm) each residual leans along the surface at (a, b), counting nothing that points out of bounds."""
    X, Xa, Xb = evaluate(a, b)[:3]
    r = X - p
    lean = []
    for x, step, (lo, hi) in ((a, Xa, bounds[0]), (b, Xb, bounds[1])):
        g = (r * step).sum(1) / np.maximum(np.linalg.norm(step, axis=1), 1e-300)
        lean.append(np.where(((x <= lo) & (g > 0)) | ((x >= hi) & (g < 0)), 0.0, g))
    return np.hypot(*lean)


def _station_foot(evaluate, p, a, b, bounds):
    """_newton_foot on a patch whose second parameter is the station number (RowSurface).

    The skin is smooth across a station but its parameter is not: where two gaps differ (80 mm against 2 mm) the
    derivative along the span jumps by their ratio, and a search can stop at the station, short of the foot, so the
    wall reads thick. A search that stopped short is run again inside each station gap round it, where the
    parameter is smooth, and the least distance is kept.
    """
    a, b, dist, X = _newton_foot(evaluate, p, a, b, bounds)
    short = np.flatnonzero(_foot_slack(evaluate, p, a, b, bounds) > FOOT_SLACK_MM)
    if not len(short):
        return a, b, dist, X
    near = np.round(b[short])
    blo, bhi = bounds[1]
    for shift in (-2, -1, 0, 1):
        lows = np.maximum(near + shift, blo)
        highs = np.minimum(near + shift + 1, bhi)
        for lo in np.unique(lows[highs > lows]):
            here = (lows == lo) & (highs > lows)
            rows, hi = short[here], float(highs[here][0])
            for seed in (0.05, 0.5, 0.95):
                a2, b2, d2, X2 = _newton_foot(evaluate, p[rows], a[rows], np.full(len(rows), lo + seed * (hi - lo)),
                                              (bounds[0], (float(lo), hi)))
                better = d2 < dist[rows]
                a[rows[better]], b[rows[better]] = a2[better], b2[better]
                dist[rows[better]], X[rows[better]] = d2[better], X2[better]
    return a, b, dist, X


class OuterSkin:
    """The whole outer skin: the wing model up to the seam, the cap law past it, and any blunt strip."""

    WING_UPPER, CAP_UPPER, CAP_LOWER, WING_STRIP, CAP_STRIP, WING_LOWER = range(6)
    ROW_SPACING = 2.0           # rows between two samples that each seed a search (distance)

    def __init__(self, wing, seam_sigma, cap, blunt, root_sigma=-0.5):
        self.wing, self.cap, self.blunt = wing, cap, bool(blunt)
        self.seam_sigma, self.root_sigma = float(seam_sigma), float(root_sigma)
        surface = wing.surface
        M = surface.M
        clouds, labels = [], []
        # wing: sigma about every 0.5 mm of span, every row
        sigmas = []
        for k in range(int(round(self.seam_sigma))):
            gap = float(np.linalg.norm(surface.points[k + 1, wing.nose_at] - surface.points[k, wing.nose_at]))
            n = max(2, int(math.ceil(gap / 0.5)))
            sigmas.append(k + np.arange(n) / n)
        sigmas = np.r_[np.concatenate(sigmas), self.seam_sigma]
        rows = np.arange(M, dtype=float)
        for s in sigmas:
            clouds.append(surface.sample(s, rows))
            labels.append(np.column_stack([np.where(rows <= wing.nose_at, self.WING_UPPER, self.WING_LOWER),
                                           rows, np.full(M, s)]))
        # cap: both skins, u by 1 / 600, s by about 0.05 mm
        u = np.linspace(0.0, 1.0, 601)
        ss = np.linspace(0.0, cap.reach * (1 - 1e-6), max(50, int(math.ceil(cap.reach / 0.05))))
        U, S = np.meshgrid(u, ss)
        for side in (0, 1):
            clouds.append(cap.evaluate(side, U.ravel(), S.ravel())["X"])
            labels.append(np.column_stack([np.full(U.size, self.CAP_UPPER + side), U.ravel(), S.ravel()]))
        if self.blunt:
            lam = np.linspace(0.0, 1.0, 9)
            corners = surface.rows_at(sigmas, which=[0, M - 1])[0]
            cu = cap.evaluate(0, np.ones_like(ss), ss)["X"]
            cl = cap.evaluate(1, np.ones_like(ss), ss)["X"]
            for l in lam:
                clouds.append((1 - l) * corners[:, 0] + l * corners[:, 1])
                labels.append(np.column_stack([np.full(len(sigmas), self.WING_STRIP), np.full(len(sigmas), l),
                                               sigmas]))
                clouds.append((1 - l) * cu + l * cl)
                labels.append(np.column_stack([np.full(len(ss), self.CAP_STRIP), np.full(len(ss), l), ss]))
        from scipy.spatial import cKDTree

        self.cloud = np.vstack(clouds)
        self.labels = np.vstack(labels)
        self.tree = cKDTree(self.cloud)

    # each patch as (a, b) -> X, Xa, Xb, Xaa, Xab, Xbb
    def _wing_eval(self, t, sigma):
        e = self.wing.surface.evaluate(t, sigma)
        return e["X"], e["Xt"], e["Xs"], e["Xtt"], e["Xts"], e["Xss"]

    def _cap_eval(self, side):
        def evaluate(u, s):
            e = self.cap.evaluate(side, u, s)
            return e["X"], e["Xu"], e["Xs"], e["Xuu"], e["Xus"], e["Xss"]
        return evaluate

    def _wing_strip(self, lam, sigma):
        surface = self.wing.surface
        P, Ps, Pss = surface.rows_at(sigma, which=[0, surface.M - 1])
        l = lam[:, None]
        X = (1 - l) * P[:, 0] + l * P[:, 1]
        return (X, P[:, 1] - P[:, 0], (1 - l) * Ps[:, 0] + l * Ps[:, 1], np.zeros_like(X), Ps[:, 1] - Ps[:, 0],
                (1 - l) * Pss[:, 0] + l * Pss[:, 1])

    def _cap_strip(self, lam, s):
        a = self.cap.evaluate(0, np.ones_like(s), s)
        b = self.cap.evaluate(1, np.ones_like(s), s)
        l = lam[:, None]
        X = (1 - l) * a["X"] + l * b["X"]
        return (X, b["X"] - a["X"], (1 - l) * a["Xs"] + l * b["Xs"], np.zeros_like(X), b["Xs"] - a["Xs"],
                (1 - l) * a["Xss"] + l * b["Xss"])

    def distance(self, points, chunk=8192, neighbours=24, seeds=4):
        """Each point's distance to the skin, signed positive inside, with the patch and foot of the nearest.

        The nearest cloud samples seed one Newton search on every patch (and wing skin) among them.
        """
        points = np.atleast_2d(np.asarray(points, float))
        gaps, near = self.tree.query(points, k=neighbours)
        M = self.wing.surface.M
        best = np.full(len(points), np.inf)
        patch = np.full(len(points), -1)
        foot = np.zeros_like(points)
        params = np.zeros((len(points), 2))
        reach = self.cap.reach * (1 - 1e-9)
        wing_bounds = ((0.0, M - 1.0), (self.root_sigma, self.seam_sigma))
        specs = {
            self.WING_UPPER: (self._wing_eval, wing_bounds),
            self.WING_LOWER: (self._wing_eval, wing_bounds),
            self.CAP_UPPER: (self._cap_eval(0), ((0.0, 1.0), (0.0, reach))),
            self.CAP_LOWER: (self._cap_eval(1), ((0.0, 1.0), (0.0, reach))),
            self.WING_STRIP: (self._wing_strip, ((0.0, 1.0), (self.root_sigma, self.seam_sigma))),
            self.CAP_STRIP: (self._cap_strip, ((0.0, 1.0), (0.0, reach))),
        }
        labels = self.labels[near]                               # (N, k, 3)
        # Seeds: the nearest sample, then each nearer sample of another patch or more than two rows (or 1 / 200
        # of u) from every seed taken; the distance can have more than one local minimum round a nose whose
        # radius is about d.
        spacing = np.where(np.isin(labels[..., 0], (self.WING_UPPER, self.WING_LOWER)), self.ROW_SPACING,
                           np.where(np.isin(labels[..., 0], (self.CAP_UPPER, self.CAP_LOWER)), 0.005, 0.25))
        chosen = np.zeros(labels.shape[:2], bool)
        chosen[:, 0] = True
        for rank in range(1, labels.shape[1]):
            far = np.ones(len(points), bool)
            for prev in range(rank):
                same = (labels[:, prev, 0] == labels[:, rank, 0]) & (
                    np.abs(labels[:, prev, 1] - labels[:, rank, 1]) <= spacing[:, rank])
                far &= ~(chosen[:, prev] & same)
            # a seed much further than the nearest sample cannot hold the nearest point
            chosen[:, rank] = far & (chosen[:, :rank].sum(1) < seeds) & (gaps[:, rank] <= gaps[:, 0] + 0.05)
        for kind, (evaluate, bounds) in specs.items():
            foot_of = _station_foot if kind in (self.WING_UPPER, self.WING_LOWER, self.WING_STRIP) else _newton_foot
            rows, ranks = np.nonzero(chosen & (labels[..., 0] == kind))
            for lo in range(0, len(rows), chunk):
                r, k = rows[lo:lo + chunk], ranks[lo:lo + chunk]
                a, b, dist, X = foot_of(evaluate, points[r], labels[r, k, 1], labels[r, k, 2], bounds)
                for n in range(len(r)):   # a point may have several seeds in one batch
                    if dist[n] < best[r[n]]:
                        best[r[n]], patch[r[n]], foot[r[n]] = dist[n], kind, X[n]
                        params[r[n]] = a[n], b[n]
        sign = np.ones(len(points))
        for kind in (self.WING_UPPER, self.WING_LOWER, self.CAP_UPPER, self.CAP_LOWER):
            sel = patch == kind
            if not sel.any():
                continue
            if kind in (self.WING_UPPER, self.WING_LOWER):
                e = self.wing.frame(params[sel, 0], params[sel, 1])
            else:
                e = self.cap.frame(kind - self.CAP_UPPER, params[sel, 0], params[sel, 1])
            sign[sel] = np.where(((points[sel] - foot[sel]) * e["N"]).sum(1) >= 0, 1.0, -1.0)
        for kind in (self.WING_STRIP, self.CAP_STRIP):
            sel = patch == kind
            if sel.any():
                # inside a strip means forward of it
                sign[sel] = np.where(((points[sel] - foot[sel]) @ self.cap.chord) <= 0, 1.0, -1.0)
        return {"distance": sign * best, "patch": patch, "params": params, "foot": foot}


def _segment_crossings(A, B, same=False):
    """All crossings between polylines A (n, 2) and B (m, 2): (i, j, a, b) with A[i] + a (A[i+1] - A[i]).

    With same, A and B are one polyline and each pair is reported once, adjacent segments skipped.
    """
    p, r = A[:-1], np.diff(A, axis=0)
    q, s = B[:-1], np.diff(B, axis=0)
    # bounding-box prefilter keeps this near linear for long polylines
    alo, ahi = np.minimum(A[:-1], A[1:]), np.maximum(A[:-1], A[1:])
    blo, bhi = np.minimum(B[:-1], B[1:]), np.maximum(B[:-1], B[1:])
    out = []
    step = 256
    for i0 in range(0, len(p), step):
        sl = slice(i0, i0 + step)
        overlap = ((alo[sl, None, :] <= bhi[None]) & (ahi[sl, None, :] >= blo[None])).all(-1)
        ii, jj = np.nonzero(overlap)
        ii = ii + i0
        if same:
            keep = jj > ii + 1
            ii, jj = ii[keep], jj[keep]
        if not len(ii):
            continue
        rr, ss = r[ii], s[jj]
        rxs = rr[:, 0] * ss[:, 1] - rr[:, 1] * ss[:, 0]
        qp = q[jj] - p[ii]
        with np.errstate(divide="ignore", invalid="ignore"):
            a = (qp[:, 0] * ss[:, 1] - qp[:, 1] * ss[:, 0]) / rxs
            b = (qp[:, 0] * rr[:, 1] - qp[:, 1] * rr[:, 0]) / rxs
        ok = (np.abs(rxs) > 0) & (a >= 0) & (a <= 1) & (b >= 0) & (b <= 1)
        out += [(int(x), int(y), float(u), float(v)) for x, y, u, v in zip(ii[ok], jj[ok], a[ok], b[ok])]
    return out


def _refine_crossing(first, second, ra, rb, rounds=4, samples=33):
    """Narrow a crossing between two branches (or one branch with itself) by resampling the q ranges ra and rb.

    Returns ((qa, qb), samples taken on each branch), or (None, ...) when the crossing slips away.
    """
    (lo_a, hi_a), (lo_b, hi_b) = ra, rb
    extra_a, extra_b = [], []
    found = None
    for _ in range(rounds):
        ga, gb = np.linspace(lo_a, hi_a, samples), np.linspace(lo_b, hi_b, samples)
        ea, eb = first.at(ga), second.at(gb)
        extra_a.append(ea["q"])
        extra_b.append(eb["q"])
        hits = _segment_crossings(ea["xy"], eb["xy"])
        if first is second:
            hits = [h for h in hits if abs((ga[h[0]] + h[2] * (ga[1] - ga[0])) - (gb[h[1]] + h[3] * (gb[1] - gb[0])))
                    > 1e-12]
        if not hits:
            break
        mid_a = 0.5 * (lo_a + hi_a)
        i, j, a, b = min(hits, key=lambda h: abs(ga[h[0]] + h[2] * (ga[1] - ga[0]) - mid_a))
        q_a = ga[i] + a * (ga[i + 1] - ga[i])
        q_b = gb[j] + b * (gb[j + 1] - gb[j])
        found = (q_a, q_b)
        wa, wb = (ga[1] - ga[0]), (gb[1] - gb[0])
        lo_a, hi_a = max(q_a - 1.5 * wa, 0.0), min(q_a + 1.5 * wa, 1.0)
        lo_b, hi_b = max(q_b - 1.5 * wb, 0.0), min(q_b + 1.5 * wb, 1.0)
    return found, extra_a, extra_b


def _angle(a, b):
    return math.degrees(math.atan2(float(np.linalg.norm(np.cross(a, b))), float(a @ b)))


def _corner(loop, k, reach=0.02):
    """The turn (deg) at loop point k, between chords reaching about reach mm back and ahead."""
    n = len(loop)
    steps = np.linalg.norm(np.diff(np.vstack([loop, loop[:1]]), axis=0), axis=1)

    def walk(direction):
        total, j = 0.0, k
        while total < reach:
            step = steps[j % n] if direction > 0 else steps[(j - 1) % n]
            j += direction
            total += step
            if abs(j - k) >= n // 4:
                break
        return loop[j % n]

    incoming = loop[k] - walk(-1)
    outgoing = walk(1) - loop[k]
    return {"xy": loop[k].tolist(), "turn_deg": _angle(np.r_[incoming, 0.0], np.r_[outgoing, 0.0])}


def _base_samples(patch):
    """Every outer row (wing) or 481 profile parameters (cap)."""
    if isinstance(patch, WingPatch):
        q = np.arange(patch.nose_at + 1) / patch.nose_at
    else:
        q = np.linspace(0.0, 1.0, 481)
    return q, q


# An offset point counts as clear of the rest of the skin down to this much under d, measured on the model it was
# offset from; measured across the seam on the other model (the wing model and the cap law it hands over to differ
# by a few 1e-4 mm round the seam), down to CROSS_MODEL_TOLERANCE_MM under.
VALID_TOLERANCE_MM = 1e-7
CROSS_MODEL_TOLERANCE_MM = 5e-4
# Samples between two points of an offset where it may fold back unseen (inner_section's refold). 9 were enough for
# every fold found on real airfoils, 5 were not; a second round was never needed.
FOLD_SAMPLES = 17
# Samples along a blunt outer trailing edge's strip.
STRIP_SAMPLES = 41


def inner_section(patch, plane, d, start, skin, samples=None, valid_tolerance=VALID_TOLERANCE_MM, refold=1):
    """The inner section in one plane, or None when the plane holds none.

    The skins' offset curves are joined into one closed polyline (upper from its trailing edge to the nose, lower
    from the nose to its trailing edge, and for a blunt outer trailing edge the strip's offset back to the upper
    corner), split at every crossing, its own and between the pieces, and only the pieces no other part of the skin
    comes nearer than d to are kept, chained through the crossings: the trimming the Wing tab offset does.

    Returns the outline from the upper trailing-edge corner round the nose to the lower one (the same point at both
    ends when the inner trailing edge is sharp), in the plane's 2D coordinates and in 3D, which skin each point is
    on, every corner the trimming left (its turn angle, where it is and which skins meet there) and, for a blunt
    inner trailing edge, the strip's width. samples optionally gives the q values on the upper and lower skins.
    """
    if samples is None:
        samples = _base_samples(patch)
    qs = [np.asarray(samples[0], float), np.asarray(samples[1], float)]
    if skin.blunt:
        qs.append(np.linspace(0.0, 1.0, STRIP_SAMPLES))
    branches = [Branch(patch, side, plane, d, start) for side in range(len(qs))]
    reverse = (True, False, True)        # upper: trailing edge to nose; lower: nose to trailing edge; strip: lower up

    def chain(ev):
        parts = [(side, e, reverse[side]) for side, e in enumerate(ev)]
        xy = np.vstack([e["xy"][::-1] if r else e["xy"] for _, e, r in parts])
        pts = np.vstack([e["point"][::-1] if r else e["point"] for _, e, r in parts])
        where = [(side, q) for side, e, r in parts for q in (e["q"][::-1] if r else e["q"])]
        chain.miss = np.concatenate([e["miss"][::-1] if r else e["miss"] for _, e, r in parts])
        return xy, pts, where

    own = (OuterSkin.WING_UPPER, OuterSkin.WING_LOWER, OuterSkin.WING_STRIP) if isinstance(patch, WingPatch) \
        else (OuterSkin.CAP_UPPER, OuterSkin.CAP_LOWER, OuterSkin.CAP_STRIP)

    def clear(points):
        """Which points are clear of the rest of the skin, and which are within a hair of it."""
        measured = skin.distance(points)
        tolerance = np.where(np.isin(measured["patch"], own), valid_tolerance, CROSS_MODEL_TOLERANCE_MM)
        return measured["distance"] >= d - tolerance, measured["distance"] >= d - CROSS_MODEL_TOLERANCE_MM

    def crossings_of(xy, where):
        closed = np.vstack([xy, xy[:1]])
        n = len(xy)
        hits = []
        for i, j, a, b in _segment_crossings(closed, closed, same=True):
            if i == 0 and j == n - 1:
                continue                                    # neighbours across the closing segment
            if abs(i - j) <= 2 and (a > 1 - 1e-9 or a < 1e-9) and (b > 1 - 1e-9 or b < 1e-9):
                continue                                    # two skins starting at one nose point
            hits.append((i, j, a, b))
        return hits

    def q_range(where, i):
        n = len(where)
        (b0, q0), (b1, q1) = where[i], where[(i + 1) % n]
        if b0 != b1:
            return None
        lo, hi = min(q0, q1), max(q0, q1)
        width = hi - lo
        return b0, (max(lo - width, 0.0), min(hi + width, 1.0))

    ev = [b.at(q) for b, q in zip(branches, qs)]
    xy, pts3, where = chain(ev)
    base_clear, base_nearly = clear(pts3)
    base = {w: k for k, w in enumerate(where)}
    if not base_clear.any():
        return None
    n = len(xy)
    # only crossings next to a point worth keeping bound a kept piece; a cap section about 2 d thick can have its
    # offsets cross many times in what is trimmed away
    hits = [h for h in crossings_of(xy, where)
            if base_clear[[h[0], (h[0] + 1) % n, h[1], (h[1] + 1) % n]].any()]
    extras = [[] for _ in branches]
    found_crossings = []
    for i, j, a, b in hits:
        ri, rj = q_range(where, i), q_range(where, j)
        if ri is None or rj is None:
            continue
        found, xa, xb = _refine_crossing(branches[ri[0]], branches[rj[0]], ri[1], rj[1])
        if found is None:   # keep the crossing where the polyline found it
            found = (where[i][1] + a * (where[(i + 1) % n][1] - where[i][1]),
                     where[j][1] + b * (where[(j + 1) % n][1] - where[j][1]))
        extras[ri[0]] += xa
        extras[rj[0]] += xb
        here = branches[ri[0]].at([found[0]])["xy"][0]
        if any(np.linalg.norm(here - c[2]) < 1e-6 for c in found_crossings):
            continue   # one crossing found from two neighbouring segment pairs
        found_crossings.append(((ri[0], found[0]), (rj[0], found[1]), here))
    full = []
    for side in range(len(branches)):
        q = np.concatenate([qs[side]] + extras[side] + [np.array([c[k][1] for c in found_crossings
                                                                   if c[k][0] == side]) for k in (0, 1)])
        full.append(np.unique(q))
    ev = [b.at(q) for b, q in zip(branches, full)]
    xy, pts3, where = chain(ev)
    n = len(xy)
    position = {w: k for k, w in enumerate(where)}
    nodes = {}
    for (sa, qa), (sb, qb), _ in found_crossings:
        ka, kb = position[(sa, qa)], position[(sb, qb)]
        nodes[ka], nodes[kb] = kb, ka
    # pieces between nodes round the closed polyline; a piece is kept when every point inside it is at least d from
    # the rest of the skin. Where the nose is about as round as d its offset may fold back by less than a sample, with
    # no crossing found, so a piece mostly clear and nowhere short by more than a hair is kept too.
    cuts = sorted(nodes)
    spans = list(zip(cuts, cuts[1:] + [cuts[0] + n])) if cuts else [(0, n)]
    # A piece with no point inside is measured at its middle. It takes two crossings within about 1e-5 mm on one skin,
    # as where a blunt edge is just closing. No test turns on the answer: where such pieces were found, the section
    # came out the same with them kept or dropped.
    bare = [m for m, (lo, hi) in enumerate(spans) if hi - lo < 2]
    middles = [0.5 * (pts3[spans[m][0] % n] + pts3[spans[m][1] % n]) for m in bare]
    known = np.array([base.get(w, -1) for w in where])
    fresh = np.flatnonzero(known < 0)
    is_clear, nearly = base_clear[known], base_nearly[known]
    if len(fresh) + len(bare):
        fresh_clear, fresh_nearly = clear(np.vstack([pts3[fresh], *middles]))
        is_clear[fresh], nearly[fresh] = fresh_clear[:len(fresh)], fresh_nearly[:len(fresh)]
    kept, folds = [], []
    for m, (lo, hi) in enumerate(spans):
        inside = np.arange(lo + 1, hi) % n
        ok, close = is_clear[inside], nearly[inside]
        if m in bare:
            at = len(fresh) + bare.index(m)
            ok, close = fresh_clear[at:at + 1], fresh_nearly[at:at + 1]
        if np.all(close) and (np.all(ok) or np.mean(ok) > 0.5):
            kept.append((lo, hi))
        elif np.mean(ok) > 0.5 and m not in bare:
            folds.append(inside[~ok])
    if folds and refold:
        # A piece mostly clear but somewhere short: where a skin curves a little tighter than d away from the nose, its
        # own offset folds back between two samples and no crossing was seen there. Sample those places closely.
        closer = [qs[0], qs[1]]
        for k in np.concatenate(folds):
            side, _ = where[k]
            if side < 2:
                near = [where[(k + step) % n][1] for step in (-1, 0, 1) if where[(k + step) % n][0] == side]
                closer[side] = np.union1d(closer[side], np.linspace(min(near), max(near), FOLD_SAMPLES))
        return inner_section(patch, plane, d, start, skin, closer, valid_tolerance, refold - 1)
    if not kept:
        return None
    starts = {lo % n: (lo, hi) for lo, hi in kept}
    first = max(kept, key=lambda span: span[1] - span[0])
    order, k = [], first[0] % n
    for _ in range(len(kept) + 1):
        if k not in starts:
            break
        lo, hi = starts[k]
        order.append((lo, hi))
        k = nodes.get(hi % n, hi % n) if cuts else lo % n
        if k == first[0] % n:
            break
    if not order or (nodes.get(order[-1][1] % n, order[-1][1] % n) if cuts else order[0][0] % n) != first[0] % n:
        raise OffsetRefusal("The trimmed inner section does not close; the offsets cross in a way this cannot "
                            f"chain (pieces {spans}, crossings {sorted(nodes.items())}, walk {order})")
    idx = np.concatenate([np.arange(lo, hi) % n for lo, hi in order])
    plane_miss = float(chain.miss[idx].max())
    if plane_miss > PLANE_MISS_LIMIT_MM:
        raise OffsetRefusal(f"An inner section's offset points miss their plane by up to {plane_miss:.3g} mm (limit "
                            f"{PLANE_MISS_LIMIT_MM:g} mm): their feet ran off the end of the skin model")
    side = np.array([where[i][0] for i in idx])
    loop2, loop3 = xy[idx], pts3[idx]
    jumps = {int(np.flatnonzero(idx == (nodes[hi % n] if cuts else 0))[0]) for lo, hi in order if hi % n in nodes}
    corners = []
    for k in sorted(jumps):
        pair = {int(side[k - 1]), int(side[k])}
        corner = _corner(loop2, k)
        corner.update(xyz=loop3[k].tolist(), skins=sorted(pair), at=int(k))
        corners.append(corner)
    # rotate: start at the first upper-skin point after the run that closes the trailing edge
    if not (side == 0).any() or not (side == 1).any():
        raise OffsetRefusal("An inner section kept only one skin's offset")
    after = np.flatnonzero((side == 0) & (np.roll(side, 1) != 0))
    if len(after) != 1:
        raise OffsetRefusal("An inner section's upper skin comes back more than once")
    start = int(after[0])
    rot = np.r_[start:len(idx), 0:start]
    side, loop2, loop3 = side[rot], loop2[rot], loop3[rot]
    for corner in corners:
        corner["at"] = int(np.flatnonzero(rot == corner["at"])[0])
    blunt = bool((side == 2).any())
    if blunt:
        strip = np.flatnonzero(side == 2)
        if strip[0] != np.flatnonzero(side == 1)[-1] + 1 or strip[-1] != len(side) - 1:
            raise OffsetRefusal("An inner section's trailing-edge strip is not between its two skins")
        end = int(strip[0])          # the strip's first point is the lower corner, where the lower skin met it
        outline2, outline3, skins = loop2[:end + 1], loop3[:end + 1], side[:end + 1]
        skins = skins.copy()
        skins[-1] = 1
    else:
        if (side == 2).any() or np.flatnonzero(side == 1)[0] < np.flatnonzero(side == 0)[-1]:
            raise OffsetRefusal("An inner section's skins do not run upper then lower")
        outline2, outline3, skins = np.vstack([loop2, loop2[:1]]), np.vstack([loop3, loop3[:1]]), np.r_[side, 1]
    keep = np.r_[True, np.linalg.norm(np.diff(outline3, axis=0), axis=1) > 1e-9]
    if not keep[-1]:              # the closing point stays; the one it repeats goes
        last = np.flatnonzero(keep)[-1]
        keep[last], keep[-1] = False, True
    index = np.cumsum(keep) - 1
    outline2, outline3, skins = outline2[keep], outline3[keep], skins[keep]
    chord_ref = outline2[:, 0]
    nose_x = chord_ref.min()
    tail_x = chord_ref.max()
    for corner in corners:
        corner["at"] = int(index[min(corner["at"], len(index) - 1)])
        fraction = (corner["xy"][0] - nose_x) / max(tail_x - nose_x, 1e-300)
        corner["where"] = "tail" if 2 in corner["skins"] or fraction > 0.5 else "nose"
        corner["side"] = ("strip" if 2 in corner["skins"] else "upper" if corner["skins"] == [0]
                          else "lower" if corner["skins"] == [1] else "upper/lower")
    corners = [c for c in corners if c["at"] < len(outline2)]
    misses = plane_miss
    return {
        "blunt": blunt,
        "outline": outline2,
        "points": outline3,
        "skins": skins,
        "strip_mm": float(np.linalg.norm(outline3[0] - outline3[-1])) if blunt else 0.0,
        "lumps": len(kept) - len(order),        # separate pieces of the offset, past a waist, that are left out
        "corners": corners,
        "q_range": [(float(e["q"].min()), float(e["q"].max())) for e in ev[:2]],
        "plane_miss_mm": misses,
        "foot_span": (float(min(e["s"].min() for e in ev)), float(max(e["s"].max() for e in ev))),
    }


# ---------------------------------------------------------------- the whole inner body
# The tip plane is found to this span tolerance.
TIP_TOLERANCE_MM = 1e-7


def section_chord(outline):
    loop = np.asarray(outline, float)
    tail = loop[0]
    return float(np.linalg.norm(loop - tail, axis=1).max())


def cap_plane(cap, s):
    return Plane(cap.nose + s * cap.span, cap.chord, cap.up)


def _lens(cap, skin, d, s, window, samples=201):
    """Where the upper offset rises above the lower one in the cap plane at s, inside the q window, and clear of
    the rest of the skin: those offset points (3D) and the q range they span, or None."""
    plane = cap_plane(cap, s)
    q = np.linspace(window[0], window[1], samples)
    upper, lower = (Branch(cap, side, plane, d, s).at(q) for side in (0, 1))
    found = []
    for mine, other in ((upper, lower), (lower, upper)):
        order = np.argsort(other["xy"][:, 0])
        ox, oy = other["xy"][order, 0], other["xy"][order, 1]
        x, y = mine["xy"][:, 0], mine["xy"][:, 1]
        inside = (x >= ox[0]) & (x <= ox[-1])
        level = np.interp(x, ox, oy)
        above = inside & ((y > level) if mine is upper else (y < level)) & (mine["miss"] <= PLANE_MISS_LIMIT_MM)
        found.append(np.flatnonzero(above))
    picks = np.unique(np.concatenate(found))
    if not len(picks):
        return None
    points = np.vstack([upper["point"][found[0]], lower["point"][found[1]]])
    qs = np.r_[q[found[0]], q[found[1]]]
    measured = skin.distance(points)["distance"]
    clear = measured >= d - VALID_TOLERANCE_MM
    if not clear.any():
        return None
    return {"points": points[clear], "q": (float(qs[clear].min()), float(qs[clear].max())),
            "spacing": float(q[1] - q[0])}


def find_tip(cap, skin, d, s_in, s_out, tolerance=TIP_TOLERANCE_MM):
    """The outermost plane (along the cap span) that still holds an inner section, and the point it closes on.

    s_in holds a section and s_out none. Bisection between, on where the upper offset rises above the lower one
    clear of the rest of the skin, sampled ever more finely round the shrinking section; the tip point is the
    middle of what is left of it at the tolerance, and its distance to the skin is measured.
    """
    window = (0.0, 1.0)
    last = _lens(cap, skin, d, s_in, window, samples=961)
    if last is None:
        raise OffsetRefusal(f"No inner section at s = {s_in:.6g} mm to start the tip search from")
    lo, hi = s_in, s_out
    while hi - lo > tolerance:
        mid = 0.5 * (lo + hi)
        pad = 4 * last["spacing"]
        window = (max(last["q"][0] - pad, 0.0), min(last["q"][1] + pad, 1.0))
        found = _lens(cap, skin, d, mid, window)
        if found is None:
            hi = mid
        else:
            lo, last = mid, found
    points = last["points"]
    tip = 0.5 * (points.min(axis=0) + points.max(axis=0))
    plane = cap_plane(cap, lo)
    tip = plane.to_3d(plane.to_2d(tip))
    measured = skin.distance(tip[None])
    return {
        "s_mm": lo,
        "bracket_mm": [lo, hi],
        "xyz_mm": tip,
        "last_section_extent_mm": float(np.linalg.norm(points.max(axis=0) - points.min(axis=0))),
        "distance_to_outer_mm": float(measured["distance"][0]),
        "nearest_outer_patch": int(measured["patch"][0]),
    }


def te_sharp_offset(outline_2d, strip):
    """An in-plane estimate of the smallest offset that closes a blunt trailing edge of thickness strip.

    With the skins leaving the two corners at angles a and b off the chord, their offset lines meet each other on
    the strip's offset line when d (sec a - tan a + sec b - tan b) = strip. Used only to pick the sections that
    sharp_offset then solves in 3D.
    """
    loop = np.asarray(outline_2d, float)
    up = loop[1] - loop[0]
    low = loop[-2] - loop[-1]
    a = abs(math.atan2(up[1], -up[0]))
    b = abs(math.atan2(low[1], -low[0]))
    denom = (1 / math.cos(a) - math.tan(a)) + (1 / math.cos(b) - math.tan(b))
    return strip / denom


def te_is_sharp(patch, plane, d, start, skin):
    """Whether the inner trailing edge in this plane comes to a point at offset d: the upper and lower offsets
    cross aft of mid chord at a point no part of the skin, the strip included, comes nearer than d to."""
    q = np.linspace(0.5, 1.0, 101)
    upper, lower = Branch(patch, 0, plane, d, start), Branch(patch, 1, plane, d, start)
    eu, el = upper.at(q), lower.at(q)
    hits = _segment_crossings(eu["xy"], el["xy"])
    if not hits:
        return False
    i, j, a, b = max(hits, key=lambda h: h[0] + h[2])
    found, _, _ = _refine_crossing(upper, lower, (q[max(i - 1, 0)], q[min(i + 2, 100)]),
                                   (q[max(j - 1, 0)], q[min(j + 2, 100)]))
    qa = found[0] if found else q[i] + a * (q[i + 1] - q[i])
    point = upper.at([qa])["point"]
    return bool(skin.distance(point)["distance"][0] >= d - CROSS_MODEL_TOLERANCE_MM)


def sharp_offset(patch, plane, start, skin, d_blunt, tolerance=1e-5):
    """The smallest offset that gives a sharp inner trailing edge in this plane, by bisection on the 3D offset."""
    lo, hi = d_blunt, max(2 * d_blunt, 0.05)
    while not te_is_sharp(patch, plane, hi, start, skin):
        lo, hi = hi, 2 * hi
        if hi > 50:
            raise OffsetRefusal("No offset closes the inner trailing edge to a point")
    while hi - lo > tolerance:
        mid = 0.5 * (lo + hi)
        if te_is_sharp(patch, plane, mid, start, skin):
            hi = mid
        else:
            lo = mid
    return hi


# The outer cap stops its sections where its blunt strip narrows to this (layout.cap_profile_s); a blunt inner
# body stops its sections there too.
STRIP_END_MM = 0.011


def outer_model(law, outer_build, wing_count):
    placed = outer_build.sections
    points = np.array([section.points for section in placed])
    wing = WingPatch(points, (points.shape[1] - 1) // 2)
    cap = CapPatch(law)
    skin = OuterSkin(wing, wing_count - 1, cap, not law.sharp_trailing_edge)
    return wing, cap, skin


def section_in(plane, kind, start, d, model):
    wing, cap, skin = model
    return inner_section(wing if kind == "wing" else cap, plane, d, start, skin)


def inner_geometry(law, schedule, outer_build, wing_count, d, progress=None, model=None):
    """Every section of the outer bundle offset inward by d, and the inner tip point.

    Returns sections (each with its kind, outer station number, plane, outline, corners and strip), dropped
    (outer stations with no inner section, or a strip too narrow to write), the tip and the skin model. Raises
    OffsetRefusal when the wing has no inner section somewhere, or when the inner trailing edge stays blunt with
    a strip under STRIP_MIN_FRACTION of the inner attachment chord (naming the smallest offset, solved in 3D,
    that closes it), or when sharp and blunt inner trailing edges mix.
    """
    if not (isinstance(d, (int, float)) and math.isfinite(d) and d > 0):
        raise OffsetRefusal("The inward offset must be a finite distance above 0 mm")
    placed = outer_build.sections
    wing, cap, skin = model = model or outer_model(law, outer_build, wing_count)
    cap_s = list(schedule["cap_s_mm"])
    sections, dropped = [], []
    note = progress or (lambda message: None)
    for k, outer in enumerate(placed):
        plane = Plane(outer.origin, outer.u, outer.v)
        kind = "wing" if k < wing_count else "cap"
        s = None if kind == "wing" else float(cap_s[k - wing_count])
        result = section_in(plane, kind, float(k) if kind == "wing" else s, d, model)
        note(f"section {k + 1}/{len(placed)}")
        if result is None:
            if kind == "wing":
                raise OffsetRefusal(f"The wing has no inner section at station {k + 1} with an offset of {d:g} mm")
            dropped.append({"station": k + 1, "kind": kind, "cap_s_mm": s, "reason": "thinner than 2 d"})
            continue
        sections.append({"kind": kind, "station": k + 1, "cap_s_mm": s, "plane": plane,
                         "start": float(k) if kind == "wing" else s, **result})
    blunt = [section["blunt"] for section in sections]
    if any(blunt):
        seam = [section for section in sections if section["kind"] == "wing"][-1]
        chord = float(np.linalg.norm(seam["points"][0] - seam["points"][np.argmin(seam["outline"][:, 0])]))
        if not seam["blunt"] or seam["strip_mm"] < STRIP_MIN_FRACTION * chord:
            # solve the 3D offset that closes the trailing edge on the sections that look hardest to close
            estimates = []
            for section in sections:
                if section["blunt"]:
                    outline = section["plane"].to_2d(np.asarray(placed[section["station"] - 1].points))
                    estimates.append((te_sharp_offset(outline, float(np.linalg.norm(outline[0] - outline[-1]))),
                                      section))
            estimates.sort(key=lambda e: -e[0])
            solved = [(sharp_offset(wing if s["kind"] == "wing" else cap, s["plane"], s["start"], skin, d), s)
                      for _, s in estimates[:3]]
            need, worst = max(solved, key=lambda x: x[0])
            strip = seam["strip_mm"] if seam["blunt"] else 0.0
            raise OffsetRefusal(
                f"The inner trailing edge stays blunt with an offset of {d:g} mm: at the cap attachment its strip "
                f"is {strip:.4f} mm, {100 * strip / chord:.3f} % of the inner attachment chord {chord:.2f} mm "
                f"(SolidWorks has built a blunt cap only from {100 * STRIP_MIN_FRACTION:g} %). The smallest "
                f"offset that closes it to a point is {need:.4f} mm (solved in 3D at outer station "
                f"{worst['station']}).")
        # a blunt inner body: wing and cap sections blunt until the strip narrows to STRIP_END_MM, as the outer
        keep = []
        for section in sections:
            narrow = not section["blunt"] or section["strip_mm"] < STRIP_END_MM
            if narrow and section["kind"] == "wing":
                raise OffsetRefusal(f"The inner trailing edge closes at wing station {section['station']} but "
                                    "stays blunt elsewhere; sharp and blunt inner sections cannot be lofted together")
            if narrow or (keep and keep[-1] is None):
                dropped.append({"station": section["station"], "kind": section["kind"],
                                "cap_s_mm": section["cap_s_mm"],
                                "reason": f"inner strip under {STRIP_END_MM} mm, as the outer cap stops its sections"})
                keep.append(None)
            else:
                keep.append(section)
        sections = [section for section in keep if section is not None]
    if not any(section["kind"] == "cap" for section in sections):
        raise OffsetRefusal("No cap section keeps an inner section; the inner body would end at the seam")
    last = sections[-1]
    s_in = last["cap_s_mm"]
    beyond = [entry["cap_s_mm"] for entry in dropped
              if entry["reason"] == "thinner than 2 d" and entry["cap_s_mm"] > s_in]
    s_out = min(beyond) if beyond else cap.reach * (1 - 1e-9)
    tip = find_tip(cap, skin, d, s_in, s_out)
    note("tip found")
    return {"sections": sections, "dropped": dropped, "tip": tip, "skin": skin, "wing": wing, "cap": cap,
            "blunt": bool(sections[0]["blunt"])}
