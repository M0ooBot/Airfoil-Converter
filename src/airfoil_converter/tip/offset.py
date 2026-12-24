"""The true inward offset of a wing's outer skin in one plane, and the distance from any point to that skin.

The skin (WingPatch, on a RowSurface) is a surface through every point of the wing's sections. Every point index of the
sections is joined along the span by a natural cubic spline through that index's points, parametrised by chord length:
at a guide fraction this is the guide curve SolidWorks draws. Between sections the skin at a common spanwise parameter
sigma (station number, each row's chord length mapped linearly within a station gap) is the natural cubic through the
rows' points there, by chord length: at a station it is the section curve SolidWorks draws through its rows. A blunt
trailing-edge strip is the straight line between the two corners, along the span.

The inner section in a plane is the set of points in that plane at distance d from the skin: every skin point is moved d
along its inward normal, the spanwise position of its foot is solved so the moved point lies in the plane, and the upper
and lower offset curves are trimmed where they cross (a sharp inner trailing edge, a creased nose). row_skin puts these
sections together into a body and closing ends it in a cap. Nothing here touches SolidWorks.
"""

from __future__ import annotations

import math

import numpy as np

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


# ---------------------------------------------------------------- the outer skin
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
        lo, hi = -0.5, patch.surface.K - 1.0 - 1e-9
        if side == 2:
            t = q

            def frame(s, pick=slice(None)):
                return patch.strip_frame(q[pick], s)
        else:
            t = patch.branch_t(side, q)

            def frame(s, pick=slice(None)):
                return patch.frame(t[pick], s)

        def g(s, pick=slice(None)):
            e = frame(s, pick)
            return (e["X"] + d * e["N"] - plane.origin) @ plane.n

        s0 = np.full(len(q), self.start)
        s, miss = _secant(g, s0, s0 + (1e-3 if self.start < hi - 1e-3 else -1e-3), lo, hi)
        lost = np.flatnonzero(miss > PLANE_MISS_LIMIT_MM)
        if len(lost):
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
        # a parameter at its bound that would step out of it is held there, and the other solved for alone: clipping the
        # step of both would stop short of the nearest point along that edge
        held_a = ((a[idx] <= alo) & (ga > 0)) | ((a[idx] >= ahi) & (ga < 0))
        held_b = ((b[idx] <= blo) & (gb > 0)) | ((b[idx] >= bhi) & (gb < 0))
        da = np.where(held_a, 0.0, np.where(held_b, -ga / haa, -(hbb * ga - hab * gb) / det))
        db = np.where(held_b, 0.0, np.where(held_a, -gb / hbb, -(haa * gb - hab * ga) / det))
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
    """The distance to a wing's whole outer skin, blunt strip included. row_skin.RowSkin makes one: wing (a WingPatch),
    the cloud of samples that seeds the searches with its labels (patch, row, sigma) and tree, the ends of the span
    (root_sigma, seam_sigma), and cap.chord, which way is aft."""

    WING_UPPER, WING_STRIP, WING_LOWER = 0, 3, 5
    ROW_SPACING = 2.0           # rows between two samples that each seed a search (distance)

    # each patch as (a, b) -> X, Xa, Xb, Xaa, Xab, Xbb
    def _wing_eval(self, t, sigma):
        e = self.wing.surface.evaluate(t, sigma)
        return e["X"], e["Xt"], e["Xs"], e["Xtt"], e["Xts"], e["Xss"]

    def _wing_strip(self, lam, sigma):
        surface = self.wing.surface
        P, Ps, Pss = surface.rows_at(sigma, which=[0, surface.M - 1])
        l = lam[:, None]
        X = (1 - l) * P[:, 0] + l * P[:, 1]
        return (X, P[:, 1] - P[:, 0], (1 - l) * Ps[:, 0] + l * Ps[:, 1], np.zeros_like(X), Ps[:, 1] - Ps[:, 0],
                (1 - l) * Pss[:, 0] + l * Pss[:, 1])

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
        wing_bounds = ((0.0, M - 1.0), (self.root_sigma, self.seam_sigma))
        specs = {
            self.WING_UPPER: (self._wing_eval, wing_bounds),
            self.WING_LOWER: (self._wing_eval, wing_bounds),
            self.WING_STRIP: (self._wing_strip, ((0.0, 1.0), (self.root_sigma, self.seam_sigma))),
        }
        labels = self.labels[near]                               # (N, k, 3)
        # Seeds: the nearest sample, then each nearer sample of another patch or more than two rows from every seed
        # taken; the distance can have more than one local minimum round a nose whose radius is about d.
        spacing = np.where(np.isin(labels[..., 0], (self.WING_UPPER, self.WING_LOWER)), self.ROW_SPACING, 0.25)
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
            rows, ranks = np.nonzero(chosen & (labels[..., 0] == kind))
            for lo in range(0, len(rows), chunk):
                r, k = rows[lo:lo + chunk], ranks[lo:lo + chunk]
                a, b, dist, X = _station_foot(evaluate, points[r], labels[r, k, 1], labels[r, k, 2], bounds)
                for n in range(len(r)):   # a point may have several seeds in one batch
                    if dist[n] < best[r[n]]:
                        best[r[n]], patch[r[n]], foot[r[n]] = dist[n], kind, X[n]
                        params[r[n]] = a[n], b[n]
        sign = np.ones(len(points))
        sel = (patch == self.WING_UPPER) | (patch == self.WING_LOWER)
        if sel.any():
            normal = self.wing.frame(params[sel, 0], params[sel, 1])["N"]
            sign[sel] = np.where(((points[sel] - foot[sel]) * normal).sum(1) >= 0, 1.0, -1.0)
        sel = patch == self.WING_STRIP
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
    """Every outer row."""
    q = np.arange(patch.nose_at + 1) / patch.nose_at
    return q, q


# An offset point counts as clear of the rest of the skin down to this much under d, and as nearly clear, within a hair
# of it, down to NEARLY_CLEAR_MM under. A piece between two different crossings that comes within FOLD_NEAR_MM of d
# everywhere is sampled more closely before it is dropped.
VALID_TOLERANCE_MM = 1e-7
NEARLY_CLEAR_MM = 5e-4
FOLD_NEAR_MM = 1e-2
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

    def clear(points):
        """Which points are clear of the rest of the skin, which are within a hair of it, and which are near it."""
        wall = skin.distance(points)["distance"]
        return wall >= d - valid_tolerance, wall >= d - NEARLY_CLEAR_MM, wall >= d - FOLD_NEAR_MM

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
    base_clear, base_nearly, base_near = clear(pts3)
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
    # no crossing found, so a piece mostly clear and nowhere short by more than a hair is kept too. So is a piece
    # nowhere short by more than a hair that runs between two different crossings (through): where the skin is about
    # as round as d along a stretch, the offset there lies within rounding of the wall and most of its points may read
    # short. A loop, whose two ends are one crossing, still needs most of its points clear.
    cuts = sorted(nodes)
    spans = list(zip(cuts, cuts[1:] + [cuts[0] + n])) if cuts else [(0, n)]
    # A piece with no point inside is measured at its middle. It takes two crossings within about 1e-5 mm on one skin,
    # as where a blunt edge is just closing. No test turns on the answer: where such pieces were found, the section
    # came out the same with them kept or dropped.
    bare = [m for m, (lo, hi) in enumerate(spans) if hi - lo < 2]
    middles = [0.5 * (pts3[spans[m][0] % n] + pts3[spans[m][1] % n]) for m in bare]
    known = np.array([base.get(w, -1) for w in where])
    fresh = np.flatnonzero(known < 0)
    is_clear, nearly, near = base_clear[known], base_nearly[known], base_near[known]
    if len(fresh) + len(bare):
        fresh_clear, fresh_nearly, fresh_near = clear(np.vstack([pts3[fresh], *middles]))
        is_clear[fresh], nearly[fresh], near[fresh] = (fresh_clear[:len(fresh)], fresh_nearly[:len(fresh)],
                                                       fresh_near[:len(fresh)])
    kept, folds = [], []
    for m, (lo, hi) in enumerate(spans):
        inside = np.arange(lo + 1, hi) % n
        ok, close, by = is_clear[inside], nearly[inside], near[inside]
        if m in bare:
            at = len(fresh) + bare.index(m)
            ok, close = fresh_clear[at:at + 1], fresh_nearly[at:at + 1]
        through = m not in bare and nodes.get(lo % n) != hi % n
        if np.all(close) and (np.all(ok) or np.mean(ok) > 0.5 or through):
            kept.append((lo, hi))
        elif (np.mean(ok) > 0.5 or (through and np.all(by))) and m not in bare:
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
