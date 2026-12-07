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
# flared wing, "Why 0.6 mm"). Blunt inner trailing edges are refused here whatever their strip; the message says how
# the strip compares.
STRIP_MIN_FRACTION = 0.006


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
        P, Ps, Pss = self.rows_at(sigma)
        width = min(2 * self.WINDOW + 2, self.M)
        i0 = np.clip(np.floor(t).astype(int) - self.WINDOW, 0, self.M - width)
        take = i0[:, None] + np.arange(width)
        n = np.arange(len(t))[:, None]
        data = np.concatenate([P, Ps, Pss], axis=-1)[n, take]  # (N, width, 9)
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


class CapPatch:
    """The outer cap law in part coordinates with its inward normal, one sign per skin."""

    def __init__(self, law):
        self.law = law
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


class Branch:
    """One skin's inward offset in a plane, as a function of q (0 nose, 1 trailing edge)."""

    def __init__(self, patch, side, plane, d, start):
        self.patch, self.side, self.plane, self.d, self.start = patch, side, plane, d, float(start)

    def at(self, q):
        q = np.atleast_1d(np.asarray(q, float))
        plane, d, patch, side = self.plane, self.d, self.patch, self.side
        if isinstance(patch, WingPatch):
            t = patch.branch_t(side, q)
            lo, hi = -0.5, patch.surface.K - 1.0 - 1e-9

            def frame(s):
                return patch.frame(t, s)
        else:
            t = q
            lo, hi = 0.0, patch.reach * (1 - 1e-9)

            def frame(s):
                return patch.frame(side, q, s)

        def g(s):
            e = frame(s)
            return (e["X"] + d * e["N"] - plane.origin) @ plane.n

        s0 = np.full(len(q), self.start)
        s, miss = _secant(g, s0, s0 + (1e-3 if self.start < hi - 1e-3 else -1e-3), lo, hi)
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
    for _ in range(iterations):
        if not active.any():
            break
        idx = np.flatnonzero(active)
        X, Xa, Xb, Xaa, Xab, Xbb = evaluate(a[idx], b[idx])
        r = X - p[idx]
        F = (r * r).sum(1)
        ga, gb = (r * Xa).sum(1), (r * Xb).sum(1)
        gaa, gbb, gab = (Xa * Xa).sum(1), (Xb * Xb).sum(1), (Xa * Xb).sum(1)
        haa, hab, hbb = gaa + (r * Xaa).sum(1), gab + (r * Xab).sum(1), gbb + (r * Xbb).sum(1)
        det = haa * hbb - hab * hab
        bad = (det <= 1e-12 * gaa * gbb) | (haa <= 0) | (hbb <= 0)
        haa = np.where(bad, gaa * 1.01, haa)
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
            Ft = ((evaluate(ta, tb)[0] - p[idx[j]]) ** 2).sum(1)
            ok = Ft <= F[j] * (1 + 1e-15) + 1e-300
            na[j[ok]], nb[j[ok]] = ta[ok], tb[ok]
            pending[j[ok]] = False
            scale[j[~ok]] *= 0.5
        moved = np.abs(na - a[idx]) / (ahi - alo) + np.abs(nb - b[idx]) / (bhi - blo)
        a[idx], b[idx] = na, nb
        # done when the point stops moving or no step along the Newton direction lowers the distance
        active[idx[(moved < 1e-13) | pending]] = False
    X = evaluate(a, b)[0]
    return a, b, np.linalg.norm(X - p, axis=1), X


class OuterSkin:
    """The whole outer skin: the wing model up to the seam, the cap law past it, and any blunt strip."""

    WING_UPPER, CAP_UPPER, CAP_LOWER, WING_STRIP, CAP_STRIP, WING_LOWER = range(6)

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
        spacing = np.where(np.isin(labels[..., 0], (self.WING_UPPER, self.WING_LOWER)), 2.0,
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
            rows, ranks = np.nonzero(chosen & (labels[..., 0] == kind))
            for lo in range(0, len(rows), chunk):
                r, k = rows[lo:lo + chunk], ranks[lo:lo + chunk]
                a, b, dist, X = _newton_foot(evaluate, points[r], labels[r, k, 1], labels[r, k, 2], bounds)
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
# Points measured in each piece of the offset polyline to decide whether it is kept.
PIECE_PROBES = 9


def inner_section(patch, plane, d, start, skin, samples=None, valid_tolerance=VALID_TOLERANCE_MM):
    """The inner section in one plane, or None when the plane holds none.

    The two skins' offset curves are joined at the nose into one polyline (upper trailing edge round to lower),
    split at every crossing, its own and between the skins, and only the pieces no other part of the skin comes
    nearer than d to are kept, chained through the crossings: the trimming the Wing tab offset does. Returns the
    closed outline in the plane's 2D coordinates and in 3D, and every corner the trimming left (its turn angle).
    A blunt outer trailing edge whose offsets do not meet returns {"blunt": True, ...}.
    """
    if samples is None:
        samples = _base_samples(patch)
    branches = (Branch(patch, 0, plane, d, start), Branch(patch, 1, plane, d, start))
    qs = [np.asarray(s, float) for s in samples]
    ev = [b.at(q) for b, q in zip(branches, qs)]

    # one polyline: upper from the trailing edge to the nose, then lower from the nose to the trailing edge
    def chain(ev):
        xy = np.vstack([ev[0]["xy"][::-1], ev[1]["xy"]])
        where = [(0, q) for q in ev[0]["q"][::-1]] + [(1, q) for q in ev[1]["q"]]
        return xy, where

    xy, where = chain(ev)
    n0 = len(ev[0]["q"])
    hits = _segment_crossings(xy, xy, same=True)
    # the two branches start at one nose point: that join is not a crossing
    hits = [h for h in hits if not (h[0] == n0 - 2 and h[1] == n0 and h[2] > 1 - 1e-9 and h[3] < 1e-9)]

    def q_range(i):
        (b0, q0), (b1, q1) = where[i], where[i + 1]
        if b0 != b1:   # the join segment at the nose
            return None
        lo, hi = min(q0, q1), max(q0, q1)
        width = hi - lo
        return b0, (max(lo - width, 0.0), min(hi + width, 1.0))

    # A first pass on the base samples, the crossings where the polyline finds them: only crossings that bound a
    # piece worth keeping are refined (a cap section about 2 d thick can have its offsets cross many times).
    own = (OuterSkin.WING_UPPER, OuterSkin.WING_LOWER, OuterSkin.WING_STRIP) if isinstance(patch, WingPatch) \
        else (OuterSkin.CAP_UPPER, OuterSkin.CAP_LOWER, OuterSkin.CAP_STRIP)

    def clear(points):
        measured = skin.distance(points)
        tolerance = np.where(np.isin(measured["patch"], own), valid_tolerance, CROSS_MODEL_TOLERANCE_MM)
        return measured["distance"] >= d - tolerance

    base_clear = clear(np.vstack([ev[0]["point"][::-1], ev[1]["point"]]))
    if not base_clear.any():
        return None
    ends = sorted({i for h in hits for i in (h[0], h[1])})
    bounds = [0] + [e + 1 for e in ends] + [len(xy)]
    relevant = set()
    for lo, hi in zip(bounds, bounds[1:]):
        if hi > lo and base_clear[lo:hi].any():
            relevant.update({lo - 1, hi - 1})
    hits = [h for h in hits if h[0] in relevant or h[1] in relevant]
    extras = [[], []]
    crossings = []
    for i, j, a, b in hits:
        ri, rj = q_range(i), q_range(j)
        if ri is None or rj is None:
            continue
        found, xa, xb = _refine_crossing(branches[ri[0]], branches[rj[0]], ri[1], rj[1])
        if found is None:   # keep the crossing where the polyline found it
            found = (where[i][1] + a * (where[i + 1][1] - where[i][1]), where[j][1] + b * (where[j + 1][1] - where[j][1]))
        extras[ri[0]] += xa
        extras[rj[0]] += xb
        here = branches[ri[0]].at([found[0]])["xy"][0]
        if any(np.linalg.norm(here - seen) < 1e-6 for seen in [c[2] for c in crossings]):
            continue   # one crossing found from two neighbouring segment pairs
        crossings.append(((ri[0], found[0]), (rj[0], found[1]), here))
    # dense samples near every crossing, then the polyline again with each crossing as a node
    full = []
    for side in (0, 1):
        q = np.concatenate([qs[side]] + extras[side] + [np.array([c[k][1] for c in crossings if c[k][0] == side])
                                                         for k in (0, 1)])
        full.append(np.unique(q))
    ev = [b.at(q) for b, q in zip(branches, full)]
    xy, where = chain(ev)
    pts3 = np.vstack([ev[0]["point"][::-1], ev[1]["point"]])
    feet = np.vstack([ev[0]["foot"][::-1], ev[1]["foot"]])
    position = {w: k for k, w in enumerate(where)}
    nodes = {}
    crossings = [c[:2] for c in crossings]
    for (sa, qa), (sb, qb) in crossings:
        ka, kb = position[(sa, qa)], position[(sb, qb)]
        nodes[ka], nodes[kb] = kb, ka
    # pieces between nodes; a piece is kept when its points are at least d from the rest of the skin (a piece
    # changes over only at a crossing, so a few points inside it stand for it; the wall readings take them all)
    cuts = sorted(set(nodes) | {0, len(xy) - 1})
    probes, owner = [], []
    for n, (lo, hi) in enumerate(zip(cuts, cuts[1:])):
        inside = np.arange(lo + 1, hi)
        if len(inside) > PIECE_PROBES:
            inside = inside[np.linspace(0, len(inside) - 1, PIECE_PROBES).round().astype(int)]
        probes.append(pts3[inside] if len(inside) else (0.5 * (pts3[lo] + pts3[hi]))[None])
        owner += [n] * len(probes[-1])
    is_clear = clear(np.vstack(probes))
    owner = np.array(owner)
    pieces = [(lo, hi, bool(np.all(is_clear[owner == n]))) for n, (lo, hi) in enumerate(zip(cuts, cuts[1:]))]
    kept = [(lo, hi) for lo, hi, ok in pieces if ok]
    if not kept:
        return None
    # walk: from the kept piece holding the thickest point, follow the polyline, jumping at each crossing
    starts = {lo: hi for lo, hi in kept}
    first_piece = max(kept, key=lambda p: p[1] - p[0])
    order, k, guard = [], first_piece[0], 0
    while True:
        guard += 1
        if guard > len(kept) + 2 or k not in starts:
            break
        hi = starts[k]
        order.append((k, hi))
        k = nodes.get(hi, hi)
        if k == first_piece[0]:
            break
    closed = bool(order) and nodes.get(order[-1][1], order[-1][1]) == order[0][0]
    if not closed:
        if len(order) == 1 and order[0] == (0, len(xy) - 1) or (len(order) and order[-1][1] == len(xy) - 1):
            return {"blunt": True, "upper": ev[0], "lower": ev[1]}
        raise OffsetRefusal("The trimmed inner section does not close; the offsets cross in a way this cannot "
                            f"chain (pieces {pieces}, crossings {sorted(nodes.items())}, walk {order})")
    # put the loop in trailing-edge-first order: it starts at the crossing nearest the outer trailing edge
    idx = np.concatenate([np.arange(lo, hi) for lo, hi in order])
    # drop repeats (the nose join, crossings landing on samples) before measuring corners
    loop2, loop3, foot3 = xy[idx], pts3[idx], feet[idx]
    keep = np.linalg.norm(loop3 - np.roll(loop3, 1, axis=0), axis=1) > 1e-9
    loop2, loop3, foot3 = loop2[keep], loop3[keep], foot3[keep]
    jump_at = {int(np.argmin(np.linalg.norm(loop2 - xy[nodes[hi]], axis=1)))
               for lo, hi in order if hi in nodes}
    corners = [_corner(loop2, k) for k in sorted(jump_at)]
    tail = int(np.argmax(loop2[:, 0]))
    loop2, loop3, foot3 = (np.roll(v, -tail, axis=0) for v in (loop2, loop3, foot3))
    loop2, loop3, foot3 = (np.vstack([v, v[:1]]) for v in (loop2, loop3, foot3))
    # the upper skin first, as a section is written
    if loop2[1:len(loop2) // 2, 1].mean() < loop2[len(loop2) // 2:-1, 1].mean():
        loop2, loop3, foot3 = loop2[::-1], loop3[::-1], foot3[::-1]
    nose = int(np.argmin(loop2[:, 0]))
    for c in corners:
        c["where"] = ("nose" if abs(c["xy"][0] - loop2[nose, 0]) < 0.25 * (loop2[:, 0].max() - loop2[nose, 0])
                      else "tail" if c["xy"][0] > loop2[:, 0].max() - 0.25 * (loop2[:, 0].max() - loop2[nose, 0])
                      else "skin")
    misses = max(float(e["miss"].max()) for e in ev)
    return {
        "blunt": False,
        "outline": loop2,
        "points": loop3,
        "feet": foot3,
        "corners": corners,
        "plane_miss_mm": misses,
        "foot_span": (float(min(e["s"].min() for e in ev)), float(max(e["s"].max() for e in ev))),
    }


# ---------------------------------------------------------------- the whole inner body
# End sections follow the inner body's closing end down to this chord (a section's guide points 1 % of the chord
# apart must stay MIN_STEP apart), each this fraction of the last one's chord, at most END_SECTIONS of them.
END_CHORD_MIN_MM = 1.5
END_CHORD_RATIO = 0.6
END_SECTIONS = 8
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
        above = inside & ((y > level) if mine is upper else (y < level))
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
    """The smallest offset for which a blunt trailing edge of thickness strip closes to a sharp inner edge.

    In the section's plane, with the skins leaving the two corners at angles a and b off the chord, the skins'
    offset lines meet each other on the strip's offset line when d (sec a - tan a + sec b - tan b) = strip. An
    estimate in the plane; the skin's tilt out of it changes the 3D value slightly.
    """
    loop = np.asarray(outline_2d, float)
    up = loop[1] - loop[0]
    low = loop[-2] - loop[-1]
    a = abs(math.atan2(up[1], -up[0]))
    b = abs(math.atan2(low[1], -low[0]))
    denom = (1 / math.cos(a) - math.tan(a)) + (1 / math.cos(b) - math.tan(b))
    return strip / denom


def inner_geometry(law, schedule, outer_build, wing_count, d, progress=None):
    """Every inner section of the outer bundle's sections offset by d, the end sections and the inner tip point.

    Returns a dict: sections (each with its kind, outer station number, plane, outline and corners), dropped
    (outer stations with no inner section), tip, and the skin model used. Raises OffsetRefusal for a blunt inner
    trailing edge, naming the smallest offset that gives a sharp one.
    """
    if not (isinstance(d, (int, float)) and math.isfinite(d) and d > 0):
        raise OffsetRefusal("The inward offset must be a finite distance above 0 mm")
    placed = outer_build.sections
    points = np.array([section.points for section in placed])
    nose_at = (points.shape[1] - 1) // 2
    wing = WingPatch(points, nose_at)
    cap = CapPatch(law)
    blunt = not law.sharp_trailing_edge
    skin = OuterSkin(wing, wing_count - 1, cap, blunt)
    cap_s = list(schedule["cap_s_mm"])
    sections, dropped = [], []
    note = progress or (lambda message: None)
    for k, outer in enumerate(placed):
        plane = Plane(outer.origin, outer.u, outer.v)
        if k < wing_count:
            kind, start, s = "wing", float(k), None
            result = inner_section(wing, plane, d, start, skin)
        else:
            kind, s = "cap", float(cap_s[k - wing_count])
            result = inner_section(cap, plane, d, s, skin)
        note(f"section {k + 1}/{len(placed)}")
        if result is None:
            if kind == "wing":
                raise OffsetRefusal(f"The wing has no inner section at station {k + 1} with an offset of {d:g} mm")
            dropped.append({"station": k + 1, "kind": kind, "cap_s_mm": s, "reason": "thinner than 2 d"})
            continue
        if result.get("blunt"):
            outline = plane.to_2d(points[k])
            strip = float(np.linalg.norm(outline[0] - outline[-1]))
            inner_strip = float(np.linalg.norm(result["upper"]["xy"][-1] - result["lower"]["xy"][-1]))
            chord = float(np.linalg.norm(outline[0] - outline[nose_at]))
            raise OffsetRefusal(
                f"The inner trailing edge stays blunt at station {k + 1} with an offset of {d:g} mm: about "
                f"{inner_strip:.3f} mm thick, {100 * inner_strip / chord:.2f} % of the chord (SolidWorks has built "
                f"blunt caps only from {100 * STRIP_MIN_FRACTION:g} %; blunt inner trailing edges are not built). "
                f"Use at least about {te_sharp_offset(outline, strip):.3f} mm for a sharp inner trailing edge.")
        sections.append({"kind": kind, "station": k + 1, "cap_s_mm": s, "plane": plane, **result})
    if not any(section["kind"] == "cap" for section in sections):
        raise OffsetRefusal("No cap section keeps an inner section; the inner body would end at the seam")
    last = sections[-1]
    s_in = last["cap_s_mm"]
    beyond = [entry["cap_s_mm"] for entry in dropped if entry["cap_s_mm"] is not None and entry["cap_s_mm"] > s_in]
    s_out = min(beyond) if beyond else cap.reach * (1 - 1e-9)
    tip = find_tip(cap, skin, d, s_in, s_out)
    note("tip found")
    # end sections, chord shrinking by END_CHORD_RATIO each (the lens chord goes about as the root of the gap)
    chord = section_chord(last["outline"])
    gap = tip["s_mm"] - s_in
    target = chord * END_CHORD_RATIO
    while target >= END_CHORD_MIN_MM and len([x for x in sections if x["kind"] == "end"]) < END_SECTIONS:
        s = tip["s_mm"] - gap * (target / chord) ** 2
        plane = cap_plane(cap, s)
        result = inner_section(cap, plane, d, s, skin)
        if result is None or result.get("blunt"):
            break
        got = section_chord(result["outline"])
        if got < END_CHORD_MIN_MM:
            break
        sections.append({"kind": "end", "station": None, "cap_s_mm": s, "plane": plane, **result})
        target = got * END_CHORD_RATIO
    return {"sections": sections, "dropped": dropped, "tip": tip, "skin": skin, "wing": wing, "cap": cap}
