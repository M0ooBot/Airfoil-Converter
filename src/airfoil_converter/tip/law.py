# Copied from Wing Builder 190794a, src/planeopt/phase0_cap_morph.py.
# MIT License
#
# Copyright (c) 2026 MoZ200701
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

"""Section-morph law for a rounded cap: the cap-seam study's approved surface, from any attachment source.

Each station plane at projected span s (0 at the cut, R at the tip) carries a section of the parent that morphs to a
thin ellipse of tip rim radius rho as the plan chord closes on a G2-corner half-oval outline:

    y_k(u, s) = cm(s) m_k(u) + ch(s) h_k(u) + ce(s) sigma_k E_k(u, s)

scaled by k(s) = local plan chord / outline chord at the cut and placed on the chord plane through the continued
leading- and trailing-edge
lines, plus a seam correction over the blend, min(6, R / 3) mm, that matches the parent's first and second span
derivatives at every profile parameter: its rigid part (a twist rate about the span axis and two translation rates) is
carried as a true turn and shift of each station's section that eases off over the blend and is kept to the tip, the
rest fades on a compact weight, zero to C3 at the blend (MorphLaw._seam_blend; designer, 2026-12-01).
m and h are the mean line and signed half thickness paired at the section's true nose; cm and ch come from one
crown family for both skins; ce = (s / R)^9; E = 2 b C sqrt(xi) g(1 - xi; eps) is an ellipse whose
trailing-edge end is a shifted parabola, eps combining a 0.1 mm corner zone, the blunt strip's half thickness and a
bead shift that keeps the thickness 0.5 to 8 mm in from the trailing edge at or below its seam value (with a lead-in
where that shift would switch on within a millimetre of span, and on a sharp-edge law a lead-out where it would
switch off as fast: BEAD_ONSET_RATE).

Source: docs/studies/2026-11-28-cap-seam/section-cap (SPEC.md, SPEC2.md section 0, SPEC3.md, SPEC4.md and
morph-proposal2/PROPOSAL.md, prototype morph-proposal2/core2.py). The trailing-edge strip thickness t0 is one parameter
of the law. A strip at least rho thick is the blunt law above. A thinner strip or a closed (sharp) trailing edge adds
the sharp-trailing-edge extension of morph-proposal3b/PROPOSAL.md section 3 (prototype morph-proposal3b/core3b.py),
weighted by lam = max(0, 1 - t0 / rho) so that it vanishes for t0 >= rho: a virtual strip in the corner rule, rule 3
fading in with the size of E and handed over to the tip from ce^2 = 0.5, and a clamp that holds the thickness x mm in
from the trailing edge at or below the seam's thickness x mm in (wedge trailing edges only).

Coordinates: evaluate() returns world XYZ. Internally the law works in a local frame (span, chord, up) relative to the
cut nose, up = chord x span, in millimetres.
"""

from __future__ import annotations

import math

import numpy as np
from scipy.interpolate import BPoly, make_interp_spline

from .outline import G2_CORNER_P, _outline_design

RHO_DEFAULT_MM = 0.4


class MorphRefusal(ValueError):
    """The section morph refuses this parent or request; the message says what to change.

    Raised by the law's own parent checks (a section cambered past half its thickness, a notched nose, leading-edge
    lines that part, skins that cross at the trailing edge, an outline the law cannot follow, such as too long a
    reach), by the CAD fit for a source that is not a STEP parent (phase0_cap_morph_fit.check_fit_source) and for a
    supplied outline (the morph designs its own). build_rounded_cap and preview_rounded_cap raise it, and cap_health
    without a preview reports it as build_error: the section morph is the only cap law (2026-12-01).
    """


# ce = (s / R)^CE_EXPONENT: the elliptic term arrives late, with eight vanishing span derivatives at the seam.
CE_EXPONENT = 9.0
# SPEC4 soft trailing-edge end of E: corner-zone chord width and the strip-thickness ratio factor.
TE_CORNER_WIDTH_MM = 0.1
TE_STRIP_KAPPA = 2.0
# Crown family: quartic below this closure number m, power form above, a C2 blend between.
CROWN_M_WINDOW = (3.0, 4.0)
# Bead shift (PROPOSAL rule 3): check depths in from the trailing edge, onset softness, cap and p-norm.
BEAD_DEPTHS_MM = tuple(0.5 * 2 ** (i / 2) for i in range(9))
BEAD_DELTA = 0.15
BEAD_C_CAP = 0.45
BEAD_NORM = 8.0
# Bead lead-in. On a short chord the deep checks (5.66 and 8 mm in) turn unsatisfiable within a
# millimetre of span, far inboard, and the shift runs from nothing to its cap there: ln eps climbs 6.6 in about 1 mm on
# the winglet's 49.65 mm chord at reach / chord 0.514 (12 per mm at the steepest), which bends both skins along the
# span over a quarter millimetre (zebra steps). Where rule 3 raises ln eps faster than BEAD_ONSET_RATE per mm of span,
# the rise starts earlier instead, along a guide of slope BEAD_ONSET_SLOPE (at most the rate; MorphLaw._bead_lead_in):
# soft over BEAD_ONSET_BLEND (in ln eps) where it leaves the corner rule's value, levelling off from
# BEAD_ONSET_LEVEL_MM[0] before to BEAD_ONSET_LEVEL_MM[1] past the station where rule 3's own rate is back at the
# limit, and released to rule 3's value over BEAD_ONSET_RELEASE_MM past that station. eps is never below rule 3's, so
# the thickness the checks guard is never above it. A law whose ln eps never rises faster than BEAD_ONSET_RATE is
# untouched, bit for bit: the locked blunt parents read 2.25 per mm at most (swept55 at 60 mm; Wing B 0.53), the
# winglet 0.88 at reach / chord 0.40 and 2.46 at 0.4265; from there the lead-in grows from nothing and is at full
# strength by 0.44.
# The sharp-edge laws (te_lam > 0) whose corner rule has a strip, real or virtual, take the same lead-in, and its mirror
# image, a lead-out, where ln eps falls faster than the rate and then stops falling that fast inboard of the hand-over:
# rule 3 letting go again where its checks can be met (the fall into the tip is the law's own; MorphLaw.
# _design_bead_outlets). Measured at rho 0.4 (2026-12-01): the swept55 0.2 mm strip switches on at 5 per mm (53 mm of
# reach) to 38 per mm (60 mm: ln eps up 7.2 in 0.25 mm of span, a span bend of +0.33 and -0.55 deg per mm against 0.03
# around it; 0.05 and no reversal with the lead-in); sharp Wing B and sharp swept55 rise at 4 to 6.7 per mm from 45 mm
# of reach (S4's fade-in, on an elliptic term of 1e-4 to 1e-2 mm: the same 0.03 deg per mm with and without the
# lead-in), and sharp Wing B at 45 to 57 mm lets go again 0.1 to 8 mm further out at 3 to 130 per mm (span bend -0.9 deg
# per mm at 50 mm; -0.03 with the lead-out). Of the sharp and strip study parents only wingb/sharp at 60 mm (moved by
# 4e-6 mm), swept55/sharp at 60 mm (4e-6 mm) and swept55/strip20 at 60 mm (1.2e-4 mm) exceed the rate.
# A lead-in or lead-out needs room for its release: its strength falls to nothing (W) as the room between its station
# and the tip (the seam, for a lead-out) falls from two release lengths to one (sharp Wing B at 5 to 8 mm of reach
# rises at 2.5 to 3.7 per mm over its last millimetre and a half, and is untouched). A closed edge with a vertical
# tangent has no strip (eps4 = 0): its ln eps starts from EPS_FLOOR, the rate says nothing there, and it takes neither.
BEAD_ONSET_RATE = 2.5
BEAD_ONSET_SLOPE = 1.5
BEAD_ONSET_BLEND = 1.0
BEAD_ONSET_LEVEL_MM = (1.0, 1.0)
BEAD_ONSET_RELEASE_MM = 3.0
BEAD_ONSET_SAMPLES = 4001
SEAM_BLEND_MM = 6.0
# Sharp and thin-strip trailing edges (morph-proposal3b section 3). A trailing-edge half thickness below
# TE_CLOSED_HALF_THICKNESS_MM is a closed edge (t0 = 0); lam = max(0, 1 - t0 / rho) below TE_LAMBDA_SNAP is 0 (blunt).
TE_CLOSED_HALF_THICKNESS_MM = 1e-6
TE_LAMBDA_SNAP = 1e-6
# Vertical-tangent test: secant slopes of the seam's thickness above its strip at these depths; each more than
# TE_VERTICAL_RATIO times the next marks a trailing edge whose skins end with a vertical tangent (no wedge).
TE_SECANT_DEPTHS_MM = (1e-4, 1e-3, 1e-2)
TE_VERTICAL_RATIO = 1.5
# S3: rule 3 (and the clamp) hand over to the tip from ce^2 = HANDOVER_START (the designer's choice).
HANDOVER_START = 0.5
# S4: rule 3 fades in as E's thickness scale 2 ce k A_E grows from RULE3_FADE_MM[0] to RULE3_FADE_MM[1].
RULE3_FADE_MM = (1e-4, 1e-2)
# S5: the seam-thickness clamp: band (relative), fade-in over this fraction of the reach, chord-fraction and depth
# limits (full below the first value, gone above the second).
CLAMP_BAND = 0.10
CLAMP_FADE_IN = 0.25
CLAMP_CHORD_FRACTIONS = (0.35, 0.50)
CLAMP_DEPTHS_MM = (8.0, 16.0)
# tau(x) = (T_p(x) - t0) / x on graded nodes x0 (exp(c i) - 1), i = 1 .. TAU_NODES, to TAU_EXTENT of the chord;
# tau(0) by linear extrapolation from the two depths of TAU_EDGE_DEPTHS_MM.
TAU_FIRST_NODE_MM = 0.01
TAU_NODES = 420
TAU_EXTENT = 0.62
TAU_EDGE_DEPTHS_MM = (1e-5, 2e-5)
# E's trailing-edge shift never falls below this (a vertical-tangent edge with rule 3 idle: g = sqrt(t)).
EPS_FLOOR = 1e-60
# Rule 1 (true-nose pairing) applies when a skin runs further than this ahead of the LE point.
NOSE_AHEAD_TOLERANCE_MM = 1e-6
# The two skins' u = 0 lines (the leading-edge rim) may differ by at most this before the law is refused. The fit
# shares one nose column between the skins, so half the gap goes into its position error (gate 1e-4 mm). Sharp Wing B
# reads 1.2e-7 mm (20 mm reach) and 1.5e-7 mm (60 mm) on its refined profile nodes (4.3e-6 and 5.2e-6 mm on the
# unrefined ones: its STEP skin is split 2e-8 mm behind the most forward point); blunt parents read below 1e-7 mm.
NOSE_GAP_TOLERANCE_MM = 1e-6
NOSE_GAP_SAMPLES = 401
# Sections with |y_u + y_l| below this fraction of y_u - y_l at 50 % chord are symmetric (their cm is the limit form).
SYMMETRIC_SWITCH = 1e-6
SYMMETRIC_CM_STEP = 1e-4
# Profile nodes: each knot span of the parent skin along the profile split into this many equal parts.
NODE_SUBDIVISIONS = 6
# If the quintic through those nodes misses the parent edge's profile tangent by more than NODE_TANGENT_TRIGGER_DEG
# anywhere (sampled at eighths of each node span, ends included), node spans are halved until every one is within
# NODE_TANGENT_TARGET_DEG (at most NODE_REFINE_PASSES halvings). The seam row of the CAD is the parent's own edge, so
# this is the law's share of the normal gate (0.02 deg) at the seam. Sharp Wing B (a coarse cubic skin, first knot
# span 8.7e-5 of the profile) reads 0.046 deg on 6 subdivisions; every blunt parent of the study 0.0091 deg or less
# (blunt Wing B), so those keep their nodes.
NODE_TANGENT_TRIGGER_DEG = 0.012
NODE_TANGENT_TARGET_DEG = 0.002
NODE_REFINE_PASSES = 6
# The same for the curvature at the nose (u = 0), which sets the law's rim radius at the seam (gate: 3 % against the
# CAD, whose seam row is the parent's edge): if the quintic's curvature vector there differs from the parent edge's by
# more than NODE_NOSE_CURVATURE_TRIGGER of its length, the run of node spans from the nose whose sampled deviation (at
# eighths, against max(|K|, 1 / NODE_CURVATURE_FLOOR_MM)) exceeds NODE_NOSE_CURVATURE_TARGET is halved until the nose
# is within the target. Sharp Wing B's lower skin reads 3.0 % after the tangent refinement (rim radius 0.0725 mm
# against the parent's 0.0747 mm) and 0.17 % after one halving of its first four spans; every blunt parent of the study
# 0.12 % or less (blunt Wing B), so those keep their nodes.
NODE_NOSE_CURVATURE_TRIGGER = 0.005
NODE_NOSE_CURVATURE_TARGET = 0.002
NODE_CURVATURE_FLOOR_MM = 100.0
# Outline sampling for the plan polynomials and the span-to-parameter inversion.
_OUTLINE_SAMPLES = 401
_INVERSION_GRID = 400001
# The default G2 outline is an exact quintic, so its polynomial fit is exact to round-off.
OUTLINE_FIT_LIMIT_MM = 1e-6
# The millimetre constants (bead check depths, corner zone, seam blend) were set and validated on attachment chords of
# 80 to 120 mm (the seven locked parents, reaches 5 to 60 mm). Shorter chords build (the bead check depths beyond the
# sampled seam thickness are clipped to it, where the check is inactive anyway) and are flagged in validation_notes.
VALIDATED_CHORD_MM = (80.0, 120.0)
VALIDATED_REACH_MM = (5.0, 60.0)


# ---------------------------------------------------------------- second-order jets in s
class _Jet:
    """Value with first and second derivatives in one variable (forward mode)."""

    __slots__ = ("v", "d", "dd")

    def __init__(self, v, d=None, dd=None):
        self.v = np.asarray(v, float)
        self.d = np.zeros_like(self.v) if d is None else np.asarray(d, float)
        self.dd = np.zeros_like(self.v) if dd is None else np.asarray(dd, float)

    @staticmethod
    def lift(x):
        return x if isinstance(x, _Jet) else _Jet(x)

    def __add__(self, o):
        o = _Jet.lift(o)
        return _Jet(self.v + o.v, self.d + o.d, self.dd + o.dd)

    __radd__ = __add__

    def __neg__(self):
        return _Jet(-self.v, -self.d, -self.dd)

    def __sub__(self, o):
        o = _Jet.lift(o)
        return _Jet(self.v - o.v, self.d - o.d, self.dd - o.dd)

    def __rsub__(self, o):
        return _Jet.lift(o) - self

    def __mul__(self, o):
        o = _Jet.lift(o)
        return _Jet(self.v * o.v, self.d * o.v + self.v * o.d, self.dd * o.v + 2 * self.d * o.d + self.v * o.dd)

    __rmul__ = __mul__

    def fn(self, f0, f1, f2):
        return _Jet(f0, f1 * self.d, f2 * self.d * self.d + f1 * self.dd)

    def recip(self):
        r = 1.0 / self.v
        return self.fn(r, -r * r, 2 * r * r * r)

    def __truediv__(self, o):
        return self * _Jet.lift(o).recip()

    def __rtruediv__(self, o):
        return _Jet.lift(o) * self.recip()

    def sqrt(self):
        r = np.sqrt(self.v)
        with np.errstate(divide="ignore", invalid="ignore"):
            return self.fn(r, 0.5 / r, -0.25 / (r * self.v))

    def pow(self, p):
        v = self.v
        with np.errstate(divide="ignore", invalid="ignore"):
            return self.fn(v**p, p * v ** (p - 1), p * (p - 1) * v ** (p - 2))

    def log(self):
        return self.fn(np.log(self.v), 1 / self.v, -1 / self.v**2)

    def exp(self):
        e = np.exp(self.v)
        return self.fn(e, e, e)

    def tup(self):
        return self.v, self.d, self.dd


def _logaddexp(a, b):
    v = np.logaddexp(a.v, b.v)
    wa, wb = np.exp(a.v - v), np.exp(b.v - v)
    return _Jet(v, wa * a.d + wb * b.d, wa * a.dd + wb * b.dd + wa * wb * (a.d - b.d) ** 2)


def _soft_positive(z, delta):
    """C2 positive part: 0 for z <= -delta, z for z >= delta, never below max(0, z)."""
    t = np.clip((z.v + delta) / (2 * delta), 0, 1)
    f0 = np.where(z.v >= delta, z.v, 2 * delta * (t**3 - 0.5 * t**4))
    f1 = np.where(z.v >= delta, 1.0, 3 * t * t - 2 * t**3)
    f2 = np.where(z.v >= delta, 0.0, (6 * t - 6 * t * t) / (2 * delta))
    return z.fn(f0, f1, f2)


def _smoothstep5(x):
    x = np.clip(x, 0, 1)
    return x**3 * (10 - 15 * x + 6 * x * x)


def _smoothstep5_parts(x):
    """W(x) = x^3 (10 - 15 x + 6 x^2) clipped to [0, 1], with W' and W'' (zero outside (0, 1))."""
    xv = np.clip(x, 0, 1)
    inside = (x > 0) & (x < 1)
    return (xv**3 * (10 - 15 * xv + 6 * xv * xv), np.where(inside, 30 * xv**2 * (1 - xv) ** 2, 0.0),
            np.where(inside, 60 * xv * (1 - xv) * (1 - 2 * xv), 0.0))


class _Jet2:
    """Value with first and second partials in two variables a = u (profile) and b = s (span), forward mode."""

    __slots__ = ("v", "a", "b", "aa", "ab", "bb")

    def __init__(self, v, a=0.0, b=0.0, aa=0.0, ab=0.0, bb=0.0):
        self.v, self.a, self.b, self.aa, self.ab, self.bb = v, a, b, aa, ab, bb

    @staticmethod
    def lift(x):
        return x if isinstance(x, _Jet2) else _Jet2(x)

    @staticmethod
    def of_s(jet, zero):
        """A one-variable jet in s as a two-variable jet."""
        return _Jet2(jet.v + zero, zero, jet.d + zero, zero, zero, jet.dd + zero)

    def __add__(self, o):
        o = _Jet2.lift(o)
        return _Jet2(self.v + o.v, self.a + o.a, self.b + o.b, self.aa + o.aa, self.ab + o.ab, self.bb + o.bb)

    __radd__ = __add__

    def __neg__(self):
        return _Jet2(-self.v, -self.a, -self.b, -self.aa, -self.ab, -self.bb)

    def __sub__(self, o):
        return self + (-_Jet2.lift(o))

    def __rsub__(self, o):
        return _Jet2.lift(o) - self

    def __mul__(self, o):
        o = _Jet2.lift(o)
        return _Jet2(self.v * o.v, self.a * o.v + self.v * o.a, self.b * o.v + self.v * o.b,
                     self.aa * o.v + 2 * self.a * o.a + self.v * o.aa,
                     self.ab * o.v + self.a * o.b + self.b * o.a + self.v * o.ab,
                     self.bb * o.v + 2 * self.b * o.b + self.v * o.bb)

    __rmul__ = __mul__

    def unary(self, f0, f1, f2):
        return _Jet2(f0, f1 * self.a, f1 * self.b, f2 * self.a * self.a + f1 * self.aa,
                     f2 * self.a * self.b + f1 * self.ab, f2 * self.b * self.b + f1 * self.bb)

    def recip(self):
        r = 1.0 / self.v
        return self.unary(r, -r * r, 2 * r * r * r)

    def __truediv__(self, o):
        return self * _Jet2.lift(o).recip()

    def __rtruediv__(self, o):
        return _Jet2.lift(o) * self.recip()

    def sqrt(self):
        r = np.sqrt(self.v)
        with np.errstate(divide="ignore", invalid="ignore"):
            return self.unary(r, 0.5 / r, -0.25 / (r * self.v))

    def exp(self):
        e = np.exp(self.v)
        return self.unary(e, e, e)

    def smoothstep5(self, lo, hi):
        """W((x - lo) / (hi - lo))."""
        z = (self - lo) * (1.0 / (hi - lo))
        return z.unary(*_smoothstep5_parts(z.v))

    def soft_positive(self, delta):
        """_soft_positive on a two-variable jet."""
        t = np.clip((self.v + delta) / (2 * delta), 0, 1)
        hi = self.v >= delta
        return self.unary(np.where(hi, self.v, 2 * delta * (t**3 - 0.5 * t**4)), np.where(hi, 1.0, 3 * t * t - 2 * t**3),
                          np.where(hi, 0.0, (6 * t - 6 * t * t) / (2 * delta)))


# ---------------------------------------------------------------- the trailing-edge end g(t; eps) of E
def _shifted_parabola(t, lam):
    """g = N(t) / N(1), N(t) = t / (sqrt(t + eps) + sqrt(eps)), eps = exp(lam), with its partials.

    Returns g, g_t, g_tt, g_lam, g_t_lam, g_lam_lam (exact, by second-order forward differentiation in t and lam).
    eps -> 0 recovers sqrt(t); any eps > 0 gives a finite slope at t = 0.
    """
    t, lam = np.broadcast_arrays(np.asarray(t, float), np.asarray(lam, float))
    e = np.exp(lam)
    se = np.exp(0.5 * lam)
    # N(t) and its partials; q = sqrt(t + e), D = q + se.
    q = np.sqrt(t + e)
    D = q + se
    # partials of q: q_t = 1/(2q), q_l = e/(2q), q_tt = -1/(4q^3), q_tl = -e/(4q^3), q_ll = e/(2q) - e^2/(4q^3)
    q3 = q**3
    q_t, q_l = 0.5 / q, 0.5 * e / q
    q_tt, q_tl, q_ll = -0.25 / q3, -0.25 * e / q3, 0.5 * e / q - 0.25 * e * e / q3
    D_t, D_l = q_t, q_l + 0.5 * se
    D_tt, D_tl, D_ll = q_tt, q_tl, q_ll + 0.25 * se
    # N = t / D
    r = 1 / D
    N = t * r
    r_t, r_l = -D_t * r * r, -D_l * r * r
    r_tt = 2 * D_t * D_t * r**3 - D_tt * r * r
    r_tl = 2 * D_t * D_l * r**3 - D_tl * r * r
    r_ll = 2 * D_l * D_l * r**3 - D_ll * r * r
    N_t, N_l = r + t * r_t, t * r_l
    N_tt, N_tl, N_ll = 2 * r_t + t * r_tt, r_l + t * r_tl, t * r_ll
    # N(1) = 1 / (sqrt(1 + e) + se), a function of lam only
    q1 = np.sqrt(1 + e)
    a_q = 0.5 * e / q1 + 0.5 * se                     # d(q1 + se)/dlam
    a_qq = 0.5 * e / q1 - 0.25 * e * e / q1**3 + 0.25 * se
    inv = q1 + se                                     # 1 / N(1)
    g = N * inv
    g_t, g_tt = N_t * inv, N_tt * inv
    g_l = N_l * inv + N * a_q
    g_tl = N_tl * inv + N_t * a_q
    g_ll = N_ll * inv + 2 * N_l * a_q + N * a_qq
    return g, g_t, g_tt, g_l, g_tl, g_ll


# ---------------------------------------------------------------- profile nodes
def _profile_nodes(side, subdivisions=NODE_SUBDIVISIONS):
    """Profile parameters (0 nose .. 1 tail) on which the section is interpolated.

    The section-law side's BSpline knot spans along the profile, each split into equal parts. A first or last span under 0.3 of its
    neighbour is merged into it (near-coincident nodes make the quintic interpolation ring).
    """
    if hasattr(side, "native") and hasattr(side.native, "t"):
        knots = np.asarray(side.native.t, float)
        inner = np.unique(knots[(knots > 0) & (knots < 1)])
    else:
        raise TypeError("A morph cap side needs recorded nodes or a section-law BSpline (native)")
    base = np.r_[0.0, inner, 1.0]
    if len(base) >= 3:
        gaps = np.diff(base)
        drop = np.zeros(len(base), bool)
        drop[1] = gaps[0] < 0.3 * gaps[1]
        drop[-2] = gaps[-1] < 0.3 * gaps[-2]
        base = base[~drop]
    return np.unique(np.concatenate([np.linspace(p, q, subdivisions + 1) for p, q in zip(base[:-1], base[1:])]))


def _edge_deviation(side, nodes, span):
    """The quintic through the side's points at the nodes against the parent edge, sampled at eighths of each node span
    (ends included): per node span the largest tangent angle (deg), and the curvature-vector deviation relative to
    max(|K|, 1 / NODE_CURVATURE_FLOOR_MM) at every sample (node spans x 9). None for a side without an edge curve."""
    return None


def _edge_tangent_deviation(side, nodes, span):
    """Per node span: the largest angle (deg) between the quintic through the side's points at the nodes and the
    parent edge's own profile tangent (None for a side without an edge curve)."""
    deviation = _edge_deviation(side, nodes, span)
    return None if deviation is None else deviation[0]


def _refined_profile_nodes(side, nodes, span):
    """_profile_nodes refined where the law's quintic would miss the parent edge's tangent (NODE_TANGENT_*) or its
    curvature at the nose (NODE_NOSE_CURVATURE_*). Returns (nodes, report): the report says what triggered, what was
    reached and whether every target was met within NODE_REFINE_PASSES halvings each."""
    deviation = _edge_deviation(side, nodes, span)
    report = {"nodes_before": len(nodes)}
    if deviation is None:
        report.update(nodes_after=len(nodes), reached_target=True, reason="no parent edge curve to compare")
        return nodes, report
    tangent, curvature = deviation
    report.update(tangent_before_deg=float(tangent.max()), nose_curvature_before=float(curvature[0, 0]))
    tangent_ok = curvature_ok = True
    if tangent.max() > NODE_TANGENT_TRIGGER_DEG:
        tangent_ok = False
        for _ in range(NODE_REFINE_PASSES):
            bad = tangent > NODE_TANGENT_TARGET_DEG
            if not bad.any():
                tangent_ok = True
                break
            nodes = np.unique(np.r_[nodes, 0.5 * (nodes[:-1] + nodes[1:])[bad]])
            tangent, curvature = _edge_deviation(side, nodes, span)
        tangent_ok = tangent_ok or not (tangent > NODE_TANGENT_TARGET_DEG).any()
    if curvature[0, 0] > NODE_NOSE_CURVATURE_TRIGGER:
        curvature_ok = False
        for _ in range(NODE_REFINE_PASSES):
            if curvature[0, 0] <= NODE_NOSE_CURVATURE_TARGET:
                curvature_ok = True
                break
            worst = curvature.max(axis=1)
            run = int(np.argmin(worst > NODE_NOSE_CURVATURE_TARGET)) if not (worst > NODE_NOSE_CURVATURE_TARGET).all() \
                else len(worst)
            bad = np.arange(len(worst)) < max(run, 1)
            nodes = np.unique(np.r_[nodes, 0.5 * (nodes[:-1] + nodes[1:])[bad]])
            tangent, curvature = _edge_deviation(side, nodes, span)
        curvature_ok = curvature_ok or curvature[0, 0] <= NODE_NOSE_CURVATURE_TARGET
    report.update(nodes_after=len(nodes), tangent_after_deg=float(tangent.max()),
                  nose_curvature_after=float(curvature[0, 0]), reached_target=bool(tangent_ok and curvature_ok))
    return nodes, report


def _side_jets(side, nodes, span):
    if hasattr(side, "sample_jets"):
        return np.asarray(side.sample_jets(nodes, span), float)
    return np.array([side.jets(float(u), span) for u in nodes], float)


def _hermite5(x):
    """Quintic Hermite basis on [0, 1] with a zero 2-jet at 0.

    Returns value, d/dx and d2/dx2 of the basis for a unit value, slope and curvature at 1.
    """
    h = np.array([10 * x**3 - 15 * x**4 + 6 * x**5, -4 * x**3 + 7 * x**4 - 3 * x**5, 0.5 * x**3 - x**4 + 0.5 * x**5])
    h1 = np.array([30 * x**2 - 60 * x**3 + 30 * x**4, -12 * x**2 + 28 * x**3 - 15 * x**4,
                   1.5 * x**2 - 4 * x**3 + 2.5 * x**4])
    h2 = np.array([60 * x - 180 * x**2 + 120 * x**3, -24 * x + 84 * x**2 - 60 * x**3, 3 * x - 12 * x**2 + 10 * x**3])
    return h, h1, h2


class MorphLaw:
    """The section-morph surface of a rounded cap on one attachment (build with from_source)."""

    @classmethod
    def from_source(cls, source, reach_mm, rho_mm=RHO_DEFAULT_MM, *, corner_p=G2_CORNER_P):
        """Read the attachment section and design the law.

        source supplies span and chord (unit, perpendicular, chord pointing aft), two sides from nose to tail with
        jets(u, span) (STEP or section-law sides) and a trailing_profile for a blunt trailing edge (None for a sharp
        one). reach_mm is the projected reach past the cut; rho_mm the rim radius the closed tip takes.

        Refuses (MorphRefusal, a ValueError, with what to change) a section whose camber at mid chord exceeds
        half its thickness (one skin on the wrong side of the chord line at 50 % chord), an outline that is not the
        default G2 quintic, an outline that does not run outboard along the leading edge and back along the
        trailing edge, a notched nose (both skins ahead of the leading-edge point) and a law whose two skins' u = 0
        lines part by more than NOSE_GAP_TOLERANCE_MM (nose_gap_mm records the largest gap). Attachment chords or reaches outside the validated ranges (VALIDATED_CHORD_MM,
        VALIDATED_REACH_MM) build but are listed in validation_notes.
        """
        if not (math.isfinite(reach_mm) and reach_mm > 0):
            raise ValueError("reach_mm must be finite and positive")
        if not (math.isfinite(rho_mm) and rho_mm > 0):
            raise ValueError("rho_mm must be finite and positive")
        return cls(source, float(reach_mm), float(rho_mm), float(corner_p))

    def __init__(self, source, reach_mm, rho_mm, corner_p):
        self.source = source
        self.requested_reach_mm = reach_mm
        self.rho = rho_mm
        span = np.asarray(source.span, float)
        chord = np.asarray(source.chord, float)
        up = np.cross(chord, span)
        up /= np.linalg.norm(up)
        self.span, self.chord, self.up = span, chord, up
        self.frame = np.array([span, chord, up])          # local (span, chord, up) -> world rows
        self.blend = min(SEAM_BLEND_MM, reach_mm / 3.0)
        self._read_section()
        self._design_outline(corner_p)
        self._seam_correction()
        self._pair_skins()
        self._design_law()
        self._design_bead_onset()
        self._check_nose_gap()

    # ------------------------------------------------------------ the attachment section
    def _read_section(self):
        span, sides = self.span, self.source.sides
        refined = [
            (side.nodes, getattr(side, "node_refinement", None) or {
                "nodes_before": len(side.nodes), "nodes_after": len(side.nodes),
                "reached_target": True, "reason": "no parent edge curve to compare",
            })
            if hasattr(side, "nodes") else _refined_profile_nodes(side, _profile_nodes(side), span)
            for side in sides
        ]
        self.nodes = [nodes for nodes, _ in refined]
        self.node_refinement = [report for _, report in refined]
        jets = [_side_jets(side, self.nodes[k], span) for k, side in enumerate(sides)]
        self.nose = jets[0][0, 0].copy()
        te_mid = (jets[0][-1, 0] + jets[1][-1, 0]) / 2
        self.seam_chord = float((te_mid - self.nose) @ self.chord)
        self.slope = float(0.5 * (jets[0][0, 1] @ self.up + jets[0][-1, 1] @ self.up))
        self.bow = float(0.5 * (jets[0][0, 2] @ self.up + jets[0][-1, 2] @ self.up))
        self.incidence = float((te_mid - self.nose) @ self.up) / self.seam_chord
        # the upper skin: the higher chord-plane height at 50 % chord (node nearest mid chord on each skin)
        mid = []
        for k in range(2):
            p = (jets[k][:, 0] - self.nose) @ self.frame.T
            i = int(np.argmin(np.abs(p[:, 1] - 0.5 * self.seam_chord)))
            mid.append(p[i, 2] - self.incidence * p[i, 1])
        self.upper = int(np.argmax(mid))
        self.lower = 1 - self.upper
        self.sigma = {self.upper: 1.0, self.lower: -1.0}
        local = [(jets[k][:, 0] - self.nose) @ self.frame.T for k in range(2)]
        self._lx = [p[:, 1] for p in local]
        self._ly = [p[:, 2] - self.incidence * p[:, 1] for p in local]
        self._p1 = [jets[k][:, 1] @ self.frame.T for k in range(2)]
        self._p2 = [jets[k][:, 2] @ self.frame.T for k in range(2)]
        self._te_mid_local = (te_mid - self.nose) @ self.frame.T

    # ------------------------------------------------------------ plan outline LE(s), TE(s)
    def _design_outline(self, corner_p):
        src = self.source
        evaluate = _outline_design(src.sides, src.trailing_profile, self.span, self.chord, self.requested_reach_mm,
                                   None, follow_trailing_edge=True, corners="g2", corner_p=corner_p)[0]
        ur = np.linspace(0, 1, _OUTLINE_SAMPLES)
        rim = evaluate(ur)
        self._span_poly = np.polyfit(ur, (rim - self.nose) @ self.span, 5)
        self._chord_poly = np.polyfit(ur, (rim - self.nose) @ self.chord, 5)
        self.outline_fit_error = float(max(
            np.abs(np.polyval(self._span_poly, ur) - (rim - self.nose) @ self.span).max(),
            np.abs(np.polyval(self._chord_poly, ur) - (rim - self.nose) @ self.chord).max()))
        if self.outline_fit_error > OUTLINE_FIT_LIMIT_MM:
            raise MorphRefusal(f"The cap outline is not the quintic the law assumes (fit error "
                               f"{self.outline_fit_error:.3g} mm); the morph needs the default G2 outline")
        self._dsp, self._ddsp = np.polyder(self._span_poly), np.polyder(self._span_poly, 2)
        self._dch, self._ddch = np.polyder(self._chord_poly), np.polyder(self._chord_poly, 2)
        crit = [r.real for r in np.roots(self._dsp) if abs(r.imag) < 1e-9 and 0 < r.real < 1]
        if not crit:
            raise MorphRefusal("The cap outline has no span peak")
        self.tip_parameter = float(max(crit, key=lambda r: np.polyval(self._span_poly, r)))
        self.reach = float(np.polyval(self._span_poly, self.tip_parameter))
        # a sharp trailing edge has no end roll: the outline's trailing end is the cut (the polynomial leaves ~1e-10 mm,
        # which would put a span knot 1e-12 of sigma from the seam)
        self.trailing_reach = float(np.polyval(self._span_poly, 1.0)) if src.trailing_profile is not None else 0.0
        fine = np.linspace(0, 1, 20001)
        d = np.polyval(self._dsp, fine)
        if not (np.all(d[fine < self.tip_parameter - 1e-4] > 0) and np.all(d[fine > self.tip_parameter + 1e-4] < 0)):
            raise MorphRefusal("The cap outline must run outboard along the leading edge and back along the trailing "
                               "edge; use a shorter reach")
        # SPEC2 section 0: inboard of the blunt end roll continue the parent's own trailing-edge line (its 2-jet at the
        # cut), joined to the outline at the end roll with matching value, slope and curvature.
        s0 = self.trailing_reach
        sp1, sp2 = np.polyval(self._dsp, 1.0), np.polyval(self._ddsp, 1.0)
        c0, c1, c2 = np.polyval(self._chord_poly, 1.0), np.polyval(self._dch, 1.0), np.polyval(self._ddch, 1.0)
        at_s0 = np.array([c0, c1 / sp1, (c2 * sp1 - c1 * sp2) / sp1**3])
        q = np.array([self._te_mid_local[1], 0.5 * (self._p1[0][-1, 1] + self._p1[1][-1, 1]),
                      0.5 * (self._p2[0][-1, 1] + self._p2[1][-1, 1])])
        continued = np.array([q[0] + q[1] * s0 + 0.5 * q[2] * s0 * s0, q[1] + q[2] * s0, q[2]])
        self._te_line, self._te_join = q, at_s0 - continued
        self._uu = np.linspace(0, 1, _INVERSION_GRID)
        self._spu = np.polyval(self._span_poly, self._uu)
        self._le_side = self._uu <= self.tip_parameter
        self._te_side = self._uu >= self.tip_parameter
        tip_chord = float(np.polyval(self._chord_poly, self.tip_parameter))
        self.tip_point_local = np.array([self.reach, tip_chord,
                                         self.slope * self.reach + 0.5 * self.bow * self.reach**2
                                         + self.incidence * tip_chord])
        sp1, sp2 = np.polyval(self._dsp, self.tip_parameter), np.polyval(self._ddsp, self.tip_parameter)
        cp1, cp2 = np.polyval(self._dch, self.tip_parameter), np.polyval(self._ddch, self.tip_parameter)
        self.tip_plan_radius = float(abs((sp1**2 + cp1**2) ** 1.5 / (sp1 * cp2 - cp1 * sp2)))

    def _te_fixed(self, s):
        s0, q, dl = self.trailing_reach, self._te_line, self._te_join
        x = np.asarray(s, float) / s0
        h, h1, h2 = _hermite5(x)
        coef = np.array([dl[0], dl[1] * s0, dl[2] * s0 * s0])
        b0 = (coef[:, None] * h.reshape(3, -1)).sum(0)
        b1 = (coef[:, None] * h1.reshape(3, -1)).sum(0) / s0
        b2 = (coef[:, None] * h2.reshape(3, -1)).sum(0) / s0**2
        s = np.asarray(s, float)
        return q[0] + q[1] * s + 0.5 * q[2] * s * s + b0, q[1] + q[2] * s + b1, q[2] + b2

    def _side_parameter(self, s, side):
        if side == 0:
            u = np.interp(s, self._spu[self._le_side], self._uu[self._le_side])
            lo, hi = 0.0, self.tip_parameter
        else:
            u = np.interp(s, self._spu[self._te_side][::-1], self._uu[self._te_side][::-1])
            lo, hi = self.tip_parameter, 1.0
        for _ in range(4):
            d = np.polyval(self._dsp, u)
            ok = np.abs(d) > 1e-9
            u = np.where(ok, u - (np.polyval(self._span_poly, u) - s) / np.where(ok, d, 1), u)
            u = np.clip(u, lo, hi)
        return u

    def outline(self, s):
        """LE(s), LE', LE'', TE(s), TE', TE'': plan chord positions relative to the cut nose, and span derivatives."""
        s = np.asarray(s, float)
        res = []
        for side in (0, 1):
            u = self._side_parameter(s, side)
            sp1, sp2 = np.polyval(self._dsp, u), np.polyval(self._ddsp, u)
            c0, c1, c2 = np.polyval(self._chord_poly, u), np.polyval(self._dch, u), np.polyval(self._ddch, u)
            with np.errstate(divide="ignore", invalid="ignore"):
                res += [c0, c1 / sp1, (c2 * sp1 - c1 * sp2) / sp1**3]
        le, le1, le2, te, te1, te2 = res
        inboard = s < self.trailing_reach
        if np.any(inboard):
            t0, t1, t2 = self._te_fixed(s[inboard])
            te, te1, te2 = te.copy(), te1.copy(), te2.copy()
            te[inboard], te1[inboard], te2[inboard] = t0, t1, t2
        return le, le1, le2, te, te1, te2

    def _weight(self, s):
        """1 - smoothstep7(s / blend): C3 at both ends."""
        x = np.clip(np.asarray(s, float) / self.blend, 0, 1)
        sm = x**4 * (35 - 84 * x + 70 * x * x - 20 * x**3)
        return (1 - sm, -140 * x**3 * (1 - x) ** 3 / self.blend,
                -420 * x * x * (1 - x) ** 2 * (1 - 2 * x) / self.blend**2)

    def _seam_fade(self, s):
        """Psi(s), the integral of _weight from the seam, and its two span derivatives: the carried rigid motion's
        progress (Psi' = 1 at the seam, a constant blend / 2 from the blend on)."""
        s = np.asarray(s, float)
        x = np.clip(s / self.blend, 0, 1)
        w, w1, _ = self._weight(s)
        return self.blend * (x - x**5 * (7 - 14 * x + 10 * x * x - 2.5 * x**3)), w, w1

    def _seam_compact(self, s):
        """The remainder's weights phi1 = B p1(s / B) and phi2 = B^2 p2(s / B), B the blend, and their span
        derivatives: p1 = x g, p2 = x^2 g / 2 with g = (1 - x)^4 (1 + 4 x), so (phi1, phi1', phi1'') = (0, 1, 0) and
        (phi2, phi2', phi2'') = (0, 0, 1) at the seam and both are zero to C3 at the blend."""
        B = self.blend
        x = np.clip(np.asarray(s, float) / B, 0, 1)
        g = 1 - x * x * (10 - x * (20 - x * (15 - 4 * x)))
        g1 = -20 * x * (1 - x) ** 3
        g2 = -20 * (1 - x) ** 2 * (1 - 4 * x)
        phi1 = (B * x * g, g + x * g1, (2 * g1 + x * g2) / B)
        phi2 = (B * B * x * x * g / 2, B * (x * g + x * x * g1 / 2), g + 2 * x * g1 + x * x * g2 / 2)
        return phi1, phi2

    # ------------------------------------------------------------ seam correction to the parent's span jets
    def _seam_correction(self):
        le, le1, le2, te, te1, te2 = (float(v[0]) for v in self.outline(np.array([0.0])))
        self.law_chord = te - le                          # outline chord at the cut, k(0) = 1
        C = self.law_chord
        k1, k2 = (te1 - le1) / C, (te2 - le2) / C
        self._spl = []
        self.seam_correction_size = []
        for k in range(2):
            lx, ly = self._lx[k], self._ly[k]
            a1, a2 = le1 + k1 * lx, le2 + k2 * lx
            d1 = np.column_stack([np.ones_like(a1), a1, self.slope + self.incidence * a1 + k1 * ly])
            d2 = np.column_stack([np.zeros_like(a2), a2, self.bow + self.incidence * a2 + k2 * ly])
            dp1, dp2 = self._p1[k] - d1, self._p2[k] - d2
            self.seam_correction_size.append((float(np.abs(dp1).max()), float(np.abs(dp2).max())))
            self._spl.append({name: make_interp_spline(self.nodes[k], arr, k=5, axis=0)
                              for name, arr in (("lx", lx), ("ly", ly), ("dp1", dp1), ("dp2", dp2))})
        self._seam_rigid(k1)

    def _seam_rigid(self, k1):
        """Split the seam correction into the rigid motion the cap carries and the remainder that fades (_seam_blend).

        The rigid part is the least-squares twist rate beta (radians per mm of span, about the span axis) and chord
        and up translation rates c, d that best match the first-derivative correction q1 at the profile nodes of both
        skins: q1 ~ beta J V0 + (0, c, d), V0 = (0, lx, ly + incidence lx) the seam section about the cut nose and
        J the quarter turn (chord, up) -> (-up, chord). The remainder q1 - q_r and q2 - 2 k'(0) q_r + beta^2 V0 (the
        second span derivative the carried rotation and translation add at the seam) are interpolated on the same
        nodes as dp1r and dp2r; interpolation is linear, so the seam 2-jet still equals the parent's at every u."""
        rows, rhs = [], []
        for k in range(2):
            X = self._lx[k]
            Y = self._ly[k] + self.incidence * X
            dp1 = self._spl[k]["dp1"](self.nodes[k])
            one, nil = np.ones_like(X), np.zeros_like(X)
            rows += [np.column_stack([-Y, one, nil]), np.column_stack([X, nil, one])]
            rhs += [dp1[:, 1], dp1[:, 2]]
        beta, c, d = (float(v) for v in np.linalg.lstsq(np.vstack(rows), np.concatenate(rhs), rcond=None)[0])
        self.seam_rigid_rate = (beta, c, d)
        self.seam_remainder_size = []
        for k in range(2):
            X = self._lx[k]
            Y = self._ly[k] + self.incidence * X
            sp = self._spl[k]
            dp1, dp2 = sp["dp1"](self.nodes[k]), sp["dp2"](self.nodes[k])
            v0 = np.column_stack([np.zeros_like(X), X, Y])
            rigid = np.column_stack([np.zeros_like(X), c - beta * Y, d + beta * X])
            r1, r2 = dp1 - rigid, dp2 - 2 * k1 * rigid + beta * beta * v0
            self.seam_remainder_size.append((float(np.abs(r1).max()), float(np.abs(r2).max())))
            sp.update({name: make_interp_spline(self.nodes[k], arr, k=5, axis=0)
                       for name, arr in (("dp1r", r1), ("dp2r", r2))})

    # ------------------------------------------------------------ mean line and half thickness, paired at the true nose
    def _other_height(self, k, x):
        sp = self._spl[1 - k]["lx"]
        lo, hi = np.zeros_like(x), np.ones_like(x)
        xx = np.clip(x, sp(0.0), sp(1.0))
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            big = sp(mid) > xx
            hi, lo = np.where(big, mid, hi), np.where(big, lo, mid)
        return self._spl[1 - k]["ly"](0.5 * (lo + hi))

    def _u_of_x(self, k, x):
        """Profile parameter of skin k at chord station x (mm from the seam nose, seam scale)."""
        sp = self._spl[k]["lx"]
        x = np.atleast_1d(np.asarray(x, float))
        lo, hi = np.zeros_like(x), np.ones_like(x)
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            big = sp(mid) > x
            hi, lo = np.where(big, mid, hi), np.where(big, lo, mid)
        return 0.5 * (lo + hi)

    def _pair_skins(self):
        lm, lh, sq = {}, {}, {}
        self.x_max = {}
        for k in range(2):
            x = self._lx[k]
            m = 0.5 * (self._ly[k] + self._other_height(k, x))
            lm[k] = make_interp_spline(self.nodes[k], m, k=5)
            lh[k] = make_interp_spline(self.nodes[k], self._ly[k] - m, k=5)
            self.x_max[k] = float(x[-1])
            sq[k] = make_interp_spline(self.nodes[k], np.sqrt(np.clip(x, 0, None) / self.x_max[k]), k=5)
        # PROPOSAL rule 1: if a skin runs ahead of the LE point, split the section at its most forward point instead.
        # One skin may run ahead (either one); both running ahead (a notched nose) is not covered and is refused.
        ahead = []
        for k in range(2):
            uu = np.linspace(0, 0.2, 200001)
            x = self._spl[k]["lx"](uu)
            i = int(np.argmin(x))
            if x[i] < -NOSE_AHEAD_TOLERANCE_MM:
                ahead.append((k, i, uu, float(x[i])))
        if len(ahead) > 1:
            raise MorphRefusal(
                "Both skins run ahead of the attachment's leading-edge point (a notched nose: "
                f"{-ahead[0][3]:.3g} mm and {-ahead[1][3]:.3g} mm ahead of it along the chord). The section morph's "
                "true-nose pairing covers one skin running ahead. Cut the parent so the seam's leading-edge vertex is "
                "at (or within 1e-6 mm of) the section's most forward point.")
        xn, kb, ustar, u2 = 0.0, None, None, None
        for k, i, uu, _ in ahead:
            lx = self._spl[k]["lx"]
            lo, hi = uu[max(i - 1, 0)], uu[i + 1]
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                if lx(mid, 1) < 0:
                    lo = mid
                else:
                    hi = mid
            ustar = 0.5 * (lo + hi)
            xn, kb = float(lx(ustar)), k
            lo, hi = ustar, 0.2
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                if lx(mid) < 0:
                    lo = mid
                else:
                    hi = mid
            u2 = 0.5 * (lo + hi)
        self.true_nose_x = xn
        self.true_nose_skin = kb
        if kb is not None:
            lx, ly = self._spl[kb]["lx"], self._spl[kb]["ly"]
            uk = np.asarray(self.nodes[kb], float)
            extra = np.unique(np.r_[np.linspace(0, u2, 41), u2 + (uk[uk > u2][0] - u2) * np.linspace(0, 1, 9)[1:-1]])
            nodes = np.unique(np.r_[uk, extra])
            nodes = nodes[np.r_[True, np.diff(nodes) > 1e-9]]
            # at and beyond u2 the skin pairs with the other skin at the same chord station (recomputed here: the
            # first mean-line spline was built on the wrong pairing below u2 and is off near it)
            m = np.empty(len(nodes))
            inz = nodes < u2
            m[~inz] = 0.5 * (ly(nodes[~inz]) + self._other_height(kb, lx(nodes[~inz])))
            # below u2 it pairs with its own part across the true nose at the same chord station (vector bisection;
            # lx decreases on [0, u*] and increases on [u*, u2])
            uq = nodes[inz]
            xq = lx(uq)
            below = uq < ustar
            lo = np.where(below, ustar, 0.0)
            hi = np.where(below, u2, ustar)
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                go_up = (lx(mid) > xq) == below
                hi, lo = np.where(go_up, mid, hi), np.where(go_up, lo, mid)
            part = np.where(np.abs(uq - ustar) < 1e-12, uq, 0.5 * (lo + hi))
            m[inz] = 0.5 * (ly(uq) + ly(part))
            lm[kb] = make_interp_spline(nodes, m, k=5)
            lh[kb] = make_interp_spline(nodes, ly(nodes) - m, k=5)
            for k in range(2):
                nk = nodes if k == kb else np.asarray(self.nodes[k], float)
                xi = np.clip((self._spl[k]["lx"](nk) - xn) / (self.x_max[k] - xn), 0, None)
                root = np.sqrt(xi)
                if k == kb:
                    root = np.where(nk < ustar, -root, root)
                sq[k] = make_interp_spline(nk, root, k=5)
        self._mean, self._half, self._root_xi = lm, lh, sq

    def _check_nose_gap(self):
        """Both skins' u = 0 lines must be the same rim (the fit shares one nose column between them)."""
        s = np.linspace(0, self.reach, NOSE_GAP_SAMPLES)[:-1]
        u = np.zeros_like(s)
        gap = np.linalg.norm(self.evaluate_local(0, u, s)["P"] - self.evaluate_local(1, u, s)["P"], axis=-1)
        i = int(np.argmax(gap))
        self.nose_gap_mm = float(gap[i])
        if self.nose_gap_mm > NOSE_GAP_TOLERANCE_MM:
            # The usual cause: a chord direction off the section's own chord. The true-nose pairing then puts the law's
            # leading edge ahead of the cut's leading-edge vertex, and the two skins' elliptic terms, normalised over
            # slightly different chord extents, part toward the tip (twisted blunt with chord (1, 0, 0), 3.05 deg off:
            # 1.6e-6 mm at 20 mm reach, 2.7e-6 mm at 60 mm; along its own chord 1e-15 mm).
            off = math.degrees(math.atan(abs(self.incidence)))
            ahead = (f", which puts the law's leading edge {-self.true_nose_x:.3g} mm ahead of that vertex"
                     if self.true_nose_x < 0 else "")
            raise MorphRefusal(
                f"The section morph opens the nose: its two skins' leading-edge lines are {self.nose_gap_mm:.3g} mm "
                f"apart at s = {s[i]:.4g} mm (limit {NOSE_GAP_TOLERANCE_MM:g} mm). The chord direction given is "
                f"{off:.3g} deg off the section's own chord (the cut's leading-edge vertex to its trailing-edge mid "
                f"point){ahead}; a few tenths of a degree or more is the likely cause. Pass the section's own "
                "chord as chord_direction (perpendicular to the span), check that both parent skins start at the same leading-edge vertex of "
                "the cut and that the cut follows a constant parameter on each skin.")

    # ------------------------------------------------------------ the law functions cm, ch, ce, eps
    def _design_law(self):
        R, C, CP = self.reach, self.law_chord, self.seam_chord
        self.b = float(np.sqrt(self.rho / (4 * self.tip_plan_radius)))
        self._a_e = 2 * self.b * CP
        x50 = 0.5 * CP
        self.y_upper = float(self._spl[self.upper]["ly"](self._u_of_x(self.upper, x50))[0]) / CP
        self.y_lower = float(self._spl[self.lower]["ly"](self._u_of_x(self.lower, x50))[0]) / CP
        if self.y_lower >= 0 or self.y_upper <= 0:
            raise MorphRefusal(
                f"The section morph needs the upper skin above and the lower skin below the chord line at 50 % chord; "
                f"here they sit at {self.y_upper:.4g} and {self.y_lower:.4g} of the chord (camber larger than half the "
                f"thickness). Use a section whose camber at mid chord is "
                f"less than half its thickness.")
        self._hh = 0.5 * (self.y_upper - self.y_lower)
        self.symmetric = abs(0.5 * (self.y_upper + self.y_lower)) < SYMMETRIC_SWITCH * self._hh
        o = self.outline(np.array([0.0]))
        k1, k2 = float((o[4][0] - o[1][0]) / C), float((o[5][0] - o[2][0]) / C)
        self._j1, self._j2 = -2 * R * k1, R * R * (2 * k1**2 + 2 * k2)
        self._j0 = 1 - self._j1 + 0.5 * self._j2
        self.crown_a = {"upper": 2 * self.rho * R / (C * self.y_upper) ** 2,
                        "lower": 2 * self.rho * R / (C * self.y_lower) ** 2}
        self.crown_m = {name: a / self._j0 for name, a in self.crown_a.items()}
        self._trailing_edge_numbers()
        self._build_crowns()
        x_te = min(self.x_max[0], self.x_max[1])
        x = np.r_[0.0, np.geomspace(1e-4, 0.62 * (x_te - self.true_nose_x), 500)]
        uu = [self._u_of_x(k, x_te - x) for k in (self.upper, self.lower)]
        thickness = self._spl[self.upper]["ly"](uu[0]) - self._spl[self.lower]["ly"](uu[1])
        self._seam_te_thickness = make_interp_spline(x, thickness, k=3)
        self._seam_te_reach = float(x[-1])        # sampled range; deeper bead checks clip here (inactive there)
        self.validation_notes = []
        for k, report in enumerate(self.node_refinement):
            if not report["reached_target"]:
                self.validation_notes.append(
                    f"profile nodes of skin {k}: the refinement stopped after {NODE_REFINE_PASSES} halvings short of "
                    f"its target (tangent {report['tangent_after_deg']:.3g} deg against {NODE_TANGENT_TARGET_DEG:g}, "
                    f"nose curvature {report['nose_curvature_after']:.3g} against {NODE_NOSE_CURVATURE_TARGET:g})")
        lo, hi = VALIDATED_CHORD_MM
        if not lo * (1 - 1e-9) <= self.seam_chord <= hi * (1 + 1e-9):
            self.validation_notes.append(f"attachment chord {self.seam_chord:.4g} mm is outside the validated "
                                         f"{lo:g}-{hi:g} mm (the law's millimetre constants were set on those)")
        lo, hi = VALIDATED_REACH_MM
        if not lo * (1 - 1e-9) <= R <= hi * (1 + 1e-9):
            self.validation_notes.append(f"reach {R:.4g} mm is outside the validated {lo:g}-{hi:g} mm")

    def _trailing_edge_numbers(self):
        """The parent's trailing-edge numbers (morph-proposal3b section 3.1), on this law's own profile splines.

        te_thickness t0 (0 for a closed edge) and te_lam = max(0, 1 - t0 / rho): 0 for a strip rho thick or thicker
        (the blunt law, every sharp-edge term off). For te_lam > 0: te_vertical (the skins end with a vertical tangent:
        a round or blunter closed end) or a wedge of thickness slope te_slope; te_omega = 1 / (1 + (te_slope / 2)^2)
        (0 for a vertical tangent); te_half_thickness, the strip half thickness of the corner rule, becomes the virtual
        max(t0 / 2, te_omega rho / 2).
        """
        half = float(0.5 * (self._half[self.upper](1.0) - self._half[self.lower](1.0)))
        if not half > -TE_CLOSED_HALF_THICKNESS_MM:
            raise MorphRefusal(f"The section morph needs the upper skin above the lower one at the trailing edge (the "
                               f"skins cross there by {-2 * half:.3g} mm)")
        strip = half if half > TE_CLOSED_HALF_THICKNESS_MM else 0.0
        self.te_strip_half_thickness = strip
        self.te_thickness = 2 * strip
        lam = max(0.0, 1.0 - self.te_thickness / self.rho)
        self.te_lam = 0.0 if lam < TE_LAMBDA_SNAP else lam
        self.sharp_trailing_edge = self.te_thickness == 0.0
        self.te_vertical, self.te_slope, self.te_omega = False, None, None
        self._clamp_on = False
        if self.te_lam == 0.0:
            self.te_half_thickness = half                # the blunt law's own float
            return
        x_te = min(self.x_max[0], self.x_max[1])
        xs = np.array(TE_SECANT_DEPTHS_MM)
        uu = [self._u_of_x(k, x_te - xs) for k in (self.upper, self.lower)]
        rise = self._spl[self.upper]["ly"](uu[0]) - self._spl[self.lower]["ly"](uu[1]) - self.te_thickness
        secant = rise / xs
        self.te_vertical = bool(secant[0] > TE_VERTICAL_RATIO * secant[1] and secant[1] > TE_VERTICAL_RATIO * secant[2])
        self.te_slope = float(secant[0])
        self.te_omega = 0.0 if self.te_vertical else float(1.0 / (1.0 + (0.5 * self.te_slope) ** 2))
        self.te_half_thickness = max(strip, self.te_omega * self.rho / 2)
        self._clamp_on = not self.te_vertical
        if self._clamp_on:
            self._build_tau(x_te)
        else:
            self._root_t = {}
            for k in range(2):
                t = np.clip((self.x_max[k] - self._lx[k]) / (self.x_max[k] - self.true_nose_x), 0, None)
                t[-1] = 0.0
                self._root_t[k] = make_interp_spline(self.nodes[k], np.sqrt(t), k=5)

    def _build_tau(self, x_te):
        """tau(x) = (T_p(x) - t0) / x, the seam's thickness above its strip per mm of depth, as a quintic spline."""
        X = x_te - self.true_nose_x
        x0, n = TAU_FIRST_NODE_MM, TAU_NODES
        x = x0 * np.expm1(np.log1p(TAU_EXTENT * X / x0) * np.arange(1, n + 1) / n)
        edge = float(self._spl[self.upper]["ly"](1.0) - self._spl[self.lower]["ly"](1.0))

        def tau(depth):
            uu = [self._u_of_x(k, x_te - depth) for k in (self.upper, self.lower)]
            return (self._spl[self.upper]["ly"](uu[0]) - self._spl[self.lower]["ly"](uu[1]) - edge) / depth

        values = tau(x)
        near = tau(np.array(TAU_EDGE_DEPTHS_MM))
        self.te_tau0 = float(2 * near[0] - near[1])
        spline = make_interp_spline(np.r_[0.0, x], np.r_[self.te_tau0, values], k=5)
        self._tau = (spline, spline.derivative(1), spline.derivative(2), float(x[-1]))

    def _crown(self, v, a):
        """Crown guide G(v; a), v = 1 - s / R: G(0) = 0, G'(0) = a, the 2-jet of k^2 at the seam (v = 1)."""
        j1, j2 = self._j1, self._j2
        m = a / self._j0

        def quartic():
            bq, dq, eq = np.linalg.solve(np.array([[1., 1, 1], [2, 3, 4], [2, 6, 12]]), np.array([1 - a, j1 - a, j2]))
            return a * v + bq * v * v + dq * v * v * v + eq * v * v * v * v

        def power():
            w = 1 - v
            return (1 + j1 * (v - 1) + 0.5 * j2 * (v - 1) * (v - 1)) * (1 - w.pow(m))

        lo, hi = CROWN_M_WINDOW
        if m <= lo:
            return quartic()
        if m >= hi:
            return power()
        w = float(_smoothstep5((m - lo) / (hi - lo)))
        return (1 - w) * quartic() + w * power()

    def _k(self, s):
        o = self.outline(s)
        C = self.law_chord
        return _Jet(np.maximum((o[3] - o[0]) / C, 1e-300), (o[4] - o[1]) / C, (o[5] - o[2]) / C)

    def _crown_factor_exact(self, s, a):
        s = np.asarray(s, float)
        o = self.outline(s)
        C = self.law_chord
        k = _Jet((o[3] - o[0]) / C, (o[4] - o[1]) / C, (o[5] - o[2]) / C)
        v = _Jet(1 - s / self.reach, np.full_like(s, -1 / self.reach), np.zeros_like(s))
        return self._crown(v, a).sqrt() / k

    def _build_crowns(self):
        """F = sqrt(G) / k for each skin: closed form at nodes, C2 quintic Hermite between, the tip from a fit."""
        R = self.reach
        scale = min(1.0, R / 20.0)
        dfit = (1e-3 * scale, 0.4 * scale)
        t = np.linspace(0, 1, 1601)
        nodes = np.unique(np.r_[np.linspace(0, self.blend, 241), R * (1 - (1 - t) ** 2), self.trailing_reach,
                                R - np.geomspace(dfit[0], 0.5 * scale, 120)])
        nodes = nodes[(nodes >= 0) & (R - nodes >= dfit[0] - 1e-15)]
        nodes = nodes[np.r_[True, np.diff(nodes) > 1e-4 * scale]]
        dd = np.geomspace(dfit[0], dfit[1], 200)
        xs = np.r_[nodes, R]
        self._crown_factor, self.crown_tip_fit = {}, {}
        crowns = dict(self.crown_a)
        if self.symmetric:
            # the symmetric mean-line factor is the limit F - 2 a dF/da of the general one (y_u + y_l -> 0); dF/da by a
            # central difference in a
            a = 0.5 * (self.crown_a["upper"] + self.crown_a["lower"])
            crowns.update({"a+": a * (1 + SYMMETRIC_CM_STEP), "a-": a * (1 - SYMMETRIC_CM_STEP)})
        for name, a in crowns.items():
            with np.errstate(all="ignore"):
                at_nodes = self._crown_factor_exact(nodes, a)
                near_tip = self._crown_factor_exact(R - dd, a)
            at_nodes.v[0], at_nodes.d[0], at_nodes.dd[0] = 1.0, 0.0, 0.0      # exact seam limits
            c = np.polynomial.polynomial.polyfit(dd, near_tip.v, 7)
            residual = float(np.abs(np.polynomial.polynomial.polyval(dd, c) - near_tip.v).max())
            self.crown_tip_fit[name] = dict(value=float(c[0]), residual=residual)
            H = BPoly.from_derivatives(xs, np.vstack([np.column_stack(at_nodes.tup()), [c[0], -c[1], 2 * c[2]]]))
            self._crown_factor[name] = (H, H.derivative(1), H.derivative(2))

    def _factor(self, name, s):
        H = self._crown_factor[name]
        return _Jet(H[0](s), H[1](s), H[2](s))

    def _handover(self, ce):
        """S3: h = 1 - lam W((ce^2 - r0) / (1 - r0)), rule 3 and the clamp letting go toward the tip."""
        x = (ce * ce - HANDOVER_START) / (1.0 - HANDOVER_START)
        return 1.0 - self.te_lam * x.fn(*_smoothstep5_parts(x.v))

    def _rule3_fade(self, ce, k):
        """S4: f = 1 - lam (1 - W(log10(a / a0) / log10(a1 / a0))), a = 2 ce k A_E: rule 3 fades in with E's size."""
        a0, a1 = RULE3_FADE_MM
        amp = 2 * ce * k * self._a_e
        av = np.maximum(amp.v, 1e-300)
        ln10 = np.log(10.0)
        x = _Jet(np.log10(av), amp.d / (av * ln10), (amp.dd / av - (amp.d / av) ** 2) / ln10)
        x = (x - np.log10(a0)) / (np.log10(a1) - np.log10(a0))
        return 1.0 - self.te_lam * (1.0 - x.fn(*_smoothstep5_parts(x.v)))

    def _bead_shift(self, ce, k, ch, weight=None):
        """Extra shift of E's trailing-edge end so the thickness at each check depth stays at or below its seam value.

        At depth x_j (t_j = x_j / (k X)) the parent part is ch k T_p(x_j / k) and the E part 2 ce k A_E sqrt(1 - t_j)
        g(t_j; eps); the seam value T_p(x_j) leaves g at most G_j. g(t; e) = G has the closed-form solution
        e = c^2 / (1 - 2c), c = (t - G^2) / (2 G (1 - G)); the shift is a p-norm of the e_j over the depths.
        """
        tp = self._seam_te_thickness
        tp1, tp2 = tp.derivative(1), tp.derivative(2)
        X = 0.5 * (self.x_max[0] + self.x_max[1]) - self.true_nose_x
        shifts = []
        for xj in BEAD_DEPTHS_MM:
            t = xj / (k * X)
            tv = np.minimum(t.v, 0.6)
            y = xj / k
            yv = np.minimum(y.v, 0.6 * X)
            inner = y.fn(tp(yv), tp1(yv), tp2(yv))
            A = float(tp(min(xj, self._seam_te_reach))) - ch * k * inner
            with np.errstate(all="ignore"):
                xi = 1 - t
                xi = _Jet(np.maximum(xi.v, 0.3), xi.d, xi.dd)
                G = A / (2 * ce * k * self._a_e * xi.sqrt())
                Gv = G.v
                inactive = ~np.isfinite(Gv) | (Gv >= 0.98) | (t.v >= 0.5) | ~np.isfinite(G.d) | ~np.isfinite(G.dd)
                frozen = inactive | (Gv < 1e-6)
                Gs = _Jet(np.where(inactive, 0.5, np.maximum(Gv, 1e-6)), np.where(frozen, 0.0, G.d),
                          np.where(frozen, 0.0, G.dd))
                ts = _Jet(np.where(inactive, 0.01, t.v), np.where(inactive, 0.0, t.d), np.where(inactive, 0.0, t.dd))
                c = (ts - Gs * Gs) / (2 * Gs * (1 - Gs))
                cp = _soft_positive(c, BEAD_DELTA)
                r4 = cp / BEAD_C_CAP
                r4 = r4 * r4
                r4 = r4 * r4
                cc = cp / (1 + r4).pow(0.25)
                e = cc * cc / (1 - 2 * cc)
                # fade out as the depth nears mid chord at the tip
                z = (tv - 0.35) / 0.15
                live = (tv > 0.35) & (tv < 0.5)
                w = 1 - _smoothstep5(z)
                dw = np.where(live, -30 * z**2 * (1 - z) ** 2 / 0.15, 0.0)
                d2w = np.where(live, -60 * z * (1 - z) * (1 - 2 * z) / 0.15**2, 0.0)
                e = e * ts.fn(w, dw, d2w)
                if weight is not None:
                    e = e * weight
            e = _Jet(np.where(inactive, 0.0, e.v), np.where(inactive, 0.0, e.d), np.where(inactive, 0.0, e.dd))
            shifts.append(_Jet(np.maximum(e.v, 0.0), e.d, e.dd))
        # p-norm written as M (sum (e_j / M)^p)^(1/p), M the largest e_j (no under- or overflow in the jets)
        V = np.stack([e.v for e in shifts])
        Dv = np.stack([e.d for e in shifts])
        DDv = np.stack([e.dd for e in shifts])
        im = np.argmax(V, axis=0)[None]
        M = _Jet(np.take_along_axis(V, im, 0)[0], np.take_along_axis(Dv, im, 0)[0], np.take_along_axis(DDv, im, 0)[0])
        pos = M.v > 1e-120
        Ms = _Jet(np.where(pos, M.v, 1.0), np.where(pos, M.d, 0.0), np.where(pos, M.dd, 0.0))
        total = None
        for e in shifts:
            r = _Jet(np.where(pos, e.v, 0.0), np.where(pos, e.d, 0.0), np.where(pos, e.dd, 0.0)) / Ms
            live = r.v > 1e-12
            rp = _Jet(np.where(live, r.v, 1.0), np.where(live, r.d, 0.0), np.where(live, r.dd, 0.0)).pow(BEAD_NORM)
            rp = _Jet(np.where(live, rp.v, 0.0), np.where(live, rp.d, 0.0), np.where(live, rp.dd, 0.0))
            total = rp if total is None else total + rp
        total = _Jet(np.where(pos, total.v, 1.0), np.where(pos, total.d, 0.0), np.where(pos, total.dd, 0.0))
        shift = Ms * total.pow(1.0 / BEAD_NORM)
        return _Jet(np.where(pos, shift.v, 0.0), np.where(pos, shift.d, 0.0), np.where(pos, shift.dd, 0.0))

    def _bead_rate_crossing(self, lo, hi, limit, past_at_lo):
        """The station between lo and hi where rule 3's own d ln eps / ds crosses limit, by bisection. past_at_lo: at lo
        the rate is past the limit (above a positive limit, below a negative one). Only for _design_bead_onset, while
        no lead-in is set."""
        sign = 1.0 if limit > 0 else -1.0
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if (sign * self._solve(np.array([mid]))["lam"].d[0] > sign * limit) == past_at_lo:
                lo = mid
            else:
                hi = mid
        return hi

    def _design_bead_onset(self):
        """The bead lead-ins (BEAD_ONSET_*), one per span run where rule 3 raises ln eps faster than BEAD_ONSET_RATE,
        outermost first: (end station, where the rate falls back to the limit; the guide's ln eps there,
        BEAD_ONSET_BLEND above rule 3's; the factor on its levelling and release lengths, under 1 where the release
        would otherwise run past half way from the end station to the tip; its strength). The strength is
        W(2 x / BEAD_ONSET_BLEND), x the run's rise in excess of the limit (its rise in ln eps less BEAD_ONSET_RATE
        times its length): nothing for a run that barely exceeds the limit, so the law stays continuous in the reach
        as a lead-in appears, and 1 from half BEAD_ONSET_BLEND; times W(2 r - 1), r the half way to the tip in release
        lengths (the factor before its cap at 1): a lead-in whose release has no room before the tip fades away. A
        lead-in of no strength is dropped, so a law with none left is the law without lead-ins, bit for bit.

        Empty for a law that never rises that fast. A sharp-edge law (te_lam > 0) also gets its lead-outs
        (self._bead_outlet, _design_bead_outlets), and neither if it has no strip in the corner rule, real or virtual
        (a closed edge with a vertical tangent: eps4 = 0, ln eps starts from EPS_FLOOR and its rate says nothing)."""
        self._bead_onset = self._bead_outlet = ()
        if self.te_lam > 0 and not self.te_half_thickness > 0:
            return
        s = np.linspace(0.0, self.reach, BEAD_ONSET_SAMPLES)[1:-1]
        with np.errstate(all="ignore"):
            rate = self._solve(s)["lam"].d
        fast = rate > BEAD_ONSET_RATE
        onsets = []
        for i in np.flatnonzero(fast[:-1] & ~fast[1:]):
            end = self._bead_rate_crossing(float(s[i]), float(s[i + 1]), BEAD_ONSET_RATE, True)
            j = i
            while j > 0 and fast[j - 1]:
                j -= 1
            start = float(s[0])
            if j > 0:
                start = self._bead_rate_crossing(float(s[j - 1]), float(s[j]), BEAD_ONSET_RATE, False)
            lam = self._solve(np.array([start, end]))["lam"].v
            excess = float(lam[1] - lam[0]) - BEAD_ONSET_RATE * (end - start)
            room = 0.5 * (self.reach - end) / BEAD_ONSET_RELEASE_MM
            strength = float(_smoothstep5(2.0 * excess / BEAD_ONSET_BLEND) * _smoothstep5(2.0 * room - 1.0))
            if strength > 0:
                onsets.append((end, float(lam[1]) + BEAD_ONSET_BLEND, min(1.0, room), strength))
        outlets = self._design_bead_outlets(s, rate) if self.te_lam > 0 else ()
        self._bead_onset, self._bead_outlet = tuple(onsets[::-1]), outlets

    def _design_bead_outlets(self, s, rate):
        """The lead-outs of a sharp-edge law, from rule 3's own d ln eps / ds (rate) at the stations s: one per span
        run where ln eps falls faster than BEAD_ONSET_RATE and then stops falling that fast (rule 3 letting go again
        where its checks can be met), the mirror image of a lead-in: (start station, where the fall reaches the limit;
        the guide's ln eps there, BEAD_ONSET_BLEND above rule 3's; the factor on its levelling and release lengths,
        under 1 where the release would otherwise run past half way from the start station to the seam; its strength;
        its last station: the start station plus the levelling length before it and the span the guide's slope takes
        to come down from its top to BEAD_ONSET_BLEND below rule 3's value at the end of the run).

        The strength is a lead-in's (from the fall in excess of the limit and the room for the release, here before
        the seam), times W of the span between the last station and the hand-over station (ce^2 = HANDOVER_START) in
        release lengths: a lead-out with no room to end before the hand-over fades away. The run that reaches the tip
        (eps closing there) and a run that starts in the hand-over are the law's own: no lead-out."""
        slow = rate < -BEAD_ONSET_RATE
        handover = self.reach * HANDOVER_START ** (0.5 / CE_EXPONENT)
        outlets = []
        for i in np.flatnonzero(~slow[:-1] & slow[1:]):
            j = i + 1
            while j < len(s) - 1 and slow[j + 1]:
                j += 1
            if j == len(s) - 1 or s[i] >= handover:
                continue
            start = self._bead_rate_crossing(float(s[i]), float(s[i + 1]), -BEAD_ONSET_RATE, False)
            end = self._bead_rate_crossing(float(s[j]), float(s[j + 1]), -BEAD_ONSET_RATE, True)
            lam = self._solve(np.array([start, end]))["lam"].v
            excess = float(lam[0] - lam[1]) - BEAD_ONSET_RATE * (end - start)
            room = 0.5 * start / BEAD_ONSET_RELEASE_MM
            scale = min(1.0, room)
            top = float(lam[0]) + BEAD_ONSET_BLEND
            last = start + scale * BEAD_ONSET_LEVEL_MM[0] + (top - float(lam[1]) + BEAD_ONSET_BLEND) / BEAD_ONSET_SLOPE
            strength = float(_smoothstep5(2.0 * excess / BEAD_ONSET_BLEND) * _smoothstep5(2.0 * room - 1.0)
                             * _smoothstep5((handover - last) / (scale * BEAD_ONSET_RELEASE_MM)))
            if strength > 0:
                outlets.append((start, top, scale, strength, last))
        return tuple(outlets)

    def _bead_lead_in(self, lam, s):
        """ln eps with the bead lead-ins (and a sharp-edge law's lead-outs) added to rule 3's value lam (a jet in s).

        Each lead-in has a guide through its ln eps at the end station: a line of slope BEAD_ONSET_SLOPE whose slope
        eases to nothing, as slope (1 - r^2)^2, over the levelling length that straddles the end station. ln eps takes
        the C2 positive part of the guide's excess over rule 3's value (soft over BEAD_ONSET_BLEND), times the
        lead-in's strength and a C2 release that falls from 1 at the end station to 0 a release length past it. So
        ln eps is never below rule 3's; at full strength it follows the guide where that is BEAD_ONSET_BLEND or more
        above rule 3's value, rising at BEAD_ONSET_SLOPE at most; and it is rule 3's own, with all its derivatives,
        inboard of where the guide is BEAD_ONSET_BLEND below it and outboard of the release.

        A lead-out is the same read from the tip toward the seam, on the ln eps the lead-ins leave: its guide falls
        at BEAD_ONSET_SLOPE outboard of its start station, its release runs inboard of it, and a second C2 release
        takes it to nothing over a release length past its last station (where the guide is already below rule 3's
        unless ln eps kept falling)."""
        r0 = BEAD_ONSET_LEVEL_MM[0] / (BEAD_ONSET_LEVEL_MM[0] + BEAD_ONSET_LEVEL_MM[1])

        def eased(r):                                        # the integral of (1 - r^2)^2 from 0
            return r * (1 - r * r * (2 / 3 - r * r / 5))

        def led(lam, station, top, scale, strength, sign, last=None):
            before, length = scale * BEAD_ONSET_LEVEL_MM[0], scale * (BEAD_ONSET_LEVEL_MM[0] + BEAD_ONSET_LEVEL_MM[1])
            release = scale * BEAD_ONSET_RELEASE_MM
            x = sign * (s - station)                                         # sign -1: a lead-out, read from the tip
            r = np.clip(x / length + r0, 0.0, 1.0)                           # the guide's slope: (1 - r^2)^2 of full
            run = np.where(x < -before, x + before, length * eased(r)) - length * eased(r0)
            guide = _Jet(top + BEAD_ONSET_SLOPE * run, sign * BEAD_ONSET_SLOPE * (1 - r * r) ** 2,
                         -4 * BEAD_ONSET_SLOPE * r * (1 - r * r) / length)
            w0, w1, w2 = _smoothstep5_parts(x / release)
            hold = _Jet(strength * (1.0 - w0), -sign * strength * w1 / release, -strength * w2 / release**2)
            with np.errstate(all="ignore"):
                rise = _soft_positive(guide - lam, BEAD_ONSET_BLEND) * hold
            live = (x < release) & (rise.v > 0)
            if last is not None:
                w0, w1, w2 = _smoothstep5_parts((s - last) / release)
                rise = rise * _Jet(1.0 - w0, -w1 / release, -w2 / release**2)
                live = live & (s < last + release)
            return lam + _Jet(np.where(live, rise.v, 0.0), np.where(live, rise.d, 0.0), np.where(live, rise.dd, 0.0))

        for end, top, scale, strength in self._bead_onset:
            lam = led(lam, end, top, scale, strength, 1.0)
        for start, top, scale, strength, last in self._bead_outlet:
            lam = led(lam, start, top, scale, strength, -1.0, last)
        return lam

    def _solve(self, s):
        s = np.asarray(s, float)
        R = self.reach
        sc = np.clip(s, 0, R)
        sl = np.clip(s, 1e-6, R)
        fu, fl = self._factor("upper", sc), self._factor("lower", sc)
        if self.symmetric:
            # m(u) is zero, so cm multiplies nothing; it is the general formula's limit as y_u + y_l -> 0, so a
            # near-symmetric parent (just outside the switch) gets the same cm
            cm = 0.5 * (fu + fl) - (self._factor("a+", sc) - self._factor("a-", sc)) * (1 / SYMMETRIC_CM_STEP)
        else:
            cm = (self.y_upper * fu + self.y_lower * fl) / (self.y_upper + self.y_lower)
        crown = 0.5 * (self.y_upper * fu - self.y_lower * fl)
        x = np.clip(sc / R, 0, 1)
        n = CE_EXPONENT
        ce = _Jet(x**n, n * x ** (n - 1) / R, n * (n - 1) * x ** (n - 2) / R**2)
        k = self._k(sc)
        ch = (crown - ce * self.b) / self._hh
        chl = _Jet(np.maximum(ch.v, 1e-30), ch.d, ch.dd)
        lce = n * (_Jet(sl, np.ones_like(sl), np.zeros_like(sl)) / R).log()
        if self.te_lam > 0:
            sol = self._solve_sharp(cm, ch, chl, ce, k, lce, crown)
            if self._bead_onset or self._bead_outlet:      # lead-ins and lead-outs: eps at or above rule 3's
                lam = self._bead_lead_in(sol["lam"], sc)
                sol.update(lam=lam, bead=sol["bead"] + (lam.exp() - sol["lam"].exp()))
            return sol
        # SPEC4: eps4 = e1 e2 / (e1 + e2), e1 = width / (k C) (corner zone), e2 = (kappa t ch / (A_E ce))^2 with t the
        # trailing-edge half thickness (-> 0 at the tip as ch -> 0), in logs.
        l2 = 2 * (np.log(TE_STRIP_KAPPA * self.te_half_thickness / self._a_e) + chl.log() - lce)
        l1 = np.log(TE_CORNER_WIDTH_MM / self.law_chord) - k.log()
        lam4 = l1 + l2 - _logaddexp(l1, l2)
        shift = self._bead_shift(ce, k, ch)
        eps = lam4.exp() + shift
        if self._bead_onset:                               # the lead-in: eps at or above rule 3's (BEAD_ONSET_*)
            lam = self._bead_lead_in(eps.log(), sc)
            return dict(cm=cm, ch=ch, ce=ce, k=k, lam=lam, bead=lam.exp() - lam4.exp(), crown=crown)
        return dict(cm=cm, ch=ch, ce=ce, k=k, lam=eps.log(), bead=shift, crown=crown)

    def _solve_sharp(self, cm, ch, chl, ce, k, lce, crown):
        """The law functions with the sharp-edge terms (te_lam > 0): S1 virtual strip, S3 hand-over, S4 fade-in, the
        eps floor."""
        if self.te_half_thickness > 0:
            l2 = 2 * (np.log(TE_STRIP_KAPPA * self.te_half_thickness / self._a_e) + chl.log() - lce)
            l1 = np.log(TE_CORNER_WIDTH_MM / self.law_chord) - k.log()
            eps4 = (l1 + l2 - _logaddexp(l1, l2)).exp()
        else:                                             # no strip, real or virtual: e2 = 0, so eps4 = 0
            eps4 = _Jet(np.zeros_like(lce.v))
        handover = self._handover(ce)
        shift = self._bead_shift(ce, k, ch, handover * self._rule3_fade(ce, k))
        eps = eps4 + shift
        tiny = ~(eps.v > EPS_FLOOR)
        eps = _Jet(np.where(tiny, EPS_FLOOR, eps.v), np.where(tiny, 0.0, eps.d), np.where(tiny, 0.0, eps.dd))
        return dict(cm=cm, ch=ch, ce=ce, k=k, lam=eps.log(), bead=shift, crown=crown, handover=handover)

    def law(self, s):
        """Law functions at span stations s: cm, ch, ce, k, eps and the bead shift, each as (value, d/ds, d2/ds2)."""
        sol = self._solve(s)
        lam = sol["lam"]
        eps = lam.exp()
        out = {name: sol[name].tup() for name in ("cm", "ch", "ce", "k")}
        out["eps"] = eps.tup()
        out["bead_shift"] = sol["bead"].tup()
        return out

    # ------------------------------------------------------------ the surface
    def _ellipse(self, k, u, lx, lxu, lxuu, sol):
        Dn = self.x_max[k] - self.true_nose_x
        t = np.clip((self.x_max[k] - lx) / Dn, 0, None)
        tu, tuu = -lxu / Dn, -lxuu / Dn
        sq = self._root_xi[k]
        q0, q1, q2 = sq(u), sq(u, 1), sq(u, 2)
        l0, l1, l2 = sol["lam"].tup()
        A = self._a_e
        if self.te_lam > 0 and self.te_vertical:
            with np.errstate(all="ignore"):
                g, gt, gtt, gl, gtl, gll = _shifted_parabola(t, l0)
        else:
            g, gt, gtt, gl, gtl, gll = _shifted_parabola(t, l0)
        out = (A * q0 * g, A * (q1 * g + q0 * gt * tu),
               A * (q2 * g + 2 * q1 * gt * tu + q0 * (gtt * tu * tu + gt * tuu)),
               A * q0 * gl * l1, A * q0 * (gll * l1 * l1 + gl * l2), A * (q1 * gl * l1 + q0 * gtl * tu * l1))
        if not (self.te_lam > 0 and self.te_vertical):
            return out
        # a vertical-tangent edge where eps is at its floor: g = sqrt(t), taken from a quintic spline in u through the
        # skin's nodes (te_end's sqrt(1 - xi) is rounding noise where the chord parameter stalls), chosen per point
        idle = ~(l0 > np.log(1e-59))
        if not np.any(idle):
            return out
        rt = self._root_t[k]
        r0, r1, r2 = rt(u), rt(u, 1), rt(u, 2)
        zero = np.zeros(np.broadcast(np.asarray(u, float), np.asarray(l0, float)).shape)
        spline = (A * q0 * r0 + zero, A * (q1 * r0 + q0 * r1) + zero, A * (q2 * r0 + 2 * q1 * r1 + q0 * r2) + zero,
                  zero, zero, zero)
        idle = np.broadcast_to(idle, zero.shape)
        return tuple(np.where(idle, b, a + zero) for a, b in zip(out, spline))

    def _clamp(self, k, u, s, lx, lxu, lxuu, sol):
        """S5, the seam-thickness clamp: the reduction C of skin k's half thickness and its jets (C, C_u, C_uu, C_s,
        C_ss, C_us), so that x mm in from the trailing edge the section is never thicker than the seam x mm in.

        d = depth from the edge at seam scale, x = k d; H = ch t0 / 2 + d eta / 2 the half thickness before the clamp,
        L the seam's at depth x (at seam scale), rho = H / L - 1; C = Lam(s) w(u, s) L sp(rho; CLAMP_BAND) with sp the
        C2 positive part, w the chord-fraction and depth limits and Lam = lam W(s / (CLAMP_FADE_IN R)) h(s).
        """
        tau0, tau1, tau2, extent = self._tau
        zero = np.zeros(np.broadcast(np.asarray(u, float), np.asarray(s, float)).shape)
        Dn = self.x_max[k] - self.true_nose_x
        d = _Jet2(np.clip(self.x_max[k] - lx, 0, None) + zero, -lxu + zero, zero, -lxuu + zero, zero, zero)
        t = d * (1.0 / Dn)
        sq = self._root_xi[k]
        q = _Jet2(sq(u) + zero, sq(u, 1) + zero, zero, sq(u, 2) + zero, zero, zero)
        kk, ch, ce = (_Jet2.of_s(sol[name], zero) for name in ("k", "ch", "ce"))
        lam = _Jet2.of_s(sol["lam"], zero)
        e, se = lam.exp(), (0.5 * lam).exp()
        gamma = ((1.0 + e).sqrt() + se) / ((t + e).sqrt() + se)            # g(t; eps) / t

        def tau(x):
            xv = np.clip(x.v, 0, extent)
            return x.unary(tau0(xv), tau1(xv), tau2(xv))

        eta = ch * tau(d) + ce * (2 * self._a_e / Dn) * q * gamma            # thickness above the strip per mm of depth
        x = kk * d                                                            # depth in mm at the station
        taux = tau(x)
        t0 = self.te_thickness
        limit = x * taux + _Jet2(zero + t0, zero, zero, zero, zero, zero)  # the seam's thickness x mm in (2 L k)
        with np.errstate(all="ignore"):
            if t0 > 0:
                r = kk * (ch * t0 + d * eta) / limit - 1.0
                rho = _Jet2(*(np.nan_to_num(getattr(r, f) + zero, nan=0.0, posinf=0.0, neginf=0.0)
                              for f in ("v", "a", "b", "aa", "ab", "bb")))
            else:
                rho = eta / taux - 1.0                                        # closed edge: the depth cancels
        w = ((1.0 - t.smoothstep5(*CLAMP_CHORD_FRACTIONS)) * (1.0 - x.smoothstep5(*CLAMP_DEPTHS_MM)))
        weight = _Jet2(np.asarray(s, float) + zero, zero, np.ones_like(zero), zero, zero, zero).smoothstep5(
            0.0, CLAMP_FADE_IN * self.reach) * self.te_lam * _Jet2.of_s(sol["handover"], zero)
        c = weight * w * (limit * (0.5 / kk)) * rho.soft_positive(CLAMP_BAND)
        return [np.nan_to_num(getattr(c, f) + zero, nan=0.0, posinf=0.0, neginf=0.0)
                for f in ("v", "a", "aa", "b", "bb", "ab")]

    def evaluate_local(self, k, u, s):
        """Skin k (side index 0 or 1, not the chord ratio k(s)) at profile parameters u and span stations s (broadcast
        together) in the local frame.

        Returns a dict of P, Pu, Ps, Puu, Pus, Pss, each (..., 3) in (span, chord, up) relative to the cut nose.
        u runs 0 (nose) to 1 (trailing-edge strip corner), s from 0 (the cut) to the reach; the tip point s = reach is
        a degenerate row (use tip_point).
        """
        u, s = np.broadcast_arrays(np.asarray(u, float), np.asarray(s, float))
        if u.size and (u.min() < -1e-12 or u.max() > 1 + 1e-12):
            raise ValueError("profile parameter u must lie in [0, 1]")
        if s.size and (s.min() < -1e-12 or s.max() > self.reach * (1 + 1e-12)):
            raise ValueError("span station s must lie in [0, reach]")
        sp = self._spl[k]
        lx, lxu, lxuu = (sp["lx"](u, d) for d in range(3))
        m, mu, muu = (self._mean[k](u, d) for d in range(3))
        h, hu, huu = (self._half[k](u, d) for d in range(3))
        le, le1, le2, te, te1, te2 = self.outline(s)
        C = self.law_chord
        k0, k1, k2 = (te - le) / C, (te1 - le1) / C, (te2 - le2) / C
        sol = self._solve(s)
        c0, c1, c2 = sol["cm"].tup()
        h0, h1, h2 = sol["ch"].tup()
        e0, e1, e2 = sol["ce"].tup()
        E, Eu, Euu, Es, Ess, Eus = (self.sigma[k] * x for x in self._ellipse(k, u, lx, lxu, lxuu, sol))
        ly = c0 * m + h0 * h + e0 * E
        ly_s = c1 * m + h1 * h + e1 * E + e0 * Es
        ly_ss = c2 * m + h2 * h + e2 * E + 2 * e1 * Es + e0 * Ess
        ly_u = c0 * mu + h0 * hu + e0 * Eu
        ly_us = c1 * mu + h1 * hu + e1 * Eu + e0 * Eus
        ly_uu = c0 * muu + h0 * huu + e0 * Euu
        if self._clamp_on:
            Cc, Cu, Cuu, Cs, Css, Cus = (self.sigma[k] * x for x in self._clamp(k, u, s, lx, lxu, lxuu, sol))
            ly, ly_s, ly_ss = ly - Cc, ly_s - Cs, ly_ss - Css
            ly_u, ly_us, ly_uu = ly_u - Cu, ly_us - Cus, ly_uu - Cuu
        a, a_s, a_ss = le + k0 * lx, le1 + k1 * lx, le2 + k2 * lx
        a_u, a_us, a_uu = k0 * lxu, k1 * lxu, k0 * lxuu
        inc, slope, bow = self.incidence, self.slope, self.bow
        y = slope * s + 0.5 * bow * s * s + inc * a + k0 * ly
        y_s = slope + bow * s + inc * a_s + k1 * ly + k0 * ly_s
        y_ss = bow + inc * a_ss + k2 * ly + 2 * k1 * ly_s + k0 * ly_ss
        y_u = inc * a_u + k0 * ly_u
        y_us = inc * a_us + k1 * ly_u + k0 * ly_us
        y_uu = inc * a_uu + k0 * ly_uu
        one, zero = np.ones_like(s), np.zeros_like(s)
        base = dict(P=np.stack([s, a, y], -1), Pu=np.stack([zero, a_u, y_u], -1), Ps=np.stack([one, a_s, y_s], -1),
                    Puu=np.stack([zero, a_uu, y_uu], -1), Pus=np.stack([zero, a_us, y_us], -1),
                    Pss=np.stack([zero, a_ss, y_ss], -1))
        nose = (np.stack([le, slope * s + 0.5 * bow * s * s + inc * le], -1),
                np.stack([le1, slope + bow * s + inc * le1], -1), np.stack([le2, bow + inc * le2], -1))
        return self._seam_blend(k, u, s, base, nose, (k0, k1, k2))

    def _seam_blend(self, k, u, s, e, nose, scale):
        """The morph surface e (the dict evaluate_local returns, before the seam blend) made to meet the parent's first
        and second span derivatives at the cut.

        The rigid part of the correction (_seam_rigid: twist rate beta about the span axis, translation rates c, d) is
        carried: each station's section turns by theta(s) = beta Psi(s) about its own nose point (nose: its chord and
        up position and span derivatives) and moves by k(s) Psi(s) (c, d), Psi from _seam_fade, so the twist the
        parent has at the cut eases off over the blend and the turn it reached (beta blend / 2) is kept to the tip,
        where k = 0 and the nose is the tip point. The remainder rides the compact weights of _seam_compact."""
        beta, c, d = self.seam_rigid_rate
        Psi, w, w1 = self._seam_fade(s)
        k0, k1, k2 = scale
        th, th1, th2 = beta * Psi, beta * w, beta * w1
        cos, sin = np.cos(th)[..., None], np.sin(th)[..., None]
        g = lambda v: v[..., None]

        def turn(v):                                     # R(theta) on the (chord, up) part
            return np.stack([cos[..., 0] * v[..., 0] - sin[..., 0] * v[..., 1],
                             sin[..., 0] * v[..., 0] + cos[..., 0] * v[..., 1]], -1)

        def quarter(v):                                  # J: (chord, up) -> (-up, chord)
            return np.stack([-v[..., 1], v[..., 0]], -1)

        o, o1, o2 = nose
        V = e["P"][..., 1:] - o
        Vs = e["Ps"][..., 1:] - o1
        Vss = e["Pss"][..., 1:] - o2
        Vu, Vuu, Vus = e["Pu"][..., 1:], e["Puu"][..., 1:], e["Pus"][..., 1:]
        move = np.array([c, d])
        T = (g(k0 * Psi) * move, g(k1 * Psi + k0 * w) * move, g(k2 * Psi + 2 * k1 * w + k0 * w1) * move)
        out = {key: e[key].copy() for key in e}
        out["P"][..., 1:] = o + turn(V) + T[0]
        out["Pu"][..., 1:] = turn(Vu)
        out["Puu"][..., 1:] = turn(Vuu)
        out["Ps"][..., 1:] = o1 + turn(g(th1) * quarter(V) + Vs) + T[1]
        out["Pus"][..., 1:] = turn(g(th1) * quarter(Vu) + Vus)
        out["Pss"][..., 1:] = o2 + turn(g(th2) * quarter(V) + 2 * g(th1) * quarter(Vs) - g(th1 * th1) * V + Vss) + T[2]
        sp = self._spl[k]
        q1, q1u, q1uu = (sp["dp1r"](u, n) for n in range(3))
        q2, q2u, q2uu = (sp["dp2r"](u, n) for n in range(3))
        f1, f2 = self._seam_compact(s)
        out["P"] = out["P"] + q1 * g(f1[0]) + q2 * g(f2[0])
        out["Pu"] = out["Pu"] + q1u * g(f1[0]) + q2u * g(f2[0])
        out["Puu"] = out["Puu"] + q1uu * g(f1[0]) + q2uu * g(f2[0])
        out["Ps"] = out["Ps"] + q1 * g(f1[1]) + q2 * g(f2[1])
        out["Pus"] = out["Pus"] + q1u * g(f1[1]) + q2u * g(f2[1])
        out["Pss"] = out["Pss"] + q1 * g(f1[2]) + q2 * g(f2[2])
        return out

    def evaluate(self, k, u, s):
        """Skin k (source side index) at (u, s): P, Pu, Ps, Puu, Pus, Pss in world XYZ (mm)."""
        local = self.evaluate_local(k, u, s)
        out = {name: value @ self.frame for name, value in local.items()}
        out["P"] = out["P"] + self.nose
        return out

    @property
    def tip_point(self):
        """World XYZ of the closed tip (s = reach)."""
        return self.nose + self.tip_point_local @ self.frame

    def to_local(self, points):
        """World points to the law's local (span, chord, up) frame relative to the cut nose."""
        return (np.asarray(points, float) - self.nose) @ self.frame.T
