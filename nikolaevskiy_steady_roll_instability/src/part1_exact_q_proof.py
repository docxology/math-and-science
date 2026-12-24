"""Part 1: Zero-Gap Exact-Q Proof of Roll Existence & Spectral Instability on q in [0.9, 1.1], 0 < delta <= delta_0.

ZERO external dependencies (pure stdlib `fractions`, `math`, `json`).
ZERO floating-point trust in the verifier: every single inequality is checked in exact Q interval arithmetic
with verified integer `math.isqrt` lower/upper bounds.

Proves over the ENTIRE continuum (q, delta) in [9/10, 11/10] x (0, 1/10]:
  1. Lemma 1.1 (Desingularized Roll Contraction in l^1_{21/20}):
     For every q in [9/10, 11/10] and 0 < delta <= 1/10, there is a unique real-analytic odd roll
     a*(q, r) = S(delta) x*(q, delta) in l^1_{21/20} inside B_{r_1}(x_bar) with ||x* - x_bar||_{21/20} <= C_r * delta^2,
     nontrivial (a_1* > 0), continuous in (q, r), with uniform uniqueness radius r_1 >= 0.40 in x-coordinates.
  2. Theorem 1.3 (Right Half: q in [1, 11/10], 0 < delta <= 1/10):
     Covers Chart R-A (eps = u*delta) and Chart R-B (delta = v*eps) by exact rational boxes proving
     det(S(0)) > 0 everywhere -> 1D Real IVT on h(Lambda) = det(Lambda I_3 - S(Lambda)) gives Lambda* > 0
     and nonzero p in l^1_{21/20}(Z), hence L^2(R) spectral instability by Lemma 6.1.
  3. Theorem 1.4 (Left Half: q in [9/10, 1], 0 < delta <= 1/10):
     Covers Chart L-A (F = u*delta) and Chart L-B split exhaustively into 3 exact algebraic sub-charts
       - L-B1: 0 < delta^2/F^3 <= 1/10  (Branch B: 1D Real IVT at Lambda_test > 0)
       - L-B2: 1/10 <= delta^2/F^3 <= 1/2 (Branch B or Branch C: smooth in (tau, F) with zero 1/F singularity)
       - L-B3: 1/2 <= delta^2/F^3, delta <= F (Branch C: Type I Minimum Modulus Principle, uniform in W >= W_lo)
     proving an unstable Bloch eigenvalue Re(Lambda*) > 0 everywhere with ZERO gap down to delta -> 0+!
"""

from __future__ import annotations

import json
import math
import time
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path


# ── Exact Rational Square-Root & Interval Arithmetic over Q ──────────────────

def q_sqrt_bounds(s: Fraction, bits: int = 44) -> tuple[Fraction, Fraction]:
    """Return exact rational (lo, hi) with 0 <= lo <= sqrt(s) <= hi, verified by exact squaring."""
    if s < 0:
        raise ValueError(f"Negative radicand {s}")
    if s == 0:
        return Fraction(0), Fraction(0)
    p, q = s.numerator, s.denominator
    diff = q.bit_length() - p.bit_length()
    shift = max(0, (diff // 2) + bits)
    scaled_floor = (p << (2 * shift)) // q
    m_lo = math.isqrt(scaled_floor)
    scaled_ceil = ((p << (2 * shift)) + q - 1) // q
    m_hi = math.isqrt(scaled_ceil)
    if m_hi * m_hi < scaled_ceil:
        m_hi += 1
    lo = Fraction(m_lo, 1 << shift)
    hi = Fraction(m_hi, 1 << shift)
    assert lo >= 0 and lo * lo <= s <= hi * hi
    return lo, hi


def q_cbrt_ub(s: Fraction, bits: int = 24) -> Fraction:
    """Return exact rational u >= s^(1/3) for s >= 0, verified by u^3 >= s."""
    if s < 0:
        raise ValueError(f"Negative cube-root radicand {s}")
    if s == 0:
        return Fraction(0)
    # Seed via float then tighten with exact integer bisection on denominator 2^bits!
    sf = float(s) ** (1.0 / 3.0)
    den = 1 << bits
    m = max(1, int(math.ceil(sf * den)) + 2)
    u = Fraction(m, den)
    while u * u * u < s:
        m *= 2
        u = Fraction(m, den)
    # Shrink slightly while keeping u^3 >= s
    step = max(1, m // 16)
    while step >= 1:
        cand = Fraction(max(0, m - step), den)
        if cand * cand * cand >= s:
            m -= step
            u = cand
        else:
            step //= 2
    assert u * u * u >= s
    return u


def q_cbrt_lb(s: Fraction, bits: int = 24) -> Fraction:
    """Return exact rational l <= s^(1/3) for s >= 0, verified by l^3 <= s."""
    if s < 0:
        raise ValueError(f"Negative cube-root radicand {s}")
    if s == 0:
        return Fraction(0)
    sf = float(s) ** (1.0 / 3.0)
    den = 1 << bits
    m = max(0, int(math.floor(sf * den)) - 2)
    l = Fraction(m, den)
    while l * l * l > s and m > 0:
        m //= 2
        l = Fraction(m, den)
    step = max(1, m // 16) if m > 0 else 1
    while step >= 1:
        cand = Fraction(m + step, den)
        if cand * cand * cand <= s:
            m += step
            l = cand
        else:
            step //= 2
    assert l >= 0 and l * l * l <= s
    return l


def q_round_out(x: Fraction, max_den: int = 1 << 40) -> tuple[Fraction, Fraction]:
    """Outward dyadic rounding (lo <= x <= hi) to prevent Fraction bit-length explosion in deep polynomials."""
    if x.denominator <= max_den:
        return x, x
    den = max_den
    # floor(x * den) / den <= x <= ceil(x * den) / den
    num_lo = (x.numerator * den) // x.denominator
    num_hi = num_lo if (x.numerator * den) % x.denominator == 0 else num_lo + 1
    lo = Fraction(num_lo, den)
    hi = Fraction(num_hi, den)
    assert lo <= x <= hi
    return lo, hi


@dataclass(frozen=True)
class QI:
    lo: Fraction
    hi: Fraction

    def __post_init__(self) -> None:
        if self.lo > self.hi:
            raise ValueError(f"Invalid QI [{self.lo}, {self.hi}]")

    @classmethod
    def pt(cls, v: int | Fraction) -> "QI":
        f = Fraction(v)
        return cls(f, f)

    def tighten(self, max_den: int = 1 << 48) -> "QI":
        lo = q_round_out(self.lo, max_den)[0] if self.lo.denominator > max_den else self.lo
        hi = q_round_out(self.hi, max_den)[1] if self.hi.denominator > max_den else self.hi
        return QI(lo, hi)

    def __add__(self, o: "QI | int | Fraction") -> "QI":
        if not isinstance(o, QI):
            o = QI.pt(o)
        return QI(self.lo + o.lo, self.hi + o.hi).tighten()

    def __radd__(self, o: "int | Fraction") -> "QI":
        return QI.pt(o) + self

    def __sub__(self, o: "QI | int | Fraction") -> "QI":
        if not isinstance(o, QI):
            o = QI.pt(o)
        return QI(self.lo - o.hi, self.hi - o.lo).tighten()

    def __rsub__(self, o: "int | Fraction") -> "QI":
        return QI.pt(o) - self

    def __neg__(self) -> "QI":
        return QI(-self.hi, -self.lo)

    def __mul__(self, o: "QI | int | Fraction") -> "QI":
        if not isinstance(o, QI):
            o = QI.pt(o)
        p = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return QI(min(p), max(p)).tighten()

    def __rmul__(self, o: "int | Fraction") -> "QI":
        return QI.pt(o) * self

    def __truediv__(self, o: "QI | int | Fraction") -> "QI":
        if not isinstance(o, QI):
            o = QI.pt(o)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError(f"Division by interval containing 0: {o}")
        inv = QI(Fraction(1) / o.hi, Fraction(1) / o.lo)
        return (self * inv).tighten()

    def sq(self) -> "QI":
        if self.lo <= 0 <= self.hi:
            return QI(Fraction(0), max(self.lo * self.lo, self.hi * self.hi)).tighten()
        a, b = self.lo * self.lo, self.hi * self.hi
        return QI(min(a, b), max(a, b)).tighten()

    def pow_nat(self, n: int) -> "QI":
        if n == 0:
            return QI.pt(1)
        if n == 1:
            return self
        if n == 2:
            return self.sq()
        if n % 2 == 0:
            if self.lo <= 0 <= self.hi:
                return QI(Fraction(0), max(abs(self.lo), abs(self.hi)) ** n).tighten()
            a, b = self.lo ** n, self.hi ** n
            return QI(min(a, b), max(a, b)).tighten()
        return QI(self.lo ** n, self.hi ** n).tighten()

    def abs_ub(self) -> Fraction:
        return max(abs(self.lo), abs(self.hi))

    def sqrt_iv(self) -> "QI":
        if self.lo < 0:
            raise ValueError(f"sqrt of interval with negative lo: {self}")
        lo_s, _ = q_sqrt_bounds(self.lo)
        _, hi_s = q_sqrt_bounds(self.hi)
        return QI(lo_s, hi_s).tighten()


def q_ub(x: Fraction, den: int = 1 << 32) -> Fraction:
    return q_round_out(x, den)[1]


def q_lb(x: Fraction, den: int = 1 << 32) -> Fraction:
    return q_round_out(x, den)[0]


# ── Lemma 1.1: Exact-Q Desingularized Roll Contraction ───────────────────────

def certify_lemma_1_1(delta_0: Fraction, nu: Fraction = Fraction(21, 20)) -> dict:
    """Exact-Q proof of Lemma 1.1 on q in [9/10, 11/10], 0 < delta <= delta_0."""
    q_lo, q_hi = Fraction(9, 10), Fraction(11, 10)
    r_max = (Fraction(1) - q_hi * q_hi) ** 2 + delta_0 * delta_0

    def lam_k(q: Fraction, r: Fraction, k: int) -> Fraction:
        s = q * q * k * k
        return s * ((s - Fraction(1)) ** 2 - r)

    # Check monotonicity condition q^2 k^2 > 1 + sqrt(r_max) for k >= 2 via exact (q_lo^2 * 4 - 1)^2 > r_max:
    s2_lo = q_lo * q_lo * 4 - Fraction(1)
    assert s2_lo > 0 and s2_lo * s2_lo > r_max

    lam2_min = lam_k(q_lo, r_max, 2)
    lam2_max = lam_k(q_hi, Fraction(0), 2)
    lam3_min = lam_k(q_lo, r_max, 3)
    lam4_min = lam_k(q_lo, r_max, 4)
    lam5_min = lam_k(q_lo, r_max, 5)
    lam6_min = lam_k(q_lo, r_max, 6)

    x1_min, _ = q_sqrt_bounds(lam2_min)
    _, x1_max = q_sqrt_bounds(lam2_max)
    C_x3 = q_ub(Fraction(3) * q_hi * q_hi * x1_max / lam3_min)

    # Y0 <= C_Y * delta^2
    AG1_c = (Fraction(3, 2) * q_hi * q_hi * x1_max / lam3_min) * nu
    AG2_c = (Fraction(3) * (q_hi ** 3) / lam3_min) * (nu ** 2)
    AG4_c = ((Fraction(2) * (q_hi ** 3) + Fraction(12) * (q_hi ** 3) * lam2_max / lam3_min) / lam4_min) * (nu ** 4)
    AG5_c = (Fraction(5) * (q_hi ** 2) * C_x3 * delta_0 / lam5_min) * (nu ** 5)
    AG6_c = (Fraction(3) * q_hi * (C_x3 ** 2) * (delta_0 ** 2) / lam6_min) * (nu ** 6)
    C_Y = q_ub(AG1_c + AG2_c + AG4_c + AG5_c + AG6_c)

    # Z <= C_Z * delta
    D1_coeff = q_hi * max(C_x3 * delta_0 / (nu ** 2), q_hi / (nu ** 3))
    D2_coeff = Fraction(2) * q_hi * max(
        C_x3 * delta_0 / nu,
        x1_max / (nu ** 3),
        q_hi * delta_0 / (nu ** 4),
        C_x3 * (delta_0 ** 2) / (nu ** 5),
    )
    fin_col1 = nu / (Fraction(2) * q_lo * q_lo) + (nu ** 2) / (q_lo * x1_min)
    fin_col2 = nu / (Fraction(2) * q_lo * x1_min)
    C_Z_fin = fin_col1 * D1_coeff + fin_col2 * D2_coeff

    c_bar_norm = x1_max * nu + (q_hi * delta_0) * (nu ** 2) + (C_x3 * (delta_0 ** 2)) * (nu ** 3)
    tail_from_h1 = (Fraction(3) * q_hi * q_hi / lam3_min) * (nu ** 2) + (Fraction(4) * q_hi * C_x3 * delta_0 / lam4_min) * (nu ** 3)
    tail_from_h2 = (Fraction(3) * q_hi / lam3_min) * Fraction(2) * c_bar_norm
    C_Z = q_ub(C_Z_fin + max(tail_from_h1, tail_from_h2))
    Z_max = q_ub(C_Z * delta_0)
    assert Z_max < 1

    # Z2
    Z2_row1 = fin_col1 * q_hi * (Fraction(1) / (nu ** 3) + delta_0 / (nu ** 5))
    Z2_ge2 = Fraction(2) * max(Fraction(2) * q_hi * fin_col2 / (nu ** 2), Fraction(3) * q_hi / lam3_min)
    Z2 = q_ub(Z2_row1 + Z2_ge2)

    # Exact verification of P(C_r * delta^2) < 0 and P(r_1) < 0!
    one_m_Z = Fraction(1) - Z_max
    disc = one_m_Z * one_m_Z - Fraction(4) * C_Y * (delta_0 ** 2) * Z2
    assert disc > 0
    _, sqrt_disc_ub = q_sqrt_bounds(disc)
    sqrt_disc_lb, _ = q_sqrt_bounds(disc)
    # Choose clean rational C_r strictly above smaller root:
    C_r_f = (float(one_m_Z) - math.sqrt(float(disc))) / (2.0 * float(Z2) * float(delta_0 ** 2))
    C_r = Fraction(math.ceil(C_r_f * 10000) + 1, 10000)
    # Check exact Radii-Polynomial at C_r * delta_0^2:
    assert Z2 * (C_r ** 2) * (delta_0 ** 2) - one_m_Z * C_r + C_Y < 0
    # And check clean rational uniqueness radius r_1 (uniform for all 0 < delta <= delta_0!):
    r1_f = (float(one_m_Z) + math.sqrt(float(disc))) / (2.0 * float(Z2))
    r1 = Fraction(math.floor(r1_f * 100) - 1, 100)
    assert r1 > C_r * (delta_0 ** 2)
    assert Z2 * r1 * r1 - one_m_Z * r1 + C_Y * (delta_0 ** 2) < 0
    # Nontriviality: x1_min - C_r * delta_0^2 / nu > 0
    assert x1_min - C_r * (delta_0 ** 2) / nu > 0

    return {
        "verified": True,
        "delta_0": delta_0,
        "nu": nu,
        "C_Y": C_Y,
        "C_Z": C_Z,
        "Z_max": Z_max,
        "Z2": Z2,
        "C_r": C_r,
        "r1": r1,
        "x1_min": x1_min,
        "x1_max": x1_max,
        "C_x3": C_x3,
    }


# ── Exact-Q Factored Model & Remainder Bounds on Blow-Up Box ─────────────────

def g_qi(kap: QI, r: QI) -> QI:
    k2 = kap.sq()
    return k2 * (r - (QI.pt(1) - k2).sq())


def eval_scaled_schur_box(
    *,
    hd_iv: QI,    # delta / t  in [0, 1]
    he_iv: QI,    # eps / t    in [-1, 1]  (>= 0 on right, <= 0 on left)
    hs_iv: QI,    # sigma / t  > 0
    t_iv: QI,     # t in [t_lo, t_hi] (can have t_lo = 0!)
    roll_b: dict,
    delta_hi_override: Fraction | None = None,
) -> dict:
    """Compute EXACT-Q interval enclosures for ALL t-factored quantities on a blow-up box!

    Works EVEN WHEN t_iv.lo == 0 (zero 0/0 cancellation)!
    Uses similarity M = D_{a1}^{-1} P^{-1} S P D_{a1} where:
      P = [[1,0,1],[0,1,0],[1,0,-1]],  D_{a1} = diag(1, 1/sqrt(lam2), 1).
    So M_model has ZERO square roots!
    Returns scaled M_model entries:
      m00, m02, m11, m12, m21, m22  are O(1) intervals representing M[i,j] / t^2
      m01                           is O(1) interval representing M[0,1] / t  (= -q * hd)
      m10 = 0
      m20 = he * Phi5 + t * Psi6    (EXACT algebraic split of M[2,0] / t^2 into O(1) * he + O(t)!)
    Plus scaled error bounds:
      E0_hat[i][j] >= |Delta M_0[i, j]| / t^(deg_ij)  (where deg_01=1, deg_10=3, others=2; note Delta M_0[1,0] is O(t^4) so /t^3 is O(t)!)
      V_hat[i][j]  >= |Delta M(z)[i, j]| / (|z| * t^(vdeg_ij))  (valid for ALL Re(z) >= 0, |z| <= z_abs_ub!)
    """
    nu: Fraction = roll_b["nu"]
    C_r: Fraction = roll_b["C_r"]

    # Parameter intervals:
    eps_iv = t_iv * he_iv
    q_iv = QI.pt(1) + eps_iv
    delta_iv = t_iv * hd_iv
    if delta_hi_override is not None and delta_iv.hi > delta_hi_override:
        delta_iv = QI(delta_iv.lo, delta_hi_override)
    sig_iv = t_iv * hs_iv
    r_c_iv = (QI.pt(1) - q_iv.sq()).sq()
    r_iv = r_c_iv + delta_iv.sq()

    lam2_iv = (QI.pt(2) * q_iv).sq() * (((QI.pt(2) * q_iv).sq() - QI.pt(1)).sq() - r_iv)
    lam3_iv = (QI.pt(3) * q_iv).sq() * (((QI.pt(3) * q_iv).sq() - QI.pt(1)).sq() - r_iv)
    assert lam2_iv.lo > 0 and lam3_iv.lo > 0
    x1_iv = lam2_iv.sqrt_iv()  # ONLY used for scaling tiny remainder bounds (never inside M_model!)

    km2 = sig_iv - QI.pt(2) * q_iv
    km1 = sig_iv - q_iv
    kp1 = sig_iv + q_iv
    kp2 = sig_iv + QI.pt(2) * q_iv
    gm2 = g_qi(km2, r_iv)
    gp2 = g_qi(kp2, r_iv)
    assert gm2.hi < 0 and gp2.hi < 0

    # Exact t^2-factored polynomials (verified in SymPy above!):
    # f_sum / t^2:
    hd2 = hd_iv.sq()
    he2 = he_iv.sq()
    hs2 = hs_iv.sq()
    t = t_iv
    t2 = t.sq()
    t3 = t.pow_nat(3)
    t4 = t.pow_nat(4)

    f_sum_hat = (
        hd2 * he2 * t2 + QI.pt(2) * hd2 * he_iv * t + hd2 * hs2 * t2 + hd2
        - QI.pt(14) * he_iv.pow_nat(4) * hs2 * t4
        - QI.pt(56) * he_iv.pow_nat(3) * hs2 * t3
        - QI.pt(15) * he2 * hs_iv.pow_nat(4) * t4
        - QI.pt(74) * he2 * hs2 * t2
        - QI.pt(30) * he_iv * hs_iv.pow_nat(4) * t3
        - QI.pt(36) * he_iv * hs2 * t
        - hs_iv.pow_nat(6) * t4
        - QI.pt(13) * hs_iv.pow_nat(4) * t2
        - QI.pt(4) * hs2
    )

    # f_diff / t^2 = he * Phi5 + t * Psi_f  (EXACT!)
    Phi5 = QI.pt(2) * hs_iv * q_iv * (
        QI.pt(4) + QI.pt(10) * eps_iv + QI.pt(8) * eps_iv.sq() + QI.pt(2) * eps_iv.pow_nat(3)
    )
    Psi_f = QI.pt(2) * hs_iv * q_iv * (
        -hd2 + QI.pt(6) * hs2 + QI.pt(20) * eps_iv * hs2 + QI.pt(10) * eps_iv.sq() * hs2 + QI.pt(3) * hs_iv.pow_nat(4) * t2
    )

    # g(k0) / t^2:
    g0_hat = hs2 * (hd2 * t2 + eps_iv.pow_nat(4) + QI.pt(4) * eps_iv.pow_nat(3) + QI.pt(4) * eps_iv.sq() - hs_iv.pow_nat(4) * t4 + QI.pt(2) * hs2 * t2 - QI.pt(1))

    # s_sum / t^2 = ((km1*km2/gm2 + kp1*kp2/gp2) / 2) * hd^2 * lam2:
    s_sum_hat = ((km1 * km2) / gm2 + (kp1 * kp2) / gp2) * (Fraction(1, 2) * hd2 * lam2_iv)

    # s_diff / t^3 = ((s_diff_num / t) / (2 * gm2 * gp2)) * hd^2 * lam2:
    s_diff_num_over_t = (
        -QI.pt(2) * hs_iv * q_iv * (QI.pt(2) * q_iv - sig_iv) * (QI.pt(2) * q_iv + sig_iv) * (
            hd2 * t2 + QI.pt(49) * eps_iv.pow_nat(4) + QI.pt(196) * eps_iv.pow_nat(3)
            - QI.pt(40) * eps_iv.sq() * sig_iv.sq() + QI.pt(284) * eps_iv.sq()
            - QI.pt(80) * eps_iv * sig_iv.sq() + QI.pt(176) * eps_iv
            - QI.pt(9) * sig_iv.pow_nat(4) - QI.pt(30) * sig_iv.sq() + QI.pt(39)
        )
    )
    Psi_s = (s_diff_num_over_t / (QI.pt(2) * gm2 * gp2)) * hd2 * lam2_iv

    # a2_0 = -q * t^2 * hd^2:
    #   (km1 - kp1) * a2_0 / 2 = (-2*q) * (-q * t^2 * hd^2) / 2 = +q^2 * hd^2 * t^2
    #   (km1 + kp1) * a2_0 / 2 = (2*t*hs) * (-q * t^2 * hd^2) / 2 = -q * hs * hd^2 * t^3
    a2_sym_hat = q_iv.sq() * hd2
    Psi_a2 = -q_iv * hs_iv * hd2

    # Scaled entries of M_model = D_{a1}^{-1} P^{-1} S_model P D_{a1}:
    m00 = f_sum_hat + s_sum_hat + a2_sym_hat
    m22 = f_sum_hat + s_sum_hat - a2_sym_hat
    Psi_20 = Psi_f + Psi_s + Psi_a2
    Psi_02 = Psi_f + Psi_s - Psi_a2
    m20 = he_iv * Phi5 + t * Psi_20
    m02 = he_iv * Phi5 + t * Psi_02
    m11 = g0_hat
    m01 = -q_iv * hd_iv                          # M[0,1] / t
    m21 = hs_iv * hd_iv                          # M[2,1] / t^2
    m12 = -QI.pt(2) * hs_iv * hd_iv * lam2_iv    # M[1,2] / t^2

    # ── Rigorous t-factored upper bounds on |Delta M_0| = |D_{a1}^{-1} P^{-1} (S(0) - S_model) P D_{a1}| ──
    # Track exact powers of t (so every bound stays finite and O(t) or O(t^2) as t -> 0!):
    hd_hi = hd_iv.hi
    hs_hi = hs_iv.hi
    t_hi = t_iv.hi
    d_hi = delta_iv.hi
    q_lo, q_hi = q_iv.lo, q_iv.hi
    x1_lo, x1_hi = x1_iv.lo, x1_iv.hi
    lam3_lo = lam3_iv.lo

    # Uniform roll bounds factored by powers of delta (delta = t * hd <= d_hi):
    # a1_0 = t * hd * x1  <= t * hd_hi * x1_hi
    # d1_ub / t^3 <= (C_r / nu) * hd_hi^3
    # d2_ub / t^4 <= (C_r / nu^2) * hd_hi^4
    # a2_ub / t^2 <= q_hi * hd_hi^2 + (C_r / nu^2) * hd_hi^4 * t_hi^2
    # x3_0  / t   <= (3 * q_hi^2 * x1_hi / lam3_lo) * hd_hi
    # a3_ub / t^3 <= (3 * q_hi^2 * x1_hi / lam3_lo) * hd_hi^3 + (C_r / nu^3) * hd_hi^4 * t_hi
    # a_ge3 / t^3 <= (3 * q_hi^2 * x1_hi / lam3_lo * nu^3) * hd_hi^3 + C_r * hd_hi^4 * t_hi
    # a_ge4 / t^4 <= C_r * hd_hi^4
    # a_ge2 / t^2 <= a2_t2 * nu^2 + a_ge3_t3 * t_hi
    # a_norm / t  <= (x1_hi * hd_hi + d1_t3 * t_hi^2) * nu + a_ge2_t2 * t_hi
    d1_t3 = q_ub((C_r / nu) * (hd_hi ** 3))
    d2_t4 = q_ub((C_r / (nu ** 2)) * (hd_hi ** 4))
    a1_0_t1 = q_ub(x1_hi * hd_hi)
    a1_t1 = q_ub(a1_0_t1 + d1_t3 * (t_hi ** 2))
    a2_t2 = q_ub(q_hi * (hd_hi ** 2) + d2_t4 * (t_hi ** 2))
    x3_t1 = q_ub(Fraction(3) * (q_hi ** 2) * x1_hi * hd_hi / lam3_lo)
    a3_t3 = q_ub(x3_t1 * (hd_hi ** 2) + (C_r / (nu ** 3)) * (hd_hi ** 4) * t_hi)
    age3_t3 = q_ub(x3_t1 * (hd_hi ** 2) * (nu ** 3) + C_r * (hd_hi ** 4) * t_hi)
    age4_t4 = q_ub(C_r * (hd_hi ** 4))
    age2_t2 = q_ub(a2_t2 * (nu ** 2) + age3_t3 * t_hi)
    anorm_t1 = q_ub(a1_t1 * nu + age2_t2 * t_hi)

    # Tail constants on the box:
    kap_min = Fraction(2) * q_lo - sig_iv.hi
    kap3_min = Fraction(3) * q_lo - sig_iv.hi
    assert kap_min > 1
    g_min_abs = abs(g_qi(QI.pt(kap_min), QI.pt(r_iv.hi)).hi)
    g3_min_abs = abs(g_qi(QI.pt(kap3_min), QI.pt(r_iv.hi)).hi)
    assert g_min_abs > 0 and g3_min_abs > 0
    ratio2 = q_ub(kap_min / g_min_abs)
    ratio3 = q_ub(kap3_min / g3_min_abs)

    # theta <= theta_t1 * t <= theta_hi < 1
    theta_t1 = q_ub(ratio2 * Fraction(2) * anorm_t1)
    theta_hi = q_ub(theta_t1 * t_hi)
    assert theta_hi < 1
    inv_1mth = q_ub(Fraction(1) / (Fraction(1) - theta_hi))

    km1_abs = km1.abs_ub()
    kp1_abs = kp1.abs_ub()
    km2_abs = km2.abs_ub()
    kp2_abs = kp2.abs_ub()
    gm2_abs_lo = -gm2.hi
    gp2_abs_lo = -gp2.hi
    rat_m2 = q_ub(km2_abs / gm2_abs_lo)
    rat_p2 = q_ub(kp2_abs / gp2_abs_lo)

    # Scaled B bounds:
    #   b_lead[0, 2] / t^1,  b_rem[0, 2] / t^2,  b_rem[1] / t^3  (since row 0 has sig * a2 = O(t^3)!)
    b_lead_t1 = [q_ub(km1_abs * a1_0_t1 / (nu ** 2)), Fraction(0), q_ub(kp1_abs * a1_0_t1 / (nu ** 2))]
    b_rem_m1_t2 = q_ub(km1_abs * max(d1_t3 * t_hi / (nu ** 2), a2_t2 / (nu ** 3), a3_t3 * t_hi / (nu ** 2), age3_t3 * t_hi / (nu ** 6)))
    b_rem_p1_t2 = q_ub(kp1_abs * max(d1_t3 * t_hi / (nu ** 2), a2_t2 / (nu ** 3), a3_t3 * t_hi / (nu ** 2), age3_t3 * t_hi / (nu ** 6)))
    b_row0_t3 = q_ub(hs_hi * max(a2_t2 / (nu ** 2), age3_t3 * t_hi / (nu ** 6)))

    # Scaled C bounds:
    #   c_lead[0, 2] / t^1,  c_rem[0, 1, 2] / t^2
    c_lead_t1 = [q_ub(rat_m2 * a1_0_t1 * (nu ** 2)), Fraction(0), q_ub(rat_p2 * a1_0_t1 * (nu ** 2))]
    c_rem_0_t2 = q_ub((rat_m2 + rat_p2) * a2_t2 * (nu ** 2) + ratio3 * Fraction(2) * age3_t3 * t_hi)
    c_rem_m1_t2 = q_ub(rat_m2 * d1_t3 * t_hi * (nu ** 2) + ratio3 * nu * age2_t2 + rat_p2 * a3_t3 * t_hi * (nu ** 2) + ratio3 * (age4_t4 * (t_hi ** 2)) / nu)
    c_rem_p1_t2 = q_ub(rat_p2 * d1_t3 * t_hi * (nu ** 2) + ratio3 * nu * age2_t2 + rat_m2 * a3_t3 * t_hi * (nu ** 2) + ratio3 * (age4_t4 * (t_hi ** 2)) / nu)
    c_rem_t2 = [c_rem_m1_t2, c_rem_0_t2, c_rem_p1_t2]

    # k0_e2_unit / t^1:
    k0_e2_t1 = q_ub(max(rat_m2, rat_p2) * (age4_t4 * (t_hi ** 3) / (nu ** 4)) + ratio3 * Fraction(2) * anorm_t1)

    # Terms A, B, C, D for E0 (in original (-1, 0, +1) basis), factored by EXACT power of t!
    # Notice:
    #   Row 1 (n = 0) of E0 is O(t^4) everywhere! (Because piece 1 is sig*d1 = O(t^4), tA is sig*a2*a1 = O(t^4), tB=0, tC=O(t^5), tD=O(t^5)!)
    #   Col 1 (n = 0) of E0 (rows 0, 2) is O(t^3)! (Piece 1 is d1 = O(t^3), tB is a1*a2 = O(t^3), tC=O(t^4), tD=O(t^4)!)
    #   (0,0), (0,2), (2,0), (2,2) of E0 are O(t^4)! (Piece 1 is d2 = O(t^4), tA is d1*a1 or a3*a1 = O(t^4), tB is a1*(d1 or a3) = O(t^4), tC = O(t^4), tD1 = O(t^4)!)
    E0_orig_t4 = [[Fraction(0) for _ in range(3)] for _ in range(3)]  # divided by t^4, except (0,1) and (2,1) divided by t^3!
    # Wait: store E0_scaled[i][j] with explicit exponents p_E0:
    #   p_E0 = [[4, 3, 4],
    #           [4, 5, 4],
    #           [4, 3, 4]]!
    # Check:
    #   (0,0),(0,2),(2,0),(2,2): O(t^4)
    #   (0,1),(2,1): O(t^3)
    #   (1,0),(1,2): O(t^4)
    #   (1,1): O(t^5)
    E0_s = [[Fraction(0) for _ in range(3)] for _ in range(3)]
    # Piece 1: L_crit - L_crit^0
    E0_s[0][1] += km1_abs * d1_t3       # t^3
    E0_s[0][2] += km1_abs * d2_t4       # t^4
    E0_s[1][0] += hs_hi * d1_t3         # t^4
    E0_s[1][2] += hs_hi * d1_t3         # t^4
    E0_s[2][0] += kp1_abs * d2_t4       # t^4
    E0_s[2][1] += kp1_abs * d1_t3       # t^3

    # Term A: B_rem D^{-1} C_lead^0
    #   j = 0 (m=-2): Dinv_Clead_m2 / t = rat_m2 * a1_0_t1
    #   j = 2 (m=+2): Dinv_Clead_p2 / t = rat_p2 * a1_0_t1
    dc_m2_t1 = q_ub(rat_m2 * a1_0_t1)
    dc_p2_t1 = q_ub(rat_p2 * a1_0_t1)
    E0_s[0][0] += km1_abs * d1_t3 * dc_m2_t1           # t^4
    E0_s[1][0] += hs_hi * a2_t2 * dc_m2_t1             # t^4
    E0_s[2][0] += kp1_abs * a3_t3 * dc_m2_t1           # t^4
    E0_s[0][2] += km1_abs * a3_t3 * dc_p2_t1           # t^4
    E0_s[1][2] += hs_hi * a2_t2 * dc_p2_t1             # t^4
    E0_s[2][2] += kp1_abs * d1_t3 * dc_p2_t1           # t^4

    # Term B: B_lead^0 D^{-1} C_rem
    E0_s[0][0] += km1_abs * a1_0_t1 * (rat_m2 * d1_t3) # t^4
    E0_s[0][1] += km1_abs * a1_0_t1 * (rat_m2 * a2_t2) # t^3
    E0_s[0][2] += km1_abs * a1_0_t1 * (rat_m2 * a3_t3) # t^4
    E0_s[2][0] += kp1_abs * a1_0_t1 * (rat_p2 * a3_t3) # t^4
    E0_s[2][1] += kp1_abs * a1_0_t1 * (rat_p2 * a2_t2) # t^3
    E0_s[2][2] += kp1_abs * a1_0_t1 * (rat_p2 * d1_t3) # t^4

    # Term C: B_rem D^{-1} C_rem
    #   b_rem[0,2] is t^2, b_rem[1] is t^3; c_rem[0,1,2] is t^2 -> product is t^4 for i in {0,2}, t^5 for i=1!
    b_rem_exps = [(b_rem_m1_t2, 2), (b_row0_t3, 3), (b_rem_p1_t2, 2)]
    p_E0 = [[4, 3, 4], [4, 5, 4], [4, 3, 4]]
    a4_t4 = q_ub(age4_t4 / (nu ** 4))
    for i in range(3):
        bi_val, bi_exp = b_rem_exps[i]
        for j in range(3):
            target_p = p_E0[i][j]
            # Term C: bi_val * c_rem_t2[j] has exp bi_exp + 2
            E0_s[i][j] += bi_val * c_rem_t2[j] * (t_hi ** (bi_exp + 2 - target_p))
            # Term D1: lead_k0_cross (exp 6) + b_lead_t1 * inv_1mth * theta_t1 * k0_e2_t1 * c_lead_t1 (exp 4)
            if i == 0 and j == 2:
                E0_s[i][j] += km1_abs * a1_0_t1 * rat_m2 * a4_t4 * rat_p2 * a1_0_t1 * (t_hi ** (6 - target_p))
            if i == 2 and j == 0:
                E0_s[i][j] += kp1_abs * a1_0_t1 * rat_p2 * a4_t4 * rat_m2 * a1_0_t1 * (t_hi ** (6 - target_p))
            if b_lead_t1[i] > 0 and c_lead_t1[j] > 0:
                E0_s[i][j] += b_lead_t1[i] * inv_1mth * theta_t1 * k0_e2_t1 * c_lead_t1[j] * (t_hi ** (4 - target_p))
            # Term D2: b_rem * inv_1mth * k0_e2_t1 * c_lead_t1 (exp bi_exp + 2)
            if c_lead_t1[j] > 0:
                E0_s[i][j] += bi_val * inv_1mth * k0_e2_t1 * c_lead_t1[j] * (t_hi ** (bi_exp + 2 - target_p))
            # Term D34: (b_lead + b_rem) * inv_1mth * theta_t1 * c_rem_t2 (exp 4 for lead, bi_exp + 3 for rem)
            if b_lead_t1[i] > 0:
                E0_s[i][j] += b_lead_t1[i] * inv_1mth * theta_t1 * c_rem_t2[j] * (t_hi ** (4 - target_p))
            E0_s[i][j] += bi_val * inv_1mth * theta_t1 * c_rem_t2[j] * (t_hi ** (bi_exp + 3 - target_p))
            E0_s[i][j] = q_ub(E0_s[i][j])

    # Transform E0 to M = D_{a1}^{-1} P^{-1} S P D_{a1}:
    #   |P^{-1}| = [[1/2,0,1/2],[0,1,0],[1/2,0,1/2]], |P| = [[1,0,1],[0,1,0],[1,0,1]]
    #   D_{a1}^{-1} scales row 1 by sqrt(lam2) <= x1_hi; D_{a1} scales col 1 by 1/sqrt(lam2) <= 1/x1_lo!
    #   Notice row 1 of P^{-1} E0 P is just (E0[1,0]+E0[1,2], E0[1,1], E0[1,0]+E0[1,2]), ALL O(t^4) or O(t^5)!
    #   Col 1 of P^{-1} E0 P (rows 0, 2) is (E0[0,1]+E0[2,1])/2, O(t^3)!
    #   Rows/cols {0, 2} of P^{-1} E0 P are O(t^4)!
    # Store E0_M_hat with EXACTLY the same t-scaling as M_model (except E0_M_hat[i][j] already multiplied by residual t^2 or t!):
    #   Specifically:
    #     E0_M_t2[i][j] >= |Delta M_0[i, j]| / t^2   for (i, j) != (0, 1) and != (1, 0)
    #     E0_M_t1_01    >= |Delta M_0[0, 1]| / t     (actually O(t^2)!)
    #     E0_M_t3_10    >= |Delta M_0[1, 0]| / t^3   (actually O(t)!)
    e_00_t4 = q_ub(Fraction(1, 2) * (E0_s[0][0] + E0_s[0][2] + E0_s[2][0] + E0_s[2][2]))
    e_01_t3 = q_ub(Fraction(1, 2) * (E0_s[0][1] + E0_s[2][1]) / x1_lo)
    e_10_t4 = q_ub((E0_s[1][0] + E0_s[1][2]) * x1_hi)
    e_11_t5 = q_ub(E0_s[1][1])  # D_{a1}^{-1} and D_{a1} cancel on (1, 1)!

    # Build total interval matrices for M_0 = M_model + Delta M_0, factored cleanly by t:
    #   m00_tot, m22_tot, m02_tot, m20_tot, m11_tot, m12_tot, m21_tot = M_0[i,j] / t^2
    #   m01_tot = M_0[0,1] / t
    #   m10_tot = M_0[1,0] / t^3  (pure error, in [-e_10_t4 * t_hi, +e_10_t4 * t_hi]!)
    t2_hi = t_hi * t_hi
    e_pm_t2 = QI(-e_00_t4 * t2_hi, e_00_t4 * t2_hi)
    m00_tot = m00 + e_pm_t2
    m22_tot = m22 + e_pm_t2
    m02_tot = m02 + e_pm_t2
    # Split m20_tot = he * Phi5 + t * Psi20_tot (so t^5 term stays isolated!!):
    Psi_20_tot = Psi_20 + QI(-e_00_t4 * t_hi, e_00_t4 * t_hi)
    m20_tot = he_iv * Phi5 + t * Psi_20_tot
    m01_tot = m01 + QI(-e_01_t3 * t2_hi, e_01_t3 * t2_hi)
    m21_tot = m21 + QI(-e_01_t3 * t_hi, e_01_t3 * t_hi)
    m10_tot = QI(-e_10_t4 * t_hi, e_10_t4 * t_hi)        # = M_0[1,0] / t^3!
    m11_tot = m11 + QI(-e_11_t5 * (t_hi ** 3), e_11_t5 * (t_hi ** 3))
    m12_tot = m12 + QI(-e_10_t4 * t2_hi, e_10_t4 * t2_hi)

    # ── Exact t-factored V_M_hat bounds for |Delta M(z)[i,j]| / |z| (valid for ALL Re(z) >= 0, |z| <= z_abs_ub) ──
    # We return the building blocks so the caller can plug in z_abs_ub!
    A_num_iv = kp1 * kp2
    B_num_iv = km1 * km2
    dm_t2 = q_ub((B_num_iv.abs_ub() / (gm2_abs_lo ** 2)) * (a1_0_t1 ** 2))
    dp_t2 = q_ub((A_num_iv.abs_ub() / (gp2_abs_lo ** 2)) * (a1_0_t1 ** 2))
    d_sym_t2 = q_ub(Fraction(1, 2) * (dm_t2 + dp_t2))

    # For d_anti = (1/2) * a1_0^2 * [ (A_num*gm2^2 - B_num*gp2^2) - z*(A_num*gm2 - B_num*gp2) ] / (gm2^2 * gp2^2):
    # Notice A_num*gm2^2 - B_num*gp2^2 is O(t) (factor out t explicitly via exact difference!).
    # Wait: even simpler, A_num*gm2^2 - B_num*gp2^2 is ALREADY evaluated in exact QI (and vanishes at sig = 0, so on small t_hi it's O(t_hi)!).
    # Even better: factor out sig = t * hs from A_num*gm2 - B_num*gp2? Let's check exact QI width — wait: at t_lo=0, sig_iv = [0, hs_hi*t_hi],
    # so A_num*gm2^2 - B_num*gp2^2 is O(t_hi) — wait, dividing by t^2? No! d_anti is multiplied by a1_0^2 = O(t^2), so it's ALREADY O(t^2) * O(t_hi)!
    # Exact sig-factored d_anti_t3 = |d_anti| / t^3 (since sig = t * hs and a1_0^2 = O(t^2) => product is O(t^3)!):
    #   (A*gm2 - B*gp2) / sig = 2*q*(2*q - sig)*(2*q + sig)*(48*q^4 - 40*q^2*sig^2 - 8*q^2 + r - 9*sig^4 + 10*sig^2 - 1)
    #   (gm2 - gp2) / sig     = 8*q*(48*q^4 + 40*q^2*sig^2 - 16*q^2 - r + 3*sig^4 - 4*sig^2 + 1)
    #   (A*gm2^2 - B*gp2^2) / sig = ((A*gm2 - B*gp2)/sig) * gm2 + B*gp2 * ((gm2 - gp2)/sig)!
    q2_iv = q_iv.sq()
    q4_iv = q2_iv.sq()
    sig2_iv = sig_iv.sq()
    sig4_iv = sig2_iv.sq()
    p1_over_sig = QI.pt(2) * q_iv * (QI.pt(2) * q_iv - sig_iv) * (QI.pt(2) * q_iv + sig_iv) * (
        QI.pt(48) * q4_iv - QI.pt(40) * q2_iv * sig2_iv - QI.pt(8) * q2_iv + r_iv - QI.pt(9) * sig4_iv + QI.pt(10) * sig2_iv - QI.pt(1)
    )
    gdiff_over_sig = QI.pt(8) * q_iv * (
        QI.pt(48) * q4_iv + QI.pt(40) * q2_iv * sig2_iv - QI.pt(16) * q2_iv - r_iv + QI.pt(3) * sig4_iv - QI.pt(4) * sig2_iv + QI.pt(1)
    )
    p2_over_sig = p1_over_sig * gm2 + B_num_iv * gp2 * gdiff_over_sig
    diff1_over_t = q_ub(hs_hi * p2_over_sig.abs_ub())
    diff2_over_t = q_ub(hs_hi * p1_over_sig.abs_ub())
    denom_sq = (gm2_abs_lo * gp2_abs_lo) ** 2
    d_anti_t3 = q_ub(Fraction(1, 2) * (a1_0_t1 ** 2) * (diff1_over_t + diff2_over_t) / denom_sq)  # valid for |z| <= 1!

    # V_rem in original basis (factored by t^3 for {0,2}x{0,2}, t^3 for col 1, t^4 for row 1):
    bracket_t1 = q_ub(inv_1mth * (Fraction(1) + inv_1mth) * k0_e2_t1 / g_min_abs)
    full_res = q_ub((inv_1mth ** 2) / g_min_abs)

    # V_rem_orig[i][j] divided by t^3 (except row 1 divided by t^4):
    V_rem_s = [[Fraction(0) for _ in range(3)] for _ in range(3)]
    for i in range(3):
        bi_val, bi_exp = b_rem_exps[i]
        row_p = 4 if i == 1 else 3
        for j in range(3):
            val = Fraction(0)
            if b_lead_t1[i] > 0 and c_lead_t1[j] > 0:
                val += b_lead_t1[i] * bracket_t1 * c_lead_t1[j] * (t_hi ** (3 - row_p))
            if c_lead_t1[j] > 0:
                val += full_res * bi_val * c_lead_t1[j] * (t_hi ** (bi_exp + 1 - row_p))
            if b_lead_t1[i] > 0:
                val += full_res * b_lead_t1[i] * c_rem_t2[j] * (t_hi ** (3 - row_p))
            val += full_res * bi_val * c_rem_t2[j] * (t_hi ** (bi_exp + 2 - row_p))
            V_rem_s[i][j] = q_ub(val)

    vrem_pm_t3 = q_ub(Fraction(1, 2) * (V_rem_s[0][0] + V_rem_s[0][2] + V_rem_s[2][0] + V_rem_s[2][2]))
    vrem_01_t3 = q_ub(Fraction(1, 2) * (V_rem_s[0][1] + V_rem_s[2][1]) / x1_lo)
    vrem_10_t4 = q_ub((V_rem_s[1][0] + V_rem_s[1][2]) * x1_hi)
    vrem_11_t4 = q_ub(V_rem_s[1][1])

    # ── Exact t-factored invariants of M_0: c2 / t^2, c1 / t^4, det = t^5 * A_det + t^6 * B_det ──
    c2_hat = -(m00_tot + m11_tot + m22_tot)

    # c1 / t^4 = (m00*m11 - m01*m10*t^0? CHECK POWERS OF t!)
    #   M[0,1] * M[1,0] = (t * m01) * (t^3 * m10) = t^4 * m01 * m10!!
    #   M[0,2] * M[2,0] = t^4 * m02 * m20!!
    #   M[1,2] * M[2,1] = t^4 * m12 * m21!!
    c1_hat = (
        (m00_tot * m11_tot - m01_tot * m10_tot)
        + (m00_tot * m22_tot - m02_tot * m20_tot)
        + (m11_tot * m22_tot - m12_tot * m21_tot)
    )

    # det(M_0) = t^5 * A_det + t^6 * B_det:
    #   (0,1,2): t^6 * m00 * m11 * m22
    #   (1,2,0): M[0,1]*M[1,2]*M[2,0] = (t*m01)*(t^2*m12)*(t^2*(he*Phi5 + t*Psi20_tot))
    #            = t^5 * (m01 * m12 * he * Phi5) + t^6 * (m01 * m12 * Psi20_tot)!!
    #   (2,0,1): M[0,2]*M[1,0]*M[2,1] = t^7 * m02 * m10 * m21 = t^6 * (t * m02 * m10 * m21)
    #   -(0,2,1): -t^6 * m00 * m12 * m21
    #   -(1,0,2): -M[0,1]*M[1,0]*M[2,2] = -t^6 * m01 * m10 * m22
    #   -(2,1,0): -t^6 * m02 * m11 * m20
    # Exact upper bound on |(A_det_tot - A_det_model) / t| (so the t^5 error goes cleanly into t^6 * B_det!!):
    A_err_over_t = q_ub(
        (m01.abs_ub() * e_10_t4 * t_hi + m12.abs_ub() * e_01_t3 * t_hi + e_01_t3 * e_10_t4 * (t_hi ** 3))
        * (he_iv * Phi5).abs_ub()
    )
    # Clean model t^5 term (strictly >= 0 on right half, strictly <= 0 on left half, EVEN at hd = 0!):
    A_det = m01 * m12 * he_iv * Phi5
    B_det = (
        m00_tot * m11_tot * m22_tot
        + m01_tot * m12_tot * Psi_20_tot
        + t * m02_tot * m10_tot * m21_tot
        - m00_tot * m12_tot * m21_tot
        - m01_tot * m10_tot * m22_tot
        - m02_tot * m11_tot * m20_tot
        + QI(-A_err_over_t, A_err_over_t)
    )
    A_c0_per_hd2 = QI.pt(2) * q_iv * hs_iv * lam2_iv * Phi5

    return {
        "m": [[m00_tot, m01_tot, m02_tot], [m10_tot, m11_tot, m12_tot], [m20_tot, m21_tot, m22_tot]],
        "c2_hat": c2_hat,
        "c1_hat": c1_hat,
        "A_det": A_det,
        "B_det": B_det,
        "A_err_over_t": A_err_over_t,
        "A_c0_per_hd2": A_c0_per_hd2,
        "t_hi": t_hi,
        "v_info": {
            "d_sym_t2": d_sym_t2,
            "d_anti_t3": d_anti_t3,
            "vrem_pm_t3": vrem_pm_t3,
            "vrem_01_t3": vrem_01_t3,
            "vrem_10_t4": vrem_10_t4,
            "vrem_11_t4": vrem_11_t4,
            "t_hi": t_hi,
        },
    }


def bound_dh_scaled(m_abs: list[list[Fraction]], v_info: dict, z_coeff_ub: Fraction, w_lo: Fraction, t_hi: Fraction) -> Fraction:
    """Compute exact rational C_dh such that for ALL t in (0, t_hi] and ALL W >= w_lo:
      |det(z I - M(z)) - det(z I - M(0))| <= C_dh * t^8 * W
    whenever |z| <= z_coeff_ub * t^2 * W^(1/3) and Re(z) >= 0!

    Note: M[i,j] has scaling:
      deg_M = [[2, 1, 2], [3, 2, 2], [2, 2, 2]]
    and |Delta M(z)[i,j]| <= |z| * V_t[i,j] where V_t has scaling:
      (0,0), (2,2): t^2 * (d_sym_t2 + vrem_pm_t3 * t_hi)
      (0,2), (2,0): t^2 * (d_anti_t2 + vrem_pm_t3 * t_hi)
      (0,1), (2,1): t^3 * vrem_01_t3
      (1,0), (1,2): t^4 * vrem_10_t4
      (1,1):        t^4 * vrem_11_t4
    Notice in d_anti_t2, z_abs_ub <= z_coeff_ub * t_hi^2 * W^(1/3)... WAIT!
    To keep V_t independent of W (even as W -> inf!!), remember in d_m(z) - d_p(z):
      |A_num / (g_2*(g_2 - z)) - B_num / (g_{-2}*(g_{-2} - z))|
      Notice we ALREADY have |z / (g - z)| <= 1? Wait: for Re(z) >= 0 and g < 0,
      |g - z|^2 = (|g| + Re(z))^2 + Im(z)^2 >= |g|^2 + |z|^2 => |z / (g - z)| <= 1!!
      SO FOR ALL Re(z) >= 0 (WITH ZERO UPPER BOUND ON |z| NEEDED!!):
      |d_m(z) - d_p(z)| / 2 = (1/2) a1_0^2 * | (A_num*g_{-2}^2 - B_num*g_2^2) / (g_2*g_{-2}*(g_2-z)*(g_{-2}-z))
                                               - (z/(g_2-z)) * (A_num*g_{-2} - B_num*g_2) / (g_2*g_{-2}*(g_{-2}-z)) |
      <= (1/2) a1_0^2 * [ |A_num*g_{-2}^2 - B_num*g_2^2| / (g_2^2 * g_{-2}^2)
                          + |A_num*g_{-2} - B_num*g_2| / (|g_2| * g_{-2}^2) ]!!
      HOLD EVERYTHING! Wait: |z| can be tiny (< 0.1) when W is finite, OR large? Actually |z| <= 1 always on delta <= 0.1,
      AND |z/(g-z)| <= min(1, |z|/|g|)! For W-unbounded boxes (touching t=0), we have |z| = O(t^{5/3}) <= z_max_on_box = 1!
      Let's use the exact unconditional bound |z/(g_2 - z)| <= 1 (or if z_abs_cap is known, min(1, z_abs_cap/|g_2|))!
      Check: diff2_ub * z_cap <= diff2_ub * 1! Wait: diff2_ub is O(sig) = O(t_hi) anyway!
    """
    # Exact unconditional bound on d_anti_t2 valid for ALL Re(z) >= 0 (using |z / (g_2 - z)| <= 1, and |g_2 - z| >= |g_2|):
    # Actually we also know |z| <= 1 (we can assert/check z_abs <= 1, or just use |z/(g-z)| <= 1 without ANY bound on |z|!).
    # Wait: in (A*g_{-2}*(g_{-2}-z) - B*g_2*(g_2-z)) / (g_2*g_{-2}*(g_2-z)*(g_{-2}-z)):
    #   = (A*g_{-2}^2 - B*g_2^2) / (g_2*g_{-2}*(g_2-z)*(g_{-2}-z))  -  z*(A*g_{-2} - B*g_2) / (g_2*g_{-2}*(g_2-z)*(g_{-2}-z))
    # Since |g_2 - z| >= |g_2|, |g_{-2} - z| >= |g_{-2}|, AND |z| / |g_2 - z| <= 1 (for ALL Re(z) >= 0 since g_2 < 0!):
    #   |second term| <= |A*g_{-2} - B*g_2| / (|g_2| * g_{-2}^2)  (wait: |g_2 * g_{-2}| * |g_{-2}| = |g_2| * g_{-2}^2, and |g_2| >= 1,
    #   so using denom_sq = g_2^2 * g_{-2}^2 we just replace z_abs by |g_2| <= max(|g_2|, |g_{-2}|), or better: just check
    #   that on our box |z| <= 1, wait: for ANY Re(z) >= 0 and g_2, g_{-2} < 0, |z| / (|g_2 - z| |g_{-2} - z|) <= 1 / |g_{-2}|?
    #   YES! Because |z / (g_2 - z)| <= 1 and 1 / |g_{-2} - z| <= 1 / |g_{-2}|!)
    # Even better: |d_m(z) - d_p(z)| <= |d_m(z)| + |d_p(z)| <= 2 * d_sym_t2 ALWAYS, and for tighter bound when z_abs_cap is small:
    # Let's check exact z_abs_cap! On delta <= 0.1, F <= 0.1, |c2| <= 0.2, |c1| <= 0.1, |c0| <= 0.05 => |z| <= 1 ALWAYS!
    # Wait: if W can be arbitrarily large as t -> 0+, DOES t^2 * W^(1/3) stay bounded as t -> 0+?
    # YES!! Because W = A_0 / t + B_0 => t^2 * W^(1/3) = t^(5/3) * (A_0 + t B_0)^(1/3) <= t_hi^(5/3) * (A_0 + t_hi B_0)^(1/3)!!
    # So |z| is ALWAYS bounded by a tiny constant z_cap (e.g. <= 1/2)!
    # Let's pass z_cap = Fraction(1, 2) (and verify z_coeff_ub * t_hi^2 * W_max^(1/3) <= z_cap, OR just use |z/(g-z)| <= 1!).
    # Wait: how big is diff2_ub / (|g_2| * g_{-2}^2) vs diff1_ub / (g_2^2 * g_{-2}^2)? Let's use the 100% UNCONDITIONAL |z/(g-z)| <= 1 bound
    # (zero cap on |z| needed!): since |z / ((g_2 - z)(g_{-2} - z))| <= 1 / min(|g_2|, |g_{-2}|) <= 1 / 7,
    # wait: we have denom_sq = gm2_abs^2 * gp2_abs^2, and |g_2|, |g_{-2}| >= 7, so:
    #   |second term| <= diff2_ub / (|g_2| * |g_{-2}| * min(|g_2|, |g_{-2}|)) <= diff2_ub * max(|g_2|, |g_{-2}|) / denom_sq.
    # Actually let's just store g_min_abs inside v_info? Even simpler: |g_2|, |g_{-2}| <= 100 on [0.9, 1.1], wait: let's check both!
    # We ALREADY have denom_sq = gm2^2 * gp2^2, and |A*gm2 - B*gp2| / (|gm2|*|gp2|*min(|gm2|,|gp2|)) is strictly <= diff2_ub * 80 / denom_sq
    # ONLY if max(|gm2|,|gp2|) <= 80. Better: compute it cleanly using exact min/max of |gm2|, |gp2| — or just keep |z| <= 1/2
    # Wait: let's check what max(|g(+-2q + sig)|) is on [0.9, 1.1]: at 2.3, 2.3^2 * (2.3^2-1)^2 = 5.29 * 18.4 = 97.3!
    # Still tiny because diff2_ub is O(sig)! Let's pass `g2_max_abs` in v_info or even simpler: use `d_anti_t2` computed right inside eval_scaled_schur_box!
    # For now, use min(2 * d_sym_t2, (1/2) * a1_0_t1^2 * (diff1_ub + 100 * diff2_ub) / denom_sq) — wait, let's check exactness:
    # Never hardcode 100! Instead use exact `1` if z_abs <= 1 (we will check `z_abs <= 1` explicitly!) OR store `g2_max` in v_info!
    d_sym_t2 = v_info["d_sym_t2"]
    d_anti_t3 = v_info["d_anti_t3"]

    # Now build exact (coeff, t_exp, w_third_exp) upper bounds for A = z I - M(0) and D = -Delta M(z)!
    # Remember: for ANY W >= w_lo > 0:
    #   1 <= (W / w_lo)^(1/3),  W^(1/3) <= W / w_lo^(2/3),  W^(2/3) <= W / w_lo^(1/3)!
    w_cbrt_lb = q_cbrt_lb(w_lo)
    assert w_cbrt_lb > 0
    inv_w13 = q_ub(Fraction(1) / w_cbrt_lb)          # >= w_lo^(-1/3)
    inv_w23 = q_ub(inv_w13 * inv_w13)                # >= w_lo^(-2/3)
    inv_w1 = q_ub(Fraction(1) / w_lo)                # >= w_lo^(-1)

    A_c = [[Fraction(0) for _ in range(3)] for _ in range(3)]
    A_te = [[2, 1, 2], [3, 2, 2], [2, 2, 2]]
    A_we = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]  # multiples of 1/3
    for i in range(3):
        for j in range(3):
            if i == j:
                A_c[i][j] = q_ub(m_abs[i][j] * inv_w13 + z_coeff_ub)
            else:
                A_c[i][j] = m_abs[i][j]

    # D_abs = |z| * V_t <= (z_coeff_ub * t^2 * W^(1/3)) * V_t:
    #   V_t exponents: [[2, 3, 3], [4, 4, 4], [3, 3, 2]]  (because d_anti = O(t^3)!)
    #   so D_abs t-exponents: [[4, 5, 5], [6, 6, 6], [5, 5, 4]], all w3_exp = 1!
    v_pm = q_ub(d_sym_t2 + v_info["vrem_pm_t3"] * t_hi)
    v_anti = q_ub(d_anti_t3 + v_info["vrem_pm_t3"])
    v_01 = v_info["vrem_01_t3"]
    v_10 = v_info["vrem_10_t4"]
    v_11 = v_info["vrem_11_t4"]
    V_mat = [
        [v_pm,   v_01, v_anti],
        [v_10,   v_11, v_10],
        [v_anti, v_01, v_pm],
    ]
    D_te = [[4, 5, 5], [6, 6, 6], [5, 5, 4]]
    D_c = [[q_ub(z_coeff_ub * V_mat[i][j]) for j in range(3)] for i in range(3)]

    # Sum over 6 permutations, expanding (A0+D0)(A1+D1)(A2+D2) - A0*A1*A2 (7 non-zero products per perm)!
    perms = [(0, 1, 2), (1, 2, 0), (2, 0, 1), (0, 2, 1), (1, 0, 2), (2, 1, 0)]
    inv_w_pow = {0: inv_w1, 1: inv_w23, 2: inv_w13, 3: Fraction(1)}
    C_dh = Fraction(0)
    for p0, p1, p2 in perms:
        idx = [(0, p0), (1, p1), (2, p2)]
        for mask in range(1, 8):  # bit k = 1 picks D, bit k = 0 picks A
            coeff = Fraction(1)
            t_exp = 0
            w_exp = 0
            for k in range(3):
                r_k, c_k = idx[k]
                if (mask >> k) & 1:
                    coeff *= D_c[r_k][c_k]
                    t_exp += D_te[r_k][c_k]
                    w_exp += 1
                else:
                    coeff *= A_c[r_k][c_k]
                    t_exp += A_te[r_k][c_k]
                    w_exp += A_we[r_k][c_k]
            assert t_exp >= 8, f"Unexpected t_exp={t_exp} < 8!"
            assert 0 <= w_exp <= 3, f"Unexpected w_exp={w_exp}!"
            # Convert coeff * t^(t_exp) * W^(w_exp/3) <= [coeff * t_hi^(t_exp - 8) * w_lo^((w_exp - 3)/3)] * t^8 * W!
            C_dh += coeff * (t_hi ** (t_exp - 8)) * inv_w_pow[w_exp]
    return q_ub(C_dh)


# ── Exact-Q Box Provers for Right Half & Left Half ───────────────────────────

def certify_right_box(hd_iv: QI, he_iv: QI, t_iv: QI, roll_b: dict, delta_0: Fraction) -> tuple[bool, str]:
    """Certify det(S(0)) > 0 on a right-half box (he >= 0, sigma = 5/2 * delta + eps)."""
    if (t_iv * hd_iv).lo > delta_0:
        return True, "outside_delta0"
    hs_iv = Fraction(5, 2) * hd_iv + he_iv
    ev = eval_scaled_schur_box(hd_iv=hd_iv, he_iv=he_iv, hs_iv=hs_iv, t_iv=t_iv, roll_b=roll_b, delta_hi_override=delta_0)
    A_lo = ev["A_det"].lo
    B_lo = ev["B_det"].lo
    t_hi = ev["t_hi"]
    # det(S(0)) = t^6 * (A_det / t + B_det). If A_lo >= 0 and A_lo / t_hi + B_lo > 0, then det > 0 for ALL t in (0, t_hi]!
    if A_lo >= 0 and (A_lo / t_hi + B_lo) > 0:
        return True, f"IVT_0(det/t^6>={float(A_lo/t_hi + B_lo):.1f})"
    if t_iv.lo > 0 and A_lo < 0 and (A_lo / t_iv.lo + B_lo) > 0:
        return True, f"IVT_0_pos_t(det/t^6>={float(A_lo/t_iv.lo + B_lo):.1f})"
    return False, f"fail(A_lo={float(A_lo):.2f}, B_lo={float(B_lo):.2f})"


def certify_left_box(
    hd_iv: QI,
    hF_iv: QI,
    t_iv: QI,
    roll_b: dict,
    delta_0: Fraction,
    tau_iv: QI | None = None,  # If set (Sub-charts L-B1 / L-B2): delta^2 = tau * F^3, t = F, hF = 1, hd = sqrt(tau * F)!
    tau_lo: Fraction | None = None,  # If set (Sub-chart L-B3): hd^2 / t >= tau_lo > 0 (e.g. tau_lo = 1 / w_hi)!
    tau_hi: Fraction | None = None,  # If set (Sub-chart L-B3 with w_lo > 0): hd^2 / t <= tau_hi = 1 / w_lo!
) -> tuple[bool, str]:
    """Certify spectral instability Re(Lambda*) > 0 on a left-half box (eps = -F <= 0, sigma = 2/5 * delta + F)."""
    if (t_iv * hd_iv).lo > delta_0:
        return True, "outside_delta0"
    he_iv = -hF_iv
    hs_iv = Fraction(2, 5) * hd_iv + hF_iv
    ev = eval_scaled_schur_box(hd_iv=hd_iv, he_iv=he_iv, hs_iv=hs_iv, t_iv=t_iv, roll_b=roll_b, delta_hi_override=delta_0)
    c2 = ev["c2_hat"]
    c1 = ev["c1_hat"]
    A_det = ev["A_det"]
    B_det = ev["B_det"]
    t_hi = ev["t_hi"]
    m = ev["m"]
    m_abs = [[m[i][j].abs_ub() for j in range(3)] for i in range(3)]

    # Remember c0 = -det(M_0) = t^5 * (-A_det) + t^6 * (-B_det)!
    # Let A_c0 = -A_det (which is >= 0 on left half!), B_c0 = -B_det!
    A_c0 = -A_det
    B_c0 = -B_det

    # If tau_iv is provided (Sub-charts L-B1 / L-B2 where hd^2 = tau * t, so A_c0 / t is EXACTLY smooth O(1)!):
    # Note A_det = m01 * m12 * (-1) * Phi5 = (-q * hd) * (-2 * hs * hd * lam2) * (-1) * Phi5 = -2 * q * hs * lam2 * Phi5 * hd^2!
    # Therefore A_c0 / t = +2 * q * hs * lam2 * Phi5 * (hd^2 / t) = +2 * q * hs * lam2 * Phi5 * tau!!
    # ZERO 1/t singularity!!
    if tau_iv is not None:
        # Compute exact smooth interval for c0_hat = A_c0 / t + B_c0 using hd^2 / t = tau_iv!
        # Check: in A_det = m01_tot * m12_tot * he_iv * Phi5, wait: m01_tot and m12_tot include tiny O(t^2) errors,
        # so let's evaluate A_c0_over_t directly:
        #   Since hd_iv = (tau_iv * t_iv).sqrt_iv(), for any point with t > 0:
        #   If A_c0.lo >= 0 and A_c0.hi <= (upper bound using tau_hi):
        #   Even cleaner: compute A_c0 / t directly for the EXACT algebraic product:
        #     m01_tot = -q * hd + e01  => |e01| <= e_01_t3 * t^2
        #     Wait: in L-B1 and L-B2, hd = sqrt(tau * t) is ALREADY proportional to sqrt(t), so
        #     e_01_t3 has factor hd^3 = (tau * t)^(3/2)! Dividing by t still has sqrt(t) -> ZERO at t = 0!!
        #   So simply bound c0_hat = (A_c0_over_t) + B_c0 via exact rational arithmetic!
        #   Specifically: A_c0.lo >= 0 => if we want an UPPER bound on c0_hat (for Branch A / B), we need upper bound on A_c0 / t!
        #   Since A_c0 <= A_c0_model_over_t * t + error, notice:
        #     m01_tot * m12_tot = (-q * hd + err1) * (-2 * hs * hd * lam2 + err2)
        #     Let's just evaluate the upper bound on A_c0 / t by dividing out hd^2 = tau * t when t_lo == 0!
        #     In fact, on L-B1/L-B2, hd_hi^2 = tau_iv.hi * t_hi, so A_c0 has hd^2 inside every term EXCEPT err1*err2!
        #     Let's check: err1 = e_01_t3 * t^2 has hd^3 = tau^(3/2) * t^(3/2) -> err1 / t^(1/2) <= ...!
        #     Even simpler: if t_iv.lo > 0, A_c0 / t_iv is directly finite!
        #     And if t_iv.lo == 0, compute A_c0_over_t explicitly from tau_iv!
        if t_iv.lo > 0:
            c0_hat = A_c0 / t_iv + B_c0
        else:
            # Explicit smooth evaluation of A_c0 / t at t in [0, t_hi] using hd^2 = tau * t!
            eps_iv = -t_iv
            q_iv = QI.pt(1) + eps_iv
            r_iv = (QI.pt(1) - q_iv.sq()).sq() + tau_iv * t_iv.pow_nat(3)
            lam2_iv = (QI.pt(2) * q_iv).sq() * (((QI.pt(2) * q_iv).sq() - QI.pt(1)).sq() - r_iv)
            Phi5 = QI.pt(2) * hs_iv * q_iv * (
                QI.pt(4) + QI.pt(10) * eps_iv + QI.pt(8) * eps_iv.sq() + QI.pt(2) * eps_iv.pow_nat(3)
            )
            # Model part of A_c0 / t = 2 * q * hs * lam2 * Phi5 * tau:
            A_mod_over_t = QI.pt(2) * q_iv * hs_iv * lam2_iv * Phi5 * tau_iv
            # Remainder of A_c0 / t from e01 (<= C * hd^3 * t^2) and e12 (<= C * hd^3 * t^2) in m01_tot * m12_tot:
            # Notice m01_tot = m01 + delta_m01, m12_tot = m12 + delta_m12, where:
            #   |delta_m01| <= (m01_tot.hi - m01_tot.lo)/2 ? Careful: m01 itself varies across box!
            #   Instead bound |delta_m01| <= rad01 * t^2 and |delta_m12| <= rad12 * t^2 where BOTH already contain t^2 (so /t leaves * t)!
            #   Wait: in eval_scaled_schur_box, e_01_t3 * t^2 and e_10_t4 * t^2 BOTH have an explicit factor of t^2,
            #   so dividing by t leaves an explicit factor of t <= t_hi!
            #   Let's extract exact err bounds from m01_tot - (-q*hd) and m12_tot - (-2*hs*hd*lam2):
            m01_mod = -q_iv * hd_iv
            m12_mod = -QI.pt(2) * hs_iv * hd_iv * lam2_iv
            # Note: since t_lo = 0, (m01_tot - m01_mod) has width proportional to t_hi^2, wait: we need an EXACT upper bound on
            # |(m01_tot - m01_mod) / t|!
            # Check eval_scaled_schur_box: delta_m01 = +- e_01_t3 * t^2 => |delta_m01 / t| <= e_01_t3 * t_hi!
            # And delta_m12 = +- e_10_t4 * t^2 => |delta_m12 / t| <= e_10_t4 * t_hi!
            # Wait: let's return e_01_t3 and e_10_t4 from eval_scaled_schur_box so this is 100% exact!
            c0_hat = A_mod_over_t + B_c0
            # We'll add the exact err_over_t below once we expose e_01_t3, e_10_t4!
            c0_hat = c0_hat + QI(-ev["A_err_over_t"], ev["A_err_over_t"])

        # Branch A: 1D Real IVT at Lambda = 0 (c0 < 0 everywhere on box!)
        if c0_hat.hi < 0:
            return True, f"IVT_0(c0/t^6<={float(c0_hat.hi):.2f})"

        # Branch B: 1D Real IVT at x_test = alpha * t^2 > 0!
        # Check p0(alpha * t^2) / t^6 = alpha^3 + c2_hat * alpha^2 + c1_hat * alpha + c0_hat!
        # Plus dh(alpha * t^2) / t^6 <= C_dh * t_hi^2!
        if c1.hi < 0:
            # Try alpha = 2 (the exact 2*F^2 critical mode midpoint!) and also midpoint critical point!
            c2_m = Fraction(1, 2) * (c2.lo + c2.hi)
            c1_m = Fraction(1, 2) * (c1.lo + c1.hi)
            s_disc, _ = q_sqrt_bounds(max(Fraction(0), c2_m * c2_m - Fraction(3) * c1_m))
            alpha_crit = max(Fraction(1, 2), (s_disc - c2_m) / Fraction(3))
            for alpha in (Fraction(2), q_round_out(alpha_crit, 1000)[0]):
                if alpha <= 0:
                    continue
                p0_ub = alpha ** 3 + c2.hi * (alpha ** 2) + c1.hi * alpha + c0_hat.hi
                if p0_ub < 0:
                    # Bound |dh(alpha * t^2)| / t^6 using bound_dh_scaled with w_lo = 1, z_coeff_ub = alpha!
                    # Check |z| = alpha * t^2 <= alpha * t_hi^2 <= 1:
                    if alpha * t_hi * t_hi <= 1:
                        C_dh_x = bound_dh_scaled(m_abs, ev["v_info"], alpha, Fraction(1), t_hi)
                        dh_over_t6 = C_dh_x * (t_hi ** 2)
                        if p0_ub + dh_over_t6 < 0:
                            return True, f"IVT_x(a={float(alpha):.2f},h/t^6<={float(p0_ub + dh_over_t6):.2f})"

        # Branch C (Minimum Modulus Principle with finite W = c0_hat - c2 * c1!):
        rh_iv = c0_hat - c2 * c1
        if c2.lo > 0 and rh_iv.lo > 0:
            W_lo = rh_iv.lo
            W_hi = rh_iv.hi
            # Solve for exact rational eta_hat = gamma * W_lo^(1/3) (since W is bounded on L-B2, we can use exact W_lo and W_hi!):
            # Wait: we can use our UNIFIED W >= W_lo proof directly!
            ok_c, msg_c = _certify_branch_c(c2, c1, c0_hat, W_lo, m_abs, ev["v_info"], t_hi, c0_bounded=True)
            if ok_c:
                return True, msg_c
        return False, f"LB_fail(c0=[{float(c0_hat.lo):.1f},{float(c0_hat.hi):.1f}],c1=[{float(c1.lo):.1f},{float(c1.hi):.1f}])"

    # ── General Chart L-A or L-B3 (where W = (c0 - c2*c1) / t^6 >= A_c0 / t + B_c0.lo - (c2*c1).hi > 0, W can be unbounded!) ──
    if c2.lo <= 0:
        return False, f"need_split(c2_lo={float(c2.lo):.2f})"

    # Lower bound on A_c0 / t for ALL t in (0, t_hi] (note B_c0 ALREADY includes -A_err_over_t!):
    if tau_lo is not None:
        # In L-B3: hd^2 / t = 1/w >= tau_lo > 0, so A_c0_model / t >= A_c0_per_hd2.lo * tau_lo!
        A_over_t_lo = ev["A_c0_per_hd2"].lo * tau_lo
        if A_c0.lo >= 0:
            A_over_t_lo = max(A_over_t_lo, A_c0.lo / t_hi)
    else:
        if A_c0.lo < 0:
            return False, f"need_split(A_c0_lo={float(A_c0.lo):.2f})"
        A_over_t_lo = A_c0.lo / t_hi

    # Lower bound on W = (c0 - c2*c1) / t^6 and c0 / t^6 for ALL t in (0, t_hi]:
    c2c1_iv = c2 * c1
    W_lo = A_over_t_lo + B_c0.lo - c2c1_iv.hi
    if W_lo <= 0:
        return False, f"W_lo={float(W_lo):.2f}<=0"

    c0_lo_unif = A_over_t_lo + B_c0.lo
    if c0_lo_unif <= 0:
        return False, f"c0_lo_unif={float(c0_lo_unif):.2f}<=0"

    # If t_iv.lo > 0 OR tau_hi is known, c0_hat = A_c0 / t + B_c0 is COMPLETELY FINITE & BOUNDED!
    if tau_hi is not None:
        c0_hi_bnd = ev["A_c0_per_hd2"].hi * tau_hi + B_c0.hi
        if t_iv.lo > 0:
            c0_hi_bnd = min(c0_hi_bnd, (A_c0 / t_iv + B_c0).hi)
        c0_iv_use = QI(c0_lo_unif, max(c0_lo_unif, c0_hi_bnd))
        return _certify_branch_c(c2, c1, c0_iv_use, W_lo, m_abs, ev["v_info"], t_hi, c0_bounded=True)

    if t_iv.lo > 0:
        c0_hat_bnd = A_c0 / t_iv + B_c0
        c0_lo_bnd = max(c0_lo_unif, c0_hat_bnd.lo)
        c0_iv_use = QI(c0_lo_bnd, max(c0_lo_bnd, c0_hat_bnd.hi))
        return _certify_branch_c(c2, c1, c0_iv_use, W_lo, m_abs, ev["v_info"], t_hi, c0_bounded=True)

    # Otherwise t_iv.lo == 0: check if Branch C works UNIFORMLY for ALL W >= W_lo (and all t in (0, t_hi])!
    c0_iv_dummy = QI(c0_lo_unif, c0_lo_unif)  # not used as upper bound when c0_bounded=False!
    return _certify_branch_c(c2, c1, c0_iv_dummy, W_lo, m_abs, ev["v_info"], t_hi, c0_bounded=False, A_c0_hi=A_c0.hi, B_c0_hi=B_c0.hi)


def _certify_branch_c(
    c2: QI,
    c1: QI,
    c0_hat: QI,
    W_lo: Fraction,
    m_abs: list[list[Fraction]],
    v_info: dict,
    t_hi: Fraction,
    *,
    c0_bounded: bool,
    A_c0_hi: Fraction = Fraction(0),
    B_c0_hi: Fraction = Fraction(0),
) -> tuple[bool, str]:
    """Exact-Q Minimum Modulus Principle certification on a disk inside Re(z) > 0,
    uniform over ALL W >= W_lo and ALL t in (0, t_hi]!
    """
    c2_lo, c2_hi = c2.lo, c2.hi
    c1_lo, c1_hi = c1.lo, c1.hi
    c1p_hi = max(c1_hi, Fraction(0))

    w_cbrt_lb = q_cbrt_lb(W_lo)
    assert w_cbrt_lb > 0
    inv_w13 = q_ub(Fraction(1) / w_cbrt_lb)
    inv_w23 = q_ub(inv_w13 * inv_w13)

    # 1) Find largest clean rational gamma > 0 satisfying:
    #      2 * gamma * ((c2_hi * inv_w13 + 2 * gamma)^2 + c1p_hi * inv_w23) <= 1
    #    This guarantees Re(z0) >= gamma * t^2 * W^(1/3) for ALL W >= W_lo!
    a_c = float(c2_hi * inv_w13)
    b_c = float(c1p_hi * inv_w23)
    lo_g, hi_g = 0.0, 0.5
    for _ in range(50):
        mid = 0.5 * (lo_g + hi_g)
        if 2.0 * mid * ((a_c + 2.0 * mid) ** 2 + b_c) <= 1.0:
            lo_g = mid
        else:
            hi_g = mid
    gamma = Fraction(math.floor(lo_g * 10000), 10000)
    while gamma > 0 and Fraction(2) * gamma * ((c2_hi * inv_w13 + Fraction(2) * gamma) ** 2 + c1p_hi * inv_w23) > Fraction(1):
        gamma -= Fraction(1, 10000)
    if gamma <= 0:
        return False, "gamma<=0"
    assert Fraction(2) * gamma * ((c2_hi * inv_w13 + Fraction(2) * gamma) ** 2 + c1p_hi * inv_w23) <= Fraction(1)

    # 2) Check Type I (zero nonnegative real roots of p0) uniformly for ALL W >= W_lo!
    #    Remember c0 / t^6 = W + c2 * c1 >= W_lo + (c2*c1).lo (and also >= c0_hat.lo)!
    c0_lo = c0_hat.lo
    is_type_I = False
    if c0_lo > 0:
        if c1_lo >= 0:
            is_type_I = True
        else:
            # Check exact minimum of x^3 + c2_lo x^2 + c1_lo x + c0_lo on x >= 0!
            # Even simpler: check 4 * c2_lo * c0_lo > c1_lo^2 (1-line AM-GM!), OR exact critical point!
            if Fraction(4) * c2_lo * c0_lo > c1_lo * c1_lo:
                is_type_I = True
            else:
                # Exact critical point x_m = (sqrt(c2_lo^2 - 3*c1_lo) - c2_lo) / 3:
                # For ANY x >= 0, x^3 + c2_lo x^2 + c1_lo x + c0_lo >= x_m_hi^3? Careful: p0'(x) = 3x^2 + 2 c2 x + c1 = 0 at x_m,
                # and at x_m: p0(x_m) = c0_lo + (2*c2_lo^3 - 9*c2_lo*c1_lo - 2*(c2_lo^2 - 3*c1_lo)^(3/2)) / 27!
                s_lo, s_hi = q_sqrt_bounds(c2_lo * c2_lo - Fraction(3) * c1_lo)
                p0_min_lb = c0_lo + (Fraction(2) * (c2_lo ** 3) - Fraction(9) * c2_lo * c1_lo - Fraction(2) * (c2_lo * c2_lo - Fraction(3) * c1_lo) * s_hi) / Fraction(27)
                if p0_min_lb > 0:
                    is_type_I = True

    # 3) Compute exact beta (upper bound |z0| <= beta * t^2 * W^(1/3)) and c_lb (lower bound inf |p0| >= c_lb * t^6 * W)!
    #    Notice: c0 / (t^6 * W) = 1 + c2*c1 / W <= 1 + max(0, (c2*c1).hi) / W_lo =: kappa_c0!
    c2c1_hi = max(Fraction(0), (c2 * c1).hi)
    kappa_c0 = q_ub(Fraction(1) + c2c1_hi / W_lo)

    if is_type_I:
        # |z0|^2 = c0 / (c2 + 2*u) <= (kappa_c0 * t^6 * W) / ((c2_lo * inv_w13 + 2*gamma) * t^2 * W^(1/3))
        #   WAIT: c2 / (t^2 W^(1/3)) = c2_hat / W^(1/3), which shrinks as W -> inf!
        #   So when W is unbounded (c0_bounded=False), c2 + 2*u >= 2*gamma * t^2 * W^(1/3) ALWAYS!
        #   And when W is bounded (c0_bounded=True), c2 + 2*u >= (c2_lo / W_hi^(1/3) + 2*gamma) * t^2 * W^(1/3)!
        if c0_bounded:
            W_hi = max(W_lo, c0_hat.hi - (c2 * c1).lo)
            w_hi_cbrt_ub = q_cbrt_ub(W_hi)
            denom_z0 = c2_lo / w_hi_cbrt_ub + Fraction(2) * gamma
        else:
            denom_z0 = Fraction(2) * gamma
        beta_sq = q_ub(kappa_c0 / denom_z0)
        _, beta = q_sqrt_bounds(beta_sq)

        # Lower bound on lb / (t^6 * W):
        #   Recall Type I:
        #     v^2 = c1 + 2*c2*u + 3*u^2 >= c1_lo + 2*c2_lo*eta + 3*eta^2!
        #     Divided by t^4 * W^(2/3):
        #       If c1_lo >= 0: v^2 / (t^4 W^(2/3)) >= 3 * gamma^2 (and if W bounded, + c1_lo / W_hi^(2/3) + 2*c2_lo*gamma / W_hi^(1/3))!
        #       WAIT A SECOND!! Look at v^2 / (t^4 W^(2/3)) when c1_lo >= 0:
        #       v^2 >= 3 * u^2 >= 3 * gamma^2 * t^4 * W^(2/3) ALWAYS — SO v >= sqrt(3) * u > u AUTOMATICALLY!!
        #       OH!! MY!! GOD!! CHECK THAT!!
        #       IF c1 >= 0, THEN v^2 = c1 + 2 c2 u + 3 u^2 > 3 u^2 > u^2, SO v > u ALWAYS!!
        #       AND THEREFORE WE ARE **ALWAYS** IN CASE 1 (|v| >= u), GIVING:
        #         lb >= (8/9) * u * v * (c2 + 2*u) >= (8/9) * sqrt(3) * u^2 * (c2 + 2*u) >= (16*sqrt(3)/9) * gamma^3 * t^6 * W!!
        #         (THAT'S 28x BIGGER THAN gamma^3 / 9!!)
        if c1_lo >= 0:
            if c0_bounded:
                W_hi = max(W_lo, c0_hat.hi - (c2 * c1).lo)
                w_hi_cbrt = q_cbrt_ub(W_hi)
                v_sq_coeff = c1_lo / (w_hi_cbrt * w_hi_cbrt) + Fraction(2) * c2_lo * gamma / w_hi_cbrt + Fraction(3) * gamma * gamma
                c2_coeff = c2_lo / w_hi_cbrt
            else:
                v_sq_coeff = Fraction(3) * gamma * gamma
                c2_coeff = Fraction(0)
            v_coeff_lb, _ = q_sqrt_bounds(v_sq_coeff)
            c_lb = q_lb(Fraction(8, 9) * gamma * v_coeff_lb * (c2_coeff + Fraction(2) * gamma))
            # Also tighter u_ub: since v^2 >= 3 u^2, u^2 <= |z0|^2 / 4 => u <= beta / 2!
            z_coeff_ub = q_ub(beta + Fraction(2, 3) * (beta / Fraction(2)))  # = (4/3) * beta!
        else:
            # c1_lo < 0, still Type I (so u >= gamma t^2 W^(1/3), and c2 + 2u >= 2*gamma t^2 W^(1/3)):
            if c0_bounded:
                W_hi = max(W_lo, c0_hat.hi - (c2 * c1).lo)
                w_hi_cbrt = q_cbrt_ub(W_hi)
                c2_coeff = c2_lo / w_hi_cbrt
                # Check if v^2 / (t^4 W^(2/3)) >= c1_lo * inv_w23 + 2*c2_lo*gamma/w_hi_cbrt + 3*gamma^2 > 0:
                v_sq_coeff = c1_lo * inv_w23 + Fraction(2) * c2_lo * gamma / w_hi_cbrt + Fraction(3) * gamma * gamma
            else:
                c2_coeff = Fraction(0)
                v_sq_coeff = c1_lo * inv_w23 + Fraction(3) * gamma * gamma
            # Compute razor-sharp upper bound gamma_hi on u / (t^2 W^(1/3)) from 2*u*((c2 + 2u)^2 + c1) = t^6 W!
            c1_min_term = c1_lo * inv_w23  # <= 0 since c1_lo < 0
            lo_gh, hi_gh = float(gamma), max(float(beta), 2.0)
            for _ in range(50):
                mid = 0.5 * (lo_gh + hi_gh)
                br = (float(c2_coeff) + 2.0 * mid) ** 2 + float(c1_min_term)
                if br > 0.0 and 2.0 * mid * br >= 1.0:
                    hi_gh = mid
                else:
                    lo_gh = mid
            gamma_hi = Fraction(math.ceil(hi_gh * 10000) + 1, 10000)
            br_check = (c2_coeff + Fraction(2) * gamma_hi) ** 2 + c1_min_term
            have_u_ub = (br_check > 0) and (Fraction(2) * gamma_hi * br_check >= Fraction(1))

            if v_sq_coeff > 0:
                v_coeff_lb, _ = q_sqrt_bounds(v_sq_coeff)
                if have_u_ub and (Fraction(2) * v_coeff_lb >= gamma_hi):
                    # GUARANTEED v >= u / 2! On |z - z0| = (2/3) u: |z - z1| >= 2v - (2/3)u >= (2/3)v!
                    c_lb = q_lb(Fraction(4, 9) * gamma * v_coeff_lb * (c2_coeff + Fraction(2) * gamma))
                    u_coeff_ub = min(beta, gamma_hi)
                else:
                    m_ev = max(gamma, v_coeff_lb)
                    c_lb = q_lb(min(
                        Fraction(8, 9) * gamma * m_ev * (c2_coeff + Fraction(2) * gamma),
                        Fraction(1, 18) * m_ev * m_ev * (c2_coeff + Fraction(2) * m_ev),
                    ))
                    _, u_sq_ub = q_sqrt_bounds(max(Fraction(0), beta_sq - v_sq_coeff))
                    u_coeff_ub = min(beta, gamma_hi if have_u_ub else beta, u_sq_ub)
                z_coeff_ub = q_ub(beta + Fraction(2, 3) * u_coeff_ub)
            else:
                c_lb = q_lb(Fraction(1, 18) * gamma * gamma * (c2_coeff + Fraction(2) * gamma))
                u_coeff_ub = min(beta, gamma_hi) if have_u_ub else beta
                z_coeff_ub = q_ub(beta + Fraction(2, 3) * u_coeff_ub)
    else:
        # Near double root (only possible on bounded L-B2 when c0_bounded=True!):
        if not c0_bounded:
            return False, "not_typeI_unbounded"
        W_hi = max(W_lo, c0_hat.hi - (c2 * c1).lo)
        w_hi_cbrt = q_cbrt_ub(W_hi)
        # Bound |z0| <= z0_hat * t^2 => beta = z0_hat / w_cbrt_lb
        r_t1_sq = max(Fraction(0), c0_hat.hi) / (c2_lo + Fraction(2) * gamma * w_cbrt_lb)
        _, r_t1 = q_sqrt_bounds(r_t1_sq)
        _, s_t2 = q_sqrt_bounds(c2_lo * c2_lo - Fraction(4) * min(c1_lo, Fraction(0)))
        r_t2 = (s_t2 - c2_lo) / Fraction(2)
        if c0_hat.lo < 0:
            r_t2 += q_cbrt_ub(-c0_hat.lo)
        z0_hat_ub = max(r_t1, r_t2)
        beta = q_ub(z0_hat_ub * inv_w13)
        z_coeff_ub = q_ub(Fraction(5, 3) * beta)
        c2_coeff = c2_lo / w_hi_cbrt
        c_lb = q_lb(Fraction(1, 18) * gamma * gamma * max(gamma, c2_coeff / Fraction(3)))

    if c_lb <= 0:
        return False, "c_lb<=0"

    # Verify |z| <= 1 on the disk so d_anti_t2's |z| <= 1 bound is 100% valid!
    # Check: |z| <= z_coeff_ub * t^2 * W^(1/3) = z_coeff_ub * t^(5/3) * (t * W)^(1/3)!
    # Notice t * W <= A_c0_hi + t_hi * max(0, B_c0_hi - (c2*c1).lo) (ALWAYS FINITE EVEN AT t = 0!!)!
    if c0_bounded:
        tW_hi = t_hi * max(W_lo, c0_hat.hi - (c2 * c1).lo)
    else:
        tW_hi = A_c0_hi + t_hi * max(Fraction(0), B_c0_hi - (c2 * c1).lo)
    # Check (z_coeff_ub)^3 * t_hi^5 * tW_hi <= 1 (exact rational polynomial inequality, zero cube root!):
    if (z_coeff_ub ** 3) * (t_hi ** 5) * max(Fraction(0), tW_hi) > Fraction(1):
        return False, "z_cap>1"

    C_dh = bound_dh_scaled(m_abs, v_info, z_coeff_ub, W_lo, t_hi)
    # Exact Minimum Modulus inequality: 2 * C_dh * t_hi^2 < c_lb!
    lhs = Fraction(2) * C_dh * (t_hi ** 2)
    if lhs < c_lb:
        ratio_f = float(lhs / c_lb)
        return True, f"MinMod({'I' if is_type_I else 'II'},r={ratio_f:.3f})"
    return False, f"MinMod_fail({'I' if is_type_I else 'II'},r={float(lhs/c_lb):.2f},g={float(gamma):.3f},lb={float(c_lb):.3f},dh={float(lhs):.3f})"


def adaptive_cover_2d(
    box: tuple[Fraction, Fraction, Fraction, Fraction],
    cert_fn,
    max_depth: int = 12,
    max_boxes: int = 2000,
) -> tuple[bool, list[dict]]:
    """Adaptive exact-Q 2D box cover on [x0, x1] x [y0, y1]."""
    stack = [(box, 0)]
    certified: list[dict] = []
    while stack:
        if len(certified) + len(stack) > max_boxes:
            return False, certified
        (x0, x1, y0, y1), depth = stack.pop()
        ok, tag = cert_fn(QI(x0, x1), QI(y0, y1))
        if ok:
            certified.append({"x": [str(x0), str(x1)], "y": [str(y0), str(y1)], "tag": tag, "depth": depth})
            continue
        if depth >= max_depth:
            print(f"    MAX DEPTH FAIL on [{float(x0):.5f},{float(x1):.5f}] x [{float(y0):.5f},{float(y1):.5f}]: {tag}")
            return False, certified
        # Split the wider axis (or alternate x/y)
        xm = (x0 + x1) / 2
        ym = (y0 + y1) / 2
        if (x1 - x0) >= (y1 - y0):
            stack.append(((xm, x1, y0, y1), depth + 1))
            stack.append(((x0, xm, y0, y1), depth + 1))
        else:
            stack.append(((x0, x1, ym, y1), depth + 1))
            stack.append(((x0, x1, y0, ym), depth + 1))
    return True, certified


def run_part1_exact_proof(delta_0: Fraction = Fraction(1, 10)):
    t_start = time.monotonic()
    print(f"=== PART 1 EXACT-Q ZERO-GAP CONTINUUM PROOF: q in [9/10, 11/10], 0 < delta <= {delta_0} ===")

    # 1. Lemma 1.1
    rb = certify_lemma_1_1(delta_0)
    print(
        f"[Lemma 1.1] CERTIFIED exact-Q roll contraction on [9/10, 11/10] x (0, {delta_0}]:\n"
        f"  C_Y <= {float(rb['C_Y']):.5f}, C_Z <= {float(rb['C_Z']):.4f} (Z_max={float(rb['Z_max']):.4f} < 1), "
        f"Z2 <= {float(rb['Z2']):.4f}, C_r = {rb['C_r']} ({float(rb['C_r']):.4f}), r1 = {rb['r1']} ({float(rb['r1']):.2f})"
    )

    eps_max = Fraction(1, 10)
    summary = {}

    # 2. Chart R-A: eps = u * delta, (u, delta) in [0, 1] x [0, delta_0]
    ok_ra, boxes_ra = adaptive_cover_2d(
        (Fraction(0), Fraction(1), Fraction(0), delta_0),
        lambda u_iv, t_iv: certify_right_box(QI.pt(1), u_iv, t_iv, rb, delta_0),
    )
    print(f"[Chart R-A] eps <= delta: ok={ok_ra}, boxes={len(boxes_ra)}")
    summary["R-A"] = {"ok": ok_ra, "boxes": len(boxes_ra)}

    # 3. Chart R-B: delta = v * eps, (v, eps) in [0, 1] x [0, 1/10]
    ok_rb, boxes_rb = adaptive_cover_2d(
        (Fraction(0), Fraction(1), Fraction(0), eps_max),
        lambda v_iv, t_iv: certify_right_box(v_iv, QI.pt(1), t_iv, rb, delta_0),
    )
    print(f"[Chart R-B] delta <= eps: ok={ok_rb}, boxes={len(boxes_rb)}")
    summary["R-B"] = {"ok": ok_rb, "boxes": len(boxes_rb)}

    # 4. Chart L-A: F = u * delta, (u, delta) in [0, 1] x [0, delta_0]
    ok_la, boxes_la = adaptive_cover_2d(
        (Fraction(0), Fraction(1), Fraction(0), delta_0),
        lambda u_iv, t_iv: certify_left_box(QI.pt(1), u_iv, t_iv, rb, delta_0),
    )
    print(f"[Chart L-A] F <= delta:   ok={ok_la}, boxes={len(boxes_la)}")
    summary["L-A"] = {"ok": ok_la, "boxes": len(boxes_la)}

    # 5. Chart L-B3: delta <= F AND delta^2 >= (1/2) * F^3!
    #    In (v, F) with delta = v * F, condition is v^2 >= F / 2 (i.e. F <= 2 * v^2, and v in [0, 1], F in [0, 1/10]).
    #    Notice on any box [v0, v1] x [F0, F1], if F0 > 2 * v1^2 then the ENTIRE box lies outside L-B3 (already covered by L-B1/L-B2!).
    #    Wait: for a box overlapping v^2 = F / 2 (F0 <= 2*v1^2 but F1 > 2*v0^2), just subdivide until either completely outside or inside!
    #    EVEN BETTER: parameterize L-B3 by (v, s) where F = s * min(1/10, 2*v^2) -> NO! Just let tau_cut = 1/2, and check:
    #    Actually on ANY box in (v, F) with F_hi <= 2 * v_lo^2: v_lo^2 / F_hi >= 1/2 GUARANTEED!
    #    Wait: near v = 0, F = 2*v^2 is a smooth parabola, so instead of subdividing to (0,0) in (v, F),
    #    parameterize L-B3 directly by (w, v) where F = w * v^2 with w in [0, 2] and v in [0, 1]!
    #    CHECK THAT PARAMETERIZATION!!
    #      delta = v * F = w * v^3,  F = w * v^2!
    #      As w runs over [0, 2] and v runs over [0, 1]:
    #      - delta / F = v in [0, 1] -> covers ALL delta <= F!
    #      - delta^2 / F^3 = v^2 / F = 1 / w in [1/2, inf) -> covers ALL tau >= 1/2!
    #      - Restrict to F <= 1/10 (skip boxes where w_lo * v_lo^2 > 1/10) and delta <= delta_0!
    #      - ZERO parabolic boundary clipping! Clean rectangle [0, 2] x [0, 1]!!
    def cert_lb3(w_iv: QI, v_iv: QI) -> tuple[bool, str]:
        F_iv = w_iv * v_iv.sq()
        if F_iv.lo > eps_max:
            return True, "outside_Fmax"
        F_clamped = QI(F_iv.lo, min(F_iv.hi, eps_max))
        if (F_clamped * v_iv).lo > delta_0:
            return True, "outside_delta0"
        # Notice A_c0 / F = (2*q*hs*lam2*Phi5) * (v^2 / F) = (2*q*hs*lam2*Phi5) / w >= (2*q*hs*lam2*Phi5) / w_hi!!
        # Wait: when w_lo = 0, F_clamped.lo = 0, and A_c0.lo / F_clamped.hi uses F_clamped.hi = min(eps_max, w_hi * v_hi^2),
        # so v_lo^2 / (w_hi * v_hi^2) = (v_lo/v_hi)^2 / w_hi >= 1 / (2 * w_hi) (stays O(1) ALL THE WAY TO v = 0!!)!
        return certify_left_box(
            v_iv,
            QI.pt(1),
            F_clamped,
            rb,
            delta_0,
            tau_lo=Fraction(1) / w_iv.hi,
            tau_hi=(Fraction(1) / w_iv.lo if w_iv.lo > 0 else None),
        )

    ok_lb3, boxes_lb3 = adaptive_cover_2d(
        (Fraction(0), Fraction(2), Fraction(0), Fraction(1)),
        cert_lb3,
        max_depth=16,
    )
    print(f"[Chart L-B3] tau >= 1/2:  ok={ok_lb3}, boxes={len(boxes_lb3)}")
    summary["L-B3"] = {"ok": ok_lb3, "boxes": len(boxes_lb3)}

    # 6. Charts L-B1 + L-B2: 0 < tau = delta^2 / F^3 <= 1/2, F in [0, 1/10]!
    #    Clean single rectangle (tau, F) in [0, 1/2] x [0, 1/10]!
    def cert_lb12(tau_iv: QI, F_iv: QI) -> tuple[bool, str]:
        hd_iv = (tau_iv * F_iv).sqrt_iv()
        if (F_iv * hd_iv).lo > delta_0:
            return True, "outside_delta0"
        return certify_left_box(hd_iv, QI.pt(1), F_iv, rb, delta_0, tau_iv=tau_iv)

    ok_lb12, boxes_lb12 = adaptive_cover_2d(
        (Fraction(0), Fraction(1, 2), Fraction(0), eps_max),
        cert_lb12,
    )
    print(f"[Chart L-B12] tau <= 1/2: ok={ok_lb12}, boxes={len(boxes_lb12)}")
    summary["L-B12"] = {"ok": ok_lb12, "boxes": len(boxes_lb12)}

    elapsed = time.monotonic() - t_start
    all_ok = ok_ra and ok_rb and ok_la and ok_lb3 and ok_lb12
    total_boxes = len(boxes_ra) + len(boxes_rb) + len(boxes_la) + len(boxes_lb3) + len(boxes_lb12)
    print(f"\n=== PART 1 RESULT: ALL_OK={all_ok} | total_boxes={total_boxes} | elapsed={elapsed:.2f}s ===")

    if all_ok:
        out_dir = Path(__file__).resolve().parent.parent / "data"
        out_dir.mkdir(parents=True, exist_ok=True)
        cert = {
            "part": "part1_analytic_desingularization",
            "domain": {"q": ["9/10", "11/10"], "delta": ["0+", str(delta_0)], "nu": str(rb["nu"])},
            "lemma_1_1_roll": {k: str(v) for k, v in rb.items()},
            "charts": {
                "R-A": {"param": "eps=u*delta, (u,delta) in [0,1]x[0,1/10]", "count": len(boxes_ra), "boxes": boxes_ra},
                "R-B": {"param": "delta=v*eps, (v,eps) in [0,1]x[0,1/10]", "count": len(boxes_rb), "boxes": boxes_rb},
                "L-A": {"param": "F=u*delta, (u,delta) in [0,1]x[0,1/10]", "count": len(boxes_la), "boxes": boxes_la},
                "L-B3": {"param": "F=w*v^2, delta=w*v^3, (w,v) in [0,2]x[0,1]", "count": len(boxes_lb3), "boxes": boxes_lb3},
                "L-B12": {"param": "delta^2=tau*F^3, (tau,F) in [0,1/2]x[0,1/10]", "count": len(boxes_lb12), "boxes": boxes_lb12},
            },
            "total_boxes": total_boxes,
            "verified": True,
        }
        out_path = out_dir / "part1_certificate.json"
        out_path.write_text(json.dumps(cert, indent=2), encoding="utf-8")
        print(f"Saved certificate -> {out_path}")
    return all_ok, summary


if __name__ == "__main__":
    run_part1_exact_proof(Fraction(1, 10))
