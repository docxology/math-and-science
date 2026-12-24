"""Standalone Exact-Q Point Witness Certifier (zero local paths, zero external deps in verifier).

Certifies and prints outward-rounded (provably true!) exact-Q bounds for ALL point witnesses in paper.tex:
  1. 12 re-entrant real period-doubling (sigma = q/2) bubble transect points.
  2. 6 extended-regime points outside [0.9, 1.1] x [0.25, 4] (q in [0.7, 1.3], r <= 8).
  3. 3 Table 1 audit checkpoints of Konev-Vyazanitsyn-Knyazev at q = 1, r in {0.25, 1, 4}.
  4. 2 off-critical O(t^{5/3}) resonance checkpoints at (q, delta) = (1.001, 1e-3) and (0.999, 1e-3).

Every published lower bound is floored in exact Q and asserted <= the exact rational lower bound;
every published upper bound (r0) is ceiled in exact Q and asserted >= the exact rational upper bound.
"""

from __future__ import annotations

import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from part2_affine_verifier import (
    float_to_dyadic,
    verify_bloch_box_affine_q,
    verify_roll_box_affine_q,
)


def fmt_floor(x: Fraction, digits: int = 6) -> str:
    """Exact decimal floor to `digits` decimal places, verified <= x in exact Q."""
    scale = 10 ** digits
    m = (x.numerator * scale) // x.denominator
    assert Fraction(m, scale) <= x
    sign = "-" if m < 0 else ""
    am = abs(m)
    return f"{sign}{am // scale}.{am % scale:0{digits}d}"


def fmt_ceil_sci(x: Fraction, sig_figs: int = 2) -> str:
    """Exact scientific-notation ceiling to `sig_figs` significant digits, verified >= x in exact Q."""
    assert x > 0
    exp = int(math.floor(math.log10(float(x))))
    # Compute exact scaled value x / 10^(exp - (sig_figs - 1))
    p = exp - (sig_figs - 1)
    if p >= 0:
        den = 10 ** p
        num = x.numerator
        q_den = x.denominator * den
    else:
        num = x.numerator * (10 ** (-p))
        q_den = x.denominator
    m = (num + q_den - 1) // q_den
    if m >= 10 ** sig_figs:
        m = (m + 9) // 10
        exp += 1
        p += 1
    # Verify exact >= x!
    ub = Fraction(m) * (Fraction(10) ** p)
    assert ub >= x, f"fmt_ceil_sci failed: {ub} < {x}"
    mant = m / (10 ** (sig_figs - 1))
    return f"{mant:.{sig_figs - 1}f}e{exp:+03d}"


def solve_roll_witness_pt(qf: float, rf: float, N: int, bits_a: int = 32, bits_A: int = 24):
    """Untrusted float64 Newton witness generator for a point (q, r)."""
    rc = (1.0 - qf * qf) ** 2
    delta = math.sqrt(max(1e-12, rf - rc))
    ks = np.arange(1, N + 1, dtype=np.float64)
    lam = (qf * ks) ** 2 * (((qf * ks) ** 2 - 1.0) ** 2 - rf)
    lam2 = max(1.0, 12.0 * (qf ** 4) * (5.0 * qf * qf - 2.0) - 4.0 * qf * qf * delta * delta)

    # Smooth continuation in steps of <= 0.25 from r_start = 0.25 so Newton never leaves the Theorem A branch!
    r_steps = [rf]
    if rf > 1.25:
        n_st = max(6, int(math.ceil((rf - 0.25) / 0.25))) + 1
        r_steps = list(np.linspace(0.25, rf, n_st))

    a = np.zeros(N, dtype=np.float64)
    r_init = r_steps[0]
    d_init = math.sqrt(max(1e-12, r_init - rc))
    a[0] = d_init * math.sqrt(max(1.0, 12.0 * (qf ** 4) * (5.0 * qf * qf - 2.0)))
    a[1] = -qf * d_init * d_init

    def og(arr, idx):
        if idx == 0 or abs(idx) > N:
            return 0.0
        return float(arr[idx - 1]) if idx > 0 else -float(arr[-idx - 1])

    for r_cur in r_steps:
        lam_cur = (qf * ks) ** 2 * (((qf * ks) ** 2 - 1.0) ** 2 - r_cur)
        for _ in range(35):
            F = np.zeros(N, dtype=np.float64)
            J = np.zeros((N, N), dtype=np.float64)
            for k in range(1, N + 1):
                conv = sum(og(a, m) * og(a, k - m) for m in range(-N, N + 1))
                F[k - 1] = lam_cur[k - 1] * a[k - 1] + 0.5 * qf * k * conv
                for j in range(1, N + 1):
                    J[k - 1, j - 1] = (lam_cur[k - 1] if k == j else 0.0) + qf * k * (og(a, k - j) - og(a, k + j))
            if np.max(np.abs(F)) < 1e-14:
                break
            a -= np.linalg.solve(J, F)

    if a[0] < 0:
        a[0::2] *= -1.0
        # Recompute Jacobian on the a1 > 0 sign branch
        lam_cur = (qf * ks) ** 2 * (((qf * ks) ** 2 - 1.0) ** 2 - rf)
        J = np.zeros((N, N), dtype=np.float64)
        for k in range(1, N + 1):
            for j in range(1, N + 1):
                J[k - 1, j - 1] = (lam_cur[k - 1] if k == j else 0.0) + qf * k * (og(a, k - j) - og(a, k + j))

    A_N = np.linalg.inv(J)
    a0_q = [float_to_dyadic(float(v), bits=bits_a) for v in a]
    A_N_q = [[float_to_dyadic(float(A_N[i, j]), bits=bits_A) for j in range(N)] for i in range(N)]
    return a0_q, A_N_q, a


def solve_bloch_witness_pt(qf: float, rf: float, sf: float, a_f: np.ndarray, M: int, bits_p: int = 32, bits_A: int = 24):
    """Untrusted float64 Bloch eigenpair witness generator (uses Schur complement near onset!)."""
    N = len(a_f)
    dim_p = 2 * M + 1
    dim = dim_p + 1
    L = np.zeros((dim_p, dim_p), dtype=np.float64)
    for n in range(-M, M + 1):
        kap = sf + n * qf
        k2 = kap * kap
        L[n + M, n + M] = k2 * (rf - (1.0 - k2) ** 2)
        for j in range(-M, M + 1):
            if n != j:
                k = n - j
                if abs(k) <= N:
                    L[n + M, j + M] = -kap * (a_f[k - 1] if k > 0 else -a_f[-k - 1])

    # Use Schur complement for tiny r to avoid float64 ill-conditioning!
    if rf < 1e-3:
        crit = [M - 1, M, M + 1]
        tail = [i for i in range(dim_p) if i not in crit]
        S0 = L[np.ix_(crit, crit)] - L[np.ix_(crit, tail)] @ np.linalg.solve(L[np.ix_(tail, tail)], L[np.ix_(tail, crit)])
        ev, ec = np.linalg.eig(S0)
        idx = int(np.argmax(ev.real))
        lam_c = complex(ev[idx])
        vc = ec[:, idx]
        vt = -np.linalg.solve(L[np.ix_(tail, tail)] - lam_c * np.eye(len(tail)), L[np.ix_(tail, crit)] @ vc)
        p_c = np.zeros(dim_p, dtype=np.complex128)
        p_c[crit] = vc
        p_c[tail] = vt
    else:
        vals, vecs = np.linalg.eig(L)
        idx = int(np.argmax(vals.real))
        lam_c = complex(vals[idx])
        p_c = vecs[:, idx].astype(np.complex128)

    is_real = abs(lam_c.imag) < 1e-9
    if is_real:
        lam_v = float(lam_c.real)
        p_v = p_c.real.astype(np.float64)
        n_star_i = int(np.argmax(np.abs(p_v)))
        p_v /= p_v[n_star_i]
        n_star = n_star_i - M
        for _ in range(20):
            H = np.zeros(dim, dtype=np.float64)
            J = np.zeros((dim, dim), dtype=np.float64)
            H[0] = p_v[n_star_i] - 1.0
            J[0, 1 + n_star_i] = 1.0
            H[1:] = L @ p_v - lam_v * p_v
            J[1:, 0] = -p_v
            J[1:, 1:] = L - lam_v * np.eye(dim_p)
            if np.max(np.abs(H)) < 1e-14:
                break
            step = np.linalg.solve(J, H)
            lam_v -= step[0]; p_v -= step[1:]
        A_fin = np.linalg.inv(J)
        lam0_q = (float_to_dyadic(lam_v, bits=bits_p), Fraction(0))
        p0_q = [(float_to_dyadic(float(v), bits=bits_p), Fraction(0)) for v in p_v]
        A_q = [[(float_to_dyadic(float(A_fin[i, j]), bits=bits_A), Fraction(0)) for j in range(dim)] for i in range(dim)]
    else:
        if lam_c.imag < 0:
            lam_c = lam_c.conjugate()
            p_c = p_c.conjugate()
        lam_v = lam_c
        p_v = p_c
        n_star_i = int(np.argmax(np.abs(p_v)))
        p_v /= p_v[n_star_i]
        n_star = n_star_i - M
        for _ in range(20):
            H = np.zeros(dim, dtype=np.complex128)
            J = np.zeros((dim, dim), dtype=np.complex128)
            H[0] = p_v[n_star_i] - 1.0
            J[0, 1 + n_star_i] = 1.0
            H[1:] = L @ p_v - lam_v * p_v
            J[1:, 0] = -p_v
            J[1:, 1:] = L - lam_v * np.eye(dim_p)
            if np.max(np.abs(H)) < 1e-14:
                break
            step = np.linalg.solve(J, H)
            lam_v -= step[0]; p_v -= step[1:]
        A_fin = np.linalg.inv(J)
        lam0_q = (float_to_dyadic(lam_v.real, bits=bits_p), float_to_dyadic(lam_v.imag, bits=bits_p))
        p0_q = [(float_to_dyadic(float(v.real), bits=bits_p), float_to_dyadic(float(v.imag), bits=bits_p)) for v in p_v]
        A_q = [[(float_to_dyadic(float(A_fin[i, j].real), bits=bits_A), float_to_dyadic(float(A_fin[i, j].imag), bits=bits_A)) for j in range(dim)] for i in range(dim)]

    return is_real, lam0_q, p0_q, n_star, A_q


def _odd_get_q(a: list[Fraction], idx: int) -> Fraction:
    N = len(a)
    if idx == 0 or abs(idx) > N:
        return Fraction(0)
    return a[idx - 1] if idx > 0 else -a[-idx - 1]


def verify_roll_point_exact_q(q: Fraction, r: Fraction, nu: Fraction, a_bar: list[Fraction], A_N: list[list[Fraction]]) -> dict:
    """Zero-truncation exact-Q point roll verifier in l^1_nu (achieves ~1e-16 radii even at delta = 1e-3!)."""
    N = len(a_bar)
    s_np1 = q * (N + 1)
    assert s_np1 > 1 and (s_np1 * s_np1 - 1) ** 2 > r
    lam_np1 = (s_np1 ** 2) * ((s_np1 * s_np1 - 1) ** 2 - r)
    mu_N = Fraction(N + 1) / lam_np1
    nu_pow = [nu ** k for k in range(2 * N + 2)]
    a_norm = sum(abs(a_bar[k]) * nu_pow[k + 1] for k in range(N))

    conv = [Fraction(0)] * (2 * N + 1)
    for k in range(1, 2 * N + 1):
        conv[k] = sum(_odd_get_q(a_bar, m) * _odd_get_q(a_bar, k - m) for m in range(-N, N + 1))

    F_fin = []
    lam_list = []
    for k in range(1, N + 1):
        sk = (q * k) ** 2
        lk = sk * ((sk - 1) ** 2 - r)
        lam_list.append(lk)
        F_fin.append(lk * a_bar[k - 1] + q * k * conv[k] / 2)

    Y0_fin = sum(abs(sum(A_N[i][j] * F_fin[j] for j in range(N))) * nu_pow[i + 1] for i in range(N))
    Y0_tail = Fraction(0)
    for k in range(N + 1, 2 * N + 1):
        if conv[k] != 0:
            sk = (q * k) ** 2
            lk = sk * ((sk - 1) ** 2 - r)
            Y0_tail += (q * k * abs(conv[k]) / (2 * lk)) * nu_pow[k]
    Y0 = Y0_fin + Y0_tail

    DF = [[(lam_list[k - 1] if k == j else Fraction(0)) + q * k * (_odd_get_q(a_bar, k - j) - _odd_get_q(a_bar, k + j)) for j in range(1, N + 1)] for k in range(1, N + 1)]
    Z0 = max(
        sum(abs((Fraction(1) if i == j else Fraction(0)) - sum(A_N[i][k] * DF[k][j] for k in range(N))) * nu_pow[i + 1] for i in range(N)) / nu_pow[j + 1]
        for j in range(N)
    )
    Z1_fin = max(
        sum(abs(sum(A_N[i][k - 1] * q * k * (-a_bar[j - k - 1]) for k in range(1, N + 1) if j - k <= N)) * nu_pow[i + 1] for i in range(N)) / nu_pow[j]
        for j in range(N + 1, 2 * N + 1)
    )
    Z1_tail = 2 * q * mu_N * a_norm
    Z_tot = max(Z0, Z1_fin) + Z1_tail
    AN_KN = max(Fraction(k) * sum(abs(A_N[i][k - 1]) * nu_pow[i + 1] for i in range(N)) / nu_pow[k] for k in range(1, N + 1))
    Z2 = 2 * q * max(AN_KN, mu_N)

    assert Z_tot < 1
    omz = Fraction(1) - Z_tot
    disc = omz * omz - 4 * Y0 * Z2
    assert disc > 0
    # Integer sqrt lower bound on disc
    p_d, q_d = disc.numerator, disc.denominator
    sh = max(0, ((q_d.bit_length() - p_d.bit_length()) // 2) + 64)
    m_lo = math.isqrt((p_d << (2 * sh)) // q_d)
    sd_lb = Fraction(m_lo, 1 << sh)
    assert sd_lb * sd_lb <= disc
    r0_raw = (omz - sd_lb) / (2 * Z2)
    r1_raw = (omz + sd_lb) / (2 * Z2)
    r0 = min((r0_raw + r1_raw) / 2, r0_raw * Fraction(102, 100) + Fraction(1, 1 << 64))
    r1 = max((r0_raw + r1_raw) / 2, r1_raw * Fraction(99, 100))
    assert r0 > 0 and r0 < r1 and Z2 * r0 * r0 - omz * r0 + Y0 < 0 and Z2 * r1 * r1 - omz * r1 + Y0 < 0
    assert a_bar[0] - r0 / nu > 0
    return {"verified": True, "r0": r0, "r1": r1, "Y0": Y0, "Z_tot": Z_tot, "Z2": Z2}


def _c_abs_ub(re: Fraction, im: Fraction) -> Fraction:
    if im == 0:
        return abs(re)
    if re == 0:
        return abs(im)
    s = re * re + im * im
    p, q = s.numerator, s.denominator
    sh = max(0, ((q.bit_length() - p.bit_length()) // 2) + 48)
    sc = ((p << (2 * sh)) + q - 1) // q
    m = math.isqrt(sc)
    if m * m < sc:
        m += 1
    u = Fraction(m, 1 << sh)
    assert u * u >= s
    return u


def verify_bloch_point_exact_q(
    q: Fraction, r: Fraction, nu: Fraction, sigma: Fraction,
    a_bar: list[Fraction], r0_roll: Fraction, is_real: bool,
    lam0: tuple[Fraction, Fraction], p0: list[tuple[Fraction, Fraction]],
    n_star: int, A_fin: list[list[tuple[Fraction, Fraction]]],
) -> dict:
    """Zero-truncation exact-Q point Bloch verifier in l^1_nu(Z)."""
    N = len(a_bar)
    dim_p = len(p0)
    M = (dim_p - 1) // 2
    dim = dim_p + 1
    lam_re, lam_im = lam0
    assert sigma > 0 and sigma <= q / 2 and lam_re > 0
    kap_min = (M + 1) * q - sigma
    assert kap_min > 1 and (kap_min * kap_min - 1) ** 2 > r
    g_min_abs = (kap_min ** 2) * ((kap_min * kap_min - 1) ** 2 - r)
    rho_tail = Fraction(1) / (g_min_abs + lam_re)
    eta_tail = kap_min / g_min_abs

    nu_pow = [nu ** k for k in range(M + N + 2)]
    w_fin = [Fraction(1)] + [nu_pow[abs(n)] for n in range(-M, M + 1)]
    a_norm = sum(abs(a_bar[k]) * nu_pow[k + 1] for k in range(N))
    delta_u = 2 * r0_roll

    pr = [p0[i][0] for i in range(dim_p)]
    pi = [p0[i][1] for i in range(dim_p)]
    p_norm = sum(_c_abs_ub(pr[n + M], pi[n + M]) * nu_pow[abs(n)] for n in range(-M, M + 1))

    conv_r = {}
    conv_i = {}
    for n in range(-(M + N), M + N + 1):
        sr = Fraction(0); si = Fraction(0)
        for j in range(-M, M + 1):
            ak = _odd_get_q(a_bar, n - j)
            if ak != 0:
                sr += ak * pr[j + M]
                si += ak * pi[j + M]
        conv_r[n] = sr; conv_i[n] = si

    Hr = [pr[n_star + M] - 1]
    Hi = [pi[n_star + M]]
    kaps = []
    gs = []
    for n in range(-M, M + 1):
        kap = sigma + n * q
        k2 = kap * kap
        gn = k2 * (r - (1 - k2) ** 2)
        kaps.append(kap); gs.append(gn)
        Hr.append((gn - lam_re) * pr[n + M] + lam_im * pi[n + M] - kap * conv_r[n])
        Hi.append((gn - lam_re) * pi[n + M] - lam_im * pr[n + M] - kap * conv_i[n])

    Ar = [[A_fin[i][j][0] for j in range(dim)] for i in range(dim)]
    Ai = [[A_fin[i][j][1] for j in range(dim)] for i in range(dim)]

    Y0_fin = Fraction(0)
    for i in range(dim):
        vr = sum(Ar[i][j] * Hr[j] - Ai[i][j] * Hi[j] for j in range(dim))
        vi = sum(Ar[i][j] * Hi[j] + Ai[i][j] * Hr[j] for j in range(dim))
        Y0_fin += _c_abs_ub(vr, vi) * w_fin[i]

    Y0_tail = Fraction(0)
    for n in list(range(-(M + N), -M)) + list(range(M + 1, M + N + 1)):
        if conv_r[n] != 0 or conv_i[n] != 0:
            kap = abs(sigma + n * q)
            g_abs = (kap * kap) * ((kap * kap - 1) ** 2 - r)
            Y0_tail += (kap * _c_abs_ub(conv_r[n], conv_i[n]) / (g_abs + lam_re)) * nu_pow[abs(n)]

    A_norm = Fraction(0)
    AK_norm = Fraction(0)
    for j in range(dim):
        cs = sum(_c_abs_ub(Ar[i][j], Ai[i][j]) * w_fin[i] for i in range(dim))
        A_norm = max(A_norm, cs / w_fin[j])
        if j >= 1:
            AK_norm = max(AK_norm, cs * abs(kaps[j - 1]) / w_fin[j])
    K_op = max(AK_norm, eta_tail)
    Y0 = Y0_fin + Y0_tail + K_op * delta_u * p_norm

    # Z0_fin:
    Z0_fin = Fraction(0)
    for j in range(dim):
        dhr = [Fraction(0)] * dim
        dhi = [Fraction(0)] * dim
        if j == 0:
            for idx in range(dim_p):
                dhr[1 + idx] = -pr[idx]; dhi[1 + idx] = -pi[idx]
        else:
            j_idx = j - 1; j_n = j_idx - M
            if j_n == n_star:
                dhr[0] = Fraction(1)
            for n_idx in range(dim_p):
                n_v = n_idx - M
                dhr[1 + n_idx] = ((gs[n_idx] - lam_re) if n_idx == j_idx else Fraction(0)) - kaps[n_idx] * _odd_get_q(a_bar, n_v - j_n)
                dhi[1 + n_idx] = (-lam_im) if n_idx == j_idx else Fraction(0)
        cs = Fraction(0)
        for i in range(dim):
            vr = (Fraction(1) if i == j else Fraction(0)) - sum(Ar[i][k] * dhr[k] - Ai[i][k] * dhi[k] for k in range(dim))
            vi = -sum(Ar[i][k] * dhi[k] + Ai[i][k] * dhr[k] for k in range(dim))
            cs += _c_abs_ub(vr, vi) * w_fin[i]
        Z0_fin = max(Z0_fin, cs / w_fin[j])

    Z1_fin = Fraction(0)
    for j_n in list(range(-(M + N), -M)) + list(range(M + 1, M + N + 1)):
        col_r = [-kaps[n_idx] * _odd_get_q(a_bar, (n_idx - M) - j_n) for n_idx in range(dim_p)]
        cs = Fraction(0)
        for i in range(dim):
            vr = sum(Ar[i][1 + k] * col_r[k] for k in range(dim_p))
            vi = sum(Ai[i][1 + k] * col_r[k] for k in range(dim_p))
            cs += _c_abs_ub(vr, vi) * w_fin[i]
        Z1_fin = max(Z1_fin, cs / nu_pow[abs(j_n)])

    Z_tot = max(Z0_fin, Z1_fin) + eta_tail * 2 * a_norm + K_op * delta_u
    Z2 = 2 * max(A_norm, rho_tail)
    assert Z_tot < 1
    omz = Fraction(1) - Z_tot
    disc = omz * omz - 4 * Y0 * Z2
    assert disc > 0
    p_d, q_d = disc.numerator, disc.denominator
    sh = max(0, ((q_d.bit_length() - p_d.bit_length()) // 2) + 64)
    m_lo = math.isqrt((p_d << (2 * sh)) // q_d)
    sd_lb = Fraction(m_lo, 1 << sh)
    assert sd_lb * sd_lb <= disc
    r0_raw = (omz - sd_lb) / (2 * Z2)
    r1_raw = (omz + sd_lb) / (2 * Z2)
    r0 = min((r0_raw + r1_raw) / 2, r0_raw * Fraction(102, 100) + Fraction(1, 1 << 64))
    assert r0 > 0 and Z2 * r0 * r0 - omz * r0 + Y0 < 0
    re_lb = lam_re - r0
    assert re_lb > 0 and Fraction(1) - r0 / nu_pow[abs(n_star)] > 0
    return {"verified": True, "r0": r0, "re_lambda_lb": re_lb, "Y0": Y0, "Z_tot": Z_tot, "Z2": Z2}


def certify_point(tag: str, group: str, q: Fraction, r: Fraction, sigma: Fraction, N: int, M: int) -> dict:
    nu = Fraction(21, 20)
    qf, rf, sf = float(q), float(r), float(sigma)
    a0, A_N, a_f = solve_roll_witness_pt(qf, rf, N=N)
    r_res = verify_roll_point_exact_q(q, r, nu, a0, A_N)
    assert r_res["verified"], f"Roll fail on {tag}: {r_res}"

    is_real, lam0, p0, n_star, A_fin = solve_bloch_witness_pt(qf, rf, sf, a_f, M=M)
    b_res = verify_bloch_point_exact_q(
        q, r, nu, sigma, a0, r_res["r0"], is_real, lam0, p0, n_star, A_fin
    )
    assert b_res["verified"], f"Bloch fail on {tag}: {b_res}"

    re_lb: Fraction = b_res["re_lambda_lb"]
    r0_b: Fraction = b_res["r0"]
    r0_r: Fraction = r_res["r0"]
    rec = {
        "tag": tag,
        "group": group,
        "q": str(q),
        "r": str(r),
        "sigma": str(sigma),
        "N": N,
        "M": M,
        "is_real": is_real,
        "a1_exact": str(a0[0]),
        "a1_float": float(a0[0]),
        "roll_r0_exact": str(r0_r),
        "roll_r0_ceil": fmt_ceil_sci(r0_r, 2),
        "roll_r1_exact": str(r_res["r1"]),
        "lambda_re_exact": str(lam0[0]),
        "lambda_im_exact": str(lam0[1]),
        "re_lambda_lb_exact": str(re_lb),
        "re_lambda_lb_floor6": fmt_floor(re_lb, 6),
        "bloch_r0_exact": str(r0_b),
        "bloch_r0_ceil2": fmt_ceil_sci(r0_b, 2),
        "verified": True,
    }
    return rec


def main():
    specs = [
        # 1. Re-entrant Period-Doubling Bubble Transect (12 points, sigma = q/2)
        ("pd_q1_r00032", "pd_transect", Fraction(1), Fraction(32, 10000), Fraction(1, 2), 14, 10),
        ("pd_q1_r00040", "pd_transect", Fraction(1), Fraction(40, 10000), Fraction(1, 2), 14, 10),
        ("pd_q1_r00050", "pd_transect", Fraction(1), Fraction(50, 10000), Fraction(1, 2), 14, 10),
        ("pd_q1_r00100", "pd_transect", Fraction(1), Fraction(100, 10000), Fraction(1, 2), 14, 10),
        ("pd_q1_r00200", "pd_transect", Fraction(1), Fraction(200, 10000), Fraction(1, 2), 14, 10),
        ("pd_q1_r00400", "pd_transect", Fraction(1), Fraction(400, 10000), Fraction(1, 2), 14, 10),
        ("pd_q1_r00500", "pd_transect", Fraction(1), Fraction(500, 10000), Fraction(1, 2), 14, 10),
        ("pd_q1_r00800", "pd_transect", Fraction(1), Fraction(800, 10000), Fraction(1, 2), 14, 10),
        ("pd_q1_r01050", "pd_transect", Fraction(1), Fraction(1050, 10000), Fraction(1, 2), 14, 10),
        ("pd_q095_r0035", "pd_transect", Fraction(95, 100), Fraction(35, 1000), Fraction(95, 200), 14, 10),
        ("pd_q105_r0075", "pd_transect", Fraction(105, 100), Fraction(75, 1000), Fraction(105, 200), 14, 10),
        ("pd_q110_r0140", "pd_transect", Fraction(110, 100), Fraction(140, 1000), Fraction(110, 200), 14, 10),
        # 2. Extended Regime Outside [0.9, 1.1] x [0.25, 4] (6 points)
        ("ext_q070_r050", "extended", Fraction(7, 10), Fraction(1, 2), Fraction(7, 20), 18, 14),
        ("ext_q080_r050", "extended", Fraction(8, 10), Fraction(1, 2), Fraction(4, 10), 18, 14),
        ("ext_q120_r100", "extended", Fraction(12, 10), Fraction(1), Fraction(21, 200), 18, 14),
        ("ext_q130_r100", "extended", Fraction(13, 10), Fraction(1), Fraction(13, 20), 18, 14),
        ("ext_q100_r600", "extended", Fraction(1), Fraction(6), Fraction(1, 2), 20, 16),
        ("ext_q100_r800", "extended", Fraction(1), Fraction(8), Fraction(1, 2), 20, 16),
        # 3. Table 1 Audit Checkpoints of KVK at q = 1 (3 points)
        ("t1_q100_r025", "table1_audit", Fraction(1), Fraction(1, 4), Fraction(11, 80), 16, 12),
        ("t1_q100_r100", "table1_audit", Fraction(1), Fraction(1), Fraction(23, 80), 18, 14),
        ("t1_q100_r400", "table1_audit", Fraction(1), Fraction(4), Fraction(1, 2), 20, 16),
        # 4. Off-Critical O(t^{5/3}) Resonance Checkpoints (2 points, delta = 1/1000, eps = +-1/1000, mu = 2e-6)
        ("res_q1001_d1e3", "off_critical_t53", Fraction(1001, 1000), (1 - Fraction(1001, 1000) ** 2) ** 2 + Fraction(1, 1000) ** 2, Fraction(35, 10000), 12, 12),
        ("res_q0999_d1e3", "off_critical_t53", Fraction(999, 1000), (1 - Fraction(999, 1000) ** 2) ** 2 + Fraction(1, 1000) ** 2, Fraction(14, 10000), 12, 12),
    ]

    records = []
    print("=== EXACT-Q STANDALONE CERTIFICATION OF ALL 23 TABLE 3 & PROSE WITNESSES ===")
    for tag, grp, q, r, sig, N, M in specs:
        rec = certify_point(tag, grp, q, r, sig, N, M)
        records.append(rec)
        extra = ""
        if grp == "off_critical_t53":
            eps = q - Fraction(1)
            delta2 = r - (Fraction(1) - q * q) ** 2
            mu = delta2 + eps * eps
            ratio_mu = Fraction(rec["re_lambda_lb_exact"]) / mu
            rec["mu_exact"] = str(mu)
            rec["re_over_mu_floor2"] = fmt_floor(ratio_mu, 2)
            extra = f" | mu={float(mu):.1e}, Re/mu >= {rec['re_over_mu_floor2']}"
        print(
            f"  [PASS] {tag:15s} ({grp:16s}): a1={rec['a1_float']:.6f} (roll r0<={rec['roll_r0_ceil']}), "
            f"real={str(rec['is_real']):5s}, Re(Lam*) >= {rec['re_lambda_lb_floor6']} (bloch r0<={rec['bloch_r0_ceil2']}){extra}"
        )

    out_all = ROOT / "data" / "point_witnesses_certificate.json"
    out_all.write_text(json.dumps({"verified": True, "count": len(records), "points": records}, indent=2), encoding="utf-8")
    # Also update pd_bubble_transect.json with the clean outward-rounded PD records
    pd_only = [r for r in records if r["group"] == "pd_transect"]
    pd_compat = [
        {
            "tag": r["tag"], "q": r["q"], "r": r["r"], "sigma": r["sigma"],
            "is_real": r["is_real"], "a1": r["a1_float"],
            "roll_r0": float(Fraction(r["roll_r0_exact"])),
            "lambda_re": float(Fraction(r["lambda_re_exact"])),
            "lambda_re_lb": float(Fraction(r["re_lambda_lb_exact"])),
            "re_lambda_lb_floor6": r["re_lambda_lb_floor6"],
            "bloch_r0": float(Fraction(r["bloch_r0_exact"])),
            "bloch_r0_ceil2": r["bloch_r0_ceil2"],
            "verified": True,
        }
        for r in pd_only
    ]
    (ROOT / "data" / "pd_bubble_transect.json").write_text(
        json.dumps({"verified": True, "points": pd_compat}, indent=2), encoding="utf-8"
    )
    print(f"\nSaved all 23 certified witnesses -> {out_all}")


if __name__ == "__main__":
    main()
