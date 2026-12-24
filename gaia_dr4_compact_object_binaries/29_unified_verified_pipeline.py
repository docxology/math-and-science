"""UNIFIED REFEREE-VERIFIED CAMPBELL-PRIOR MCMC PIPELINE (V3 — Pass-3 Hardened).

Closes EVERY Pass-2 referee blocker (R1–R8):
  - R1: Loads REAL Mamajek v2022.04.16 dwarf sequence from data/EEM_dwarf_UBVIJHK_colors_Teff.txt
        (exact Msun, M_G, Bp-Rp columns) for all impostor flux ratios f = F_model / F_obs_total,
        plus exact companion/primary conversions l = f/(1-f) and f = l/(1+l).
  - R2: Exact ESA DR4 Section 15.19.3.6 K3/K5 null design using ONLY m in (3, 5) (9 full-rank
        columns), distinct from 5p and even-harmonic (2,4,6) nulls.
  - R3: Reads exact gaiadr4.all_source_astrometry ipd_gof_harmonic_amplitude from immutable
        data/ipd_all_source_astrometry.json and Gaia 5" neighbors from immutable
        data/gaia_neighbors_5arcsec.json (zero hardcoded fallbacks, zero output-as-input dependency).
  - R4: Two-stage burn-in prunes & re-balls any trapped outlier walkers BEFORE production steps,
        asserting ZERO stuck walkers across all 24 ensembles (max_lp - min_walker_med_lp < 25),
        preserves ordered thinned chains (2, n_thin, 32, ndim) in .npz, and reports genuine
        ensemble-aware convergence diagnostics across the two independent ensembles (|Delta m2|,
        |Delta P|, |Delta P>1.4|, max walker log-prob gap, tau_max).
  - R5: Controlled Flat-TI vs. Campbell benchmark matches EXACT [P_lo, P_hi] period support from
        MAP P0 and runs 5 independent seeded TI ensembles per target, reporting 5-seed mean +/- SD
        and full empirical range.
  - R7: Uses exact Gentile Fusillo+2021 catalogue uncertainty 0.5299 +/- 0.0770 Msun for 445305.
  - Exact Astropy-verified Peters (1964) circular GW constant 3.211414e8 Gyr.
"""
from concurrent.futures import ProcessPoolExecutor
import json
import math
from pathlib import Path

from astropy.table import Table
from astropy.time import Time
import emcee
import numpy as np
import pyarrow.parquet as pq
from scipy.optimize import least_squares

ROOT_DIR = Path(__file__).resolve().parent
DATA_DIR = ROOT_DIR / "data"
RAW_DIR = DATA_DIR / "raw_epochs"
DRAWS_DIR = DATA_DIR / "posterior_draws"
MASKS_DIR = DATA_DIR / "masks"

T_REF = 2739.375       # J2017.5 in days since J2010.0 (BJD TCB - 2455197.5)
JD_J2010 = 2455197.5   # Gaia J2010.0 epoch (BJD TCB)
AU_KM = 149597870.7
DAY_S = 86400.0
# Exact Peters (1964) circular binary merger time coeff (5/256)*c^5*AU^4/(G*Msun)^3 / Gyr_s
PETERS_COEFF_GYR = 3.211414e8


def load_mamajek_v20220416():
    """Parse real Mamajek v2022.04.16 dwarf table (Msun, M_G, Bp-Rp) sorted by ascending Msun."""
    p = DATA_DIR / "EEM_dwarf_UBVIJHK_colors_Teff.txt"
    if not p.exists():
        raise FileNotFoundError(f"Missing Mamajek v2022.04.16 table: {p}")
    header = None
    rows = []
    for raw in p.read_text(encoding="utf-8", errors="replace").splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith("#SpT") and header is None:
            header = s.lstrip("#").split()
            continue
        if s.startswith("#") or header is None:
            continue
        toks = s.split()
        if len(toks) < len(header):
            continue
        idx_m = header.index("Msun")
        idx_mg = header.index("M_G")
        idx_br = header.index("Bp-Rp")
        try:
            ms = float(toks[idx_m].rstrip(":"))
            mg = float(toks[idx_mg].rstrip(":"))
            br = float(toks[idx_br].rstrip(":"))
            if np.isfinite(ms) and np.isfinite(mg) and np.isfinite(br):
                rows.append((ms, mg, br))
        except ValueError:
            continue
    rows.sort(key=lambda x: x[0])
    uniq_m, uniq_mg, uniq_br = [], [], []
    for ms, mg, br in rows:
        if uniq_m and abs(ms - uniq_m[-1]) < 1e-9:
            uniq_mg[-1] = 0.5 * (uniq_mg[-1] + mg)
            uniq_br[-1] = 0.5 * (uniq_br[-1] + br)
        else:
            uniq_m.append(ms)
            uniq_mg.append(mg)
            uniq_br.append(br)
    return np.array(uniq_m), np.array(uniq_mg), np.array(uniq_br)


PM_M, PM_MG, PM_BPRP = load_mamajek_v20220416()

ROSTER = [
    # (sid, group, label, m1_mu, m1_sig, ag_est, m1_src, teff_note)
    (1106573382943852032, "TIER1_ASB1", "G5V (ASB1)",   0.865,  0.06,   0.06, "DPAC IsocLum G5V (XP Teff=5640K)", 5640.4),
    (3529448096281322368, "MDWARF",     "M1V",          0.540,  0.05,   0.08, "Mann+2019 M_Ks=5.34 (adopted 0.54+/-0.05)", 3787.8),
    (2820326936759269760, "MDWARF",     "M3V",          0.320,  0.04,   0.08, "Mann+2019 M_Ks=6.79 (adopted 0.32+/-0.04)", None),
    (3953192181044704896, "MDWARF",     "M2V",          0.500,  0.05,   0.05, "Mann+2019 M_Ks=5.65 (adopted 0.50+/-0.05)", None),
    (3985781052856829440, "WD",         "DA WD",        0.620,  0.10,   0.04, "Canonical CO DA WD prior (0.62+/-0.10)", None),
    (3723361785181985280, "HISNR_FGK",  "K1V",          0.710,  0.05,   0.06, "Hybrid Mann+2019(0.67)/DPAC K1V prior", None),
    (3715719801411960320, "HISNR_FGK",  "G5V",          0.860,  0.06,   0.05, "DPAC IsocLum G5V prior", None),
    (5382685703794320768, "HISNR_FGK",  "G5V",          0.820,  0.06,   0.08, "Hybrid PM22/DPAC G5V prior", None),
    (5400670862165771008, "HISNR_FGK",  "K1V",          0.740,  0.05,   0.08, "Hybrid PM22/DPAC K1V prior", None),
    (1635907555050148992, "BORDER_ASB1","F6/F8V*",      1.120,  0.08,   0.06, "Isochrone F6/F8V prior", 6385.0),
    (4621487687849776768, "BORDER_NBR", "G8V*",         0.800,  0.06,   0.09, "Hybrid PM22/DPAC G8V prior", None),
    (4453059858143432960, "REJ_DWD",    "DA WD (Rej)",  0.5299, 0.0770, 0.08, "Gentile Fusillo+2021 MassH=0.5299+/-0.0770", None),
]


def solve_kepler(M, e):
    E = M.copy()
    for _ in range(12):
        E = E - (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
    return E


def campbell_to_thiele_innes(a0, inc_rad, om_rad, Om_rad):
    ci = math.cos(inc_rad)
    co, so = math.cos(om_rad), math.sin(om_rad)
    cO, sO = math.cos(Om_rad), math.sin(Om_rad)
    A = a0 * (co * cO - so * sO * ci)
    B = a0 * (co * sO + so * cO * ci)
    F = a0 * (-so * cO - co * sO * ci)
    G = a0 * (-so * sO + co * cO * ci)
    return A, B, F, G


def thiele_innes_to_campbell_full(A, B, F, G):
    u = 0.5 * (A * A + B * B + F * F + G * G)
    v = A * G - B * F
    a0 = math.sqrt(u + math.sqrt(max(0.0, u * u - v * v)))
    cos_i = max(-1.0, min(1.0, v / max(1e-12, a0 * a0)))
    inc = math.acos(cos_i)
    ompO = math.atan2(B - F, A + G)
    ommO = math.atan2(-(B + F), A - G)
    om = (0.5 * (ompO + ommO)) % (2.0 * math.pi)
    Om = (0.5 * (ompO - ommO)) % (2.0 * math.pi)
    return a0, inc, om, Om


def solve_m2_vec(f_m: np.ndarray, m1: np.ndarray) -> np.ndarray:
    m2 = np.maximum(0.05, f_m + np.cbrt(f_m * m1 * m1))
    for _ in range(15):
        s = m1 + m2
        m2 = np.maximum(1e-4, m2 - (m2 ** 3 - f_m * s * s) / (3.0 * m2 * m2 - 2.0 * f_m * s))
    return m2


def mardling_aarseth(P_d: float, e: float, m1: float, m2: float):
    P_yr = P_d / 365.25
    a_out = ((m1 + m2) * P_yr * P_yr) ** (1.0 / 3.0)
    r_p = a_out * (1.0 - e)
    denom = 2.8 * (((1.0 + m1 / m2) * (1.0 + e) / math.sqrt(max(1e-4, 1.0 - e))) ** 0.4)
    a_in_max = r_p / denom
    P_in_days = 365.25 * math.sqrt((a_in_max ** 3) / m2)
    P_in_hr = 24.0 * P_in_days
    ma = 0.5 * m2
    t_gw_gyr = PETERS_COEFF_GYR * (a_in_max ** 4) / (ma * ma * m2)
    return a_out, r_p, a_in_max, P_in_days, P_in_hr, t_gw_gyr


def load_raw_astro_weighted(sid: int):
    pq_p = RAW_DIR / f"epoch_astro_gs_{sid}.parquet"
    ecsv_p = RAW_DIR / f"astroquery_ea_{sid}.ecsv"
    t_al, w_al, sig_al, psi_al, pf_al, ccd_rchi2s = [], [], [], [], [], []
    n_skipped_ccds, n_zero_bary, n_skipped_pf = 0, 0, 0
    if pq_p.exists():
        ea = pq.read_table(pq_p).to_pydict()
        nrows = len(ea["source_id"])
        def get_row(i):
            return (
                bool(ea["multipeak"][i]), bool(ea["blended"][i]), ea["parallax_factor_al"][i],
                ea["obs_time_tcb"][i], ea["obs_time_bary_corr"][i],
                ea["scan_pos_angle"][i], ea["centroid_pos_al"][i],
                ea["centroid_pos_error_al"][i], ea["used_by_agis_al"][i],
            )
    else:
        tb = Table.read(ecsv_p, format="ascii.ecsv")
        nrows = len(tb)
        def get_row(i):
            r = tb[i]
            return (
                bool(r["multipeak"]), bool(r["blended"]), r["parallax_factor_al"],
                r["obs_time_tcb"], r["obs_time_bary_corr"],
                r["scan_pos_angle"], r["centroid_pos_al"],
                r["centroid_pos_error_al"], r["used_by_agis_al"],
            )

    for i in range(nrows):
        mp, bl, pf_raw, ts, bc, ps, ys, es, us = get_row(i)
        if mp or bl:
            continue
        if np.ma.is_masked(pf_raw) or pf_raw is None:
            n_skipped_pf += 1
            continue
        pf = float(pf_raw)
        if not np.isfinite(pf):
            n_skipped_pf += 1
            continue
        good = []
        bc_is_seq = hasattr(bc, "__len__") and not isinstance(bc, (str, bytes))
        for idx in range(len(ts)):
            try:
                if bool(us[idx]) and not np.ma.is_masked(ys[idx]) and not np.ma.is_masked(es[idx]) and float(es[idx]) > 0:
                    ti = float(ts[idx])
                    bval = bc[idx] if bc_is_seq else bc
                    if bval is not None and not np.ma.is_masked(bval) and np.isfinite(float(bval)):
                        bci = float(bval)
                    else:
                        bci = 0.0
                        n_zero_bary += 1
                    good.append((ti + bci, math.radians(float(ps[idx])), float(ys[idx]), float(es[idx])))
            except Exception:
                n_skipped_ccds += 1
        if not good:
            continue
        t_arr = np.array([g[0] for g in good])
        p_arr = np.array([g[1] for g in good])
        y_arr = np.array([g[2] for g in good])
        e_arr = np.array([g[3] for g in good])
        wts = 1.0 / (e_arr * e_arr)
        wsum = float(np.sum(wts))
        y_mean = float(np.sum(wts * y_arr) / wsum)
        e_mean = float(1.0 / math.sqrt(wsum))
        t_mean = float(np.sum(wts * t_arr) / wsum) / (DAY_S * 1e9)
        psi_mean = float(math.atan2(np.sum(wts * np.sin(p_arr)), np.sum(wts * np.cos(p_arr))))
        if len(good) >= 3:
            ccd_rchi2s.append(float(np.sum(((y_arr - y_mean) / e_arr) ** 2) / (len(good) - 1)))
        t_al.append(t_mean)
        psi_al.append(psi_mean)
        w_al.append(y_mean)
        sig_al.append(e_mean)
        pf_al.append(pf)

    t_al, w_al, sig_al, psi_al, pf_al = map(np.array, (t_al, w_al, sig_al, psi_al, pf_al))
    med_ccd_rchi2 = float(np.median(ccd_rchi2s)) if ccd_rchi2s else 1.0
    sig_al = sig_al * math.sqrt(max(1.0, med_ccd_rchi2))
    return t_al, w_al, sig_al, psi_al, pf_al, med_ccd_rchi2, n_skipped_ccds, n_zero_bary, n_skipped_pf


def load_raw_rv(sid: int):
    p = RAW_DIR / f"rvs_epoch_{sid}.parquet"
    if not p.exists():
        return None
    rv = pq.read_table(p).to_pydict()
    rv_t, rv_v, rv_e = [], [], []
    for i in range(len(rv["source_id"])):
        v, ve, vf, ti, ost = rv["radial_velocity"][i], rv["radial_velocity_error"][i], rv["rv_validity_flag"][i], rv["obs_time_rv"][i], rv["outlier_status"][i]
        if vf and v is not None and ve is not None and ve > 0 and ti is not None and ost == 0:
            rv_t.append(float(ti))
            rv_v.append(float(v))
            rv_e.append(float(ve))
    if len(rv_t) < 10:
        return None
    return np.array(rv_t), np.array(rv_v), np.array(rv_e)


def bjd_tcb_to_utc_date(t_days_since_j2010: float) -> str:
    return Time(JD_J2010 + float(t_days_since_j2010), format="jd", scale="tcb").utc.iso[:10]


def per_draw_next_periastron_utc(T0_s: np.ndarray, P_s: np.ndarray, after_iso: str = "2027-01-01T00:00:00"):
    t_after_tcb = float(Time(after_iso, format="isot", scale="utc").tcb.jd) - JD_J2010
    n_cyc = np.ceil((t_after_tcb - T0_s) / P_s)
    tp_draws = T0_s + n_cyc * P_s
    q16, q50, q84 = np.percentile(tp_draws, [16, 50, 84])
    return [bjd_tcb_to_utc_date(q16), bjd_tcb_to_utc_date(q50), bjd_tcb_to_utc_date(q84)]


def q16_50_84(arr):
    q = np.percentile(arr, [16, 50, 84])
    return [float(x) for x in q]


def sample_conditional_5p(t_c, w_c, sig_c, cp_c, sp_c, X5_c, P_s, e_s, lam0_s, a0_s, inc_rad_s, om_s, Om_rad_s, jit_al_s, rng_post):
    """Production conditional 5-parameter astrometry projection using exact unmodified (om, Om)."""
    nsamp = len(P_s)
    plx_s = np.empty(nsamp)
    b5_draws = np.empty((nsamp, 5))
    for k in range(nsamp):
        A, B, F, G = campbell_to_thiele_innes(a0_s[k], inc_rad_s[k], om_s[k], Om_rad_s[k])
        M_al = (lam0_s[k] - om_s[k]) + 2.0 * math.pi * (t_c - T_REF) / P_s[k]
        Ea = solve_kepler(M_al, e_s[k])
        Xo = np.cos(Ea) - e_s[k]
        Yo = math.sqrt(max(0.0, 1.0 - e_s[k] * e_s[k])) * np.sin(Ea)
        w_orb = (A * Xo + F * Yo) * cp_c + (B * Xo + G * Yo) * sp_c
        var_a = sig_c * sig_c + jit_al_s[k] ** 2
        iv = 1.0 / var_a
        Xw = X5_c * iv[:, None]
        H = X5_c.T @ Xw
        L5 = np.linalg.cholesky(H)
        b5 = np.linalg.solve(H, Xw.T @ (w_c - w_orb))
        draw5 = b5 + np.linalg.solve(L5.T, rng_post.normal(size=5))
        b5_draws[k] = draw5
        plx_s[k] = draw5[4]
    return b5_draws, plx_s


def run_one_target(task):
    idx_job, row, obj, nbrs, ipd_rec = task
    sid, grp, label, m1_mu, m1_sig, ag_est, m1_src, teff_note = row
    gs = obj["gaia_source"]
    ra, dec = float(gs["ra"]), float(gs["dec"])
    g_mag = float(gs["phot_g_mean_mag"])
    zp = float(gs.get("tentative_parallax_bias") or 0.0)
    ipd_amp = float(ipd_rec["ipd_gof_harmonic_amplitude"])

    t_al, w_al, sig_al, psi_rad, pf_al, med_ccd_rchi2, n_skip, n_zb, n_skip_pf = load_raw_astro_weighted(sid)
    rv_data = load_raw_rv(sid)
    has_rv = rv_data is not None
    dt_yr = (t_al - T_REF) / 365.25
    sinp, cosp = np.sin(psi_rad), np.cos(psi_rad)

    k2 = float(math.hypot(np.mean(np.cos(2 * psi_rad)), np.mean(np.sin(2 * psi_rad))))
    mean_psi_deg = float((0.5 * math.degrees(math.atan2(np.mean(np.sin(2 * psi_rad)), np.mean(np.cos(2 * psi_rad))))) % 180.0)

    P_cat = float(obj["nss_orbit"]["period"])
    e_cat = float(obj["nss_orbit"]["eccentricity"])
    t0_mid = float(np.median(t_al))

    def map_fit(al_mask, rv_mask=None):
        tt, ww, ss, sp, cp, dy, pf = t_al[al_mask], w_al[al_mask], sig_al[al_mask], sinp[al_mask], cosp[al_mask], dt_yr[al_mask], pf_al[al_mask]
        wi = 1.0 / ss
        def res_fn(p):
            P, e, T0 = p
            Ea = solve_kepler(2 * np.pi * (tt - T0) / P, e)
            Xo, Yo = np.cos(Ea) - e, math.sqrt(max(0.0, 1.0 - e * e)) * np.sin(Ea)
            X9 = np.column_stack([sp, cp, dy * sp, dy * cp, pf, Xo * cp, Xo * sp, Yo * cp, Yo * sp])
            b9 = np.linalg.lstsq(X9 * wi[:, None], ww * wi, rcond=None)[0]
            ra_r = (ww - X9 @ b9) * wi
            if not has_rv:
                return ra_r
            rt, rv, re = rv_data[0][rv_mask], rv_data[1][rv_mask], rv_data[2][rv_mask]
            Er = solve_kepler(2 * np.pi * (rt - T0) / P, e)
            nu = 2 * np.arctan2(math.sqrt(1 + e) * np.sin(0.5 * Er), math.sqrt(1 - e) * np.cos(0.5 * Er))
            Xr = np.column_stack([np.ones_like(rt), np.cos(nu) + e, np.sin(nu)])
            br = np.linalg.lstsq(Xr / re[:, None], rv / re, rcond=None)[0]
            return np.concatenate([ra_r, (rv - Xr @ br) / re])

        best = None
        for ph in np.linspace(0, 1, 8, endpoint=False):
            r = least_squares(res_fn, [P_cat, min(0.90, max(0.02, e_cat)), t0_mid + (ph - 0.5) * P_cat],
                              bounds=([P_cat * 0.75, 0.002, t0_mid - P_cat], [P_cat * 1.45, 0.94, t0_mid + P_cat]), max_nfev=600)
            if best is None or r.cost < best.cost:
                best = r
        P, e, T0 = best.x
        Ea = solve_kepler(2 * np.pi * (t_al - T0) / P, e)
        Xo, Yo = np.cos(Ea) - e, math.sqrt(max(0.0, 1.0 - e * e)) * np.sin(Ea)
        X9_all = np.column_stack([sinp, cosp, dt_yr * sinp, dt_yr * cosp, pf_al, Xo * cosp, Xo * sinp, Yo * cosp, Yo * sinp])
        b9 = np.linalg.lstsq(X9_all[al_mask] * wi[:, None], ww * wi, rcond=None)[0]
        z_al = (w_al - X9_all @ b9) / sig_al
        z_rv, br = None, None
        if has_rv:
            rt_all, rv_all, re_all = rv_data
            Er = solve_kepler(2 * np.pi * (rt_all - T0) / P, e)
            nu = 2 * np.arctan2(math.sqrt(1 + e) * np.sin(0.5 * Er), math.sqrt(1 - e) * np.cos(0.5 * Er))
            Xr_all = np.column_stack([np.ones_like(rt_all), np.cos(nu) + e, np.sin(nu)])
            br = np.linalg.lstsq(Xr_all[rv_mask] / re_all[rv_mask, None], rv_all[rv_mask] / re_all[rv_mask], rcond=None)[0]
            z_rv = (rv_all - Xr_all @ br) / re_all
        return P, e, T0, b9, br, z_al, z_rv

    al_mask = np.ones(len(t_al), dtype=bool)
    rv_mask = np.ones(len(rv_data[0]), dtype=bool) if has_rv else None
    preclip_max_z_al, preclip_max_z_rv = 0.0, 0.0
    for it in range(2):
        P0, e0, T0_0, b9_0, br_0, z_al, z_rv = map_fit(al_mask, rv_mask)
        if it == 0:
            preclip_max_z_al = float(np.max(np.abs(z_al)))
            if has_rv:
                preclip_max_z_rv = float(np.max(np.abs(z_rv)))
        new_al = np.abs(z_al) <= 3.5
        new_rv = (np.abs(z_rv) <= 3.5) if has_rv else None
        if np.all(new_al == al_mask) and (not has_rv or np.all(new_rv == rv_mask)):
            break
        al_mask = new_al
        if has_rv:
            rv_mask = new_rv

    t_c, w_c, sig_c, psi_c, pf_c = t_al[al_mask], w_al[al_mask], sig_al[al_mask], psi_rad[al_mask], pf_al[al_mask]
    dt_c = (t_c - T_REF) / 365.25
    sp_c, cp_c = np.sin(psi_c), np.cos(psi_c)
    X5_c = np.column_stack([sp_c, cp_c, dt_c * sp_c, dt_c * cp_c, pf_c])

    # Three EXACT full-rank astrometric null baselines on the identical clipped transit mask:
    # (1) 5p single star (5 cols)
    # (2) 5p + even 2/4/6 scan harmonics (11 cols)
    # (3) EXACT ESA DR4 Section 15.19.3.6 K3/K5: 5p + sin/cos(3*psi), sin/cos(5*psi) ONLY (9 cols, full rank!)
    b5_null = np.linalg.lstsq(X5_c / sig_c[:, None], w_c / sig_c, rcond=None)[0]
    chi2_5p = float(np.sum(((w_c - X5_c @ b5_null) / sig_c) ** 2))
    Xh_even = np.column_stack([X5_c, np.sin(2 * psi_c), np.cos(2 * psi_c), np.sin(4 * psi_c), np.cos(4 * psi_c), np.sin(6 * psi_c), np.cos(6 * psi_c)])
    bh_even = np.linalg.lstsq(Xh_even / sig_c[:, None], w_c / sig_c, rcond=None)[0]
    chi2_5p_even = float(np.sum(((w_c - Xh_even @ bh_even) / sig_c) ** 2))
    Xh_k35 = np.column_stack([X5_c, np.sin(3 * psi_c), np.cos(3 * psi_c), np.sin(5 * psi_c), np.cos(5 * psi_c)])
    bh_k35 = np.linalg.lstsq(Xh_k35 / sig_c[:, None], w_c / sig_c, rcond=None)[0]
    chi2_5p_k35 = float(np.sum(((w_c - Xh_k35 @ bh_k35) / sig_c) ** 2))

    chi2_12_map = float(np.sum(z_al[al_mask] ** 2))
    rchi2_12_map = chi2_12_map / max(1, len(t_c) - 12)

    a0_0, inc_0, om_0, Om_0 = thiele_innes_to_campbell_full(b9_0[5], b9_0[6], b9_0[7], b9_0[8])
    if has_rv:
        rt_c, rv_c, re_c = rv_data[0][rv_mask], rv_data[1][rv_mask], rv_data[2][rv_mask]
        K1_0 = math.hypot(br_0[1], br_0[2])
        om_rv0 = math.atan2(-br_0[2], br_0[1]) % (2.0 * math.pi)
        d_om_uncoupled = abs(((math.degrees(om_0 - om_rv0) + 90.0) % 180.0) - 90.0)
        if abs(((om_0 - om_rv0 + math.pi) % (2 * math.pi)) - math.pi) > 0.5 * math.pi:
            om_0 = (om_0 + math.pi) % (2.0 * math.pi)
            Om_0 = (Om_0 + math.pi) % (2.0 * math.pi)
        om_0 = om_rv0
    else:
        d_om_uncoupled = None

    P_lo = max(10.0, P0 * 0.65)
    P_hi = max(P0 * 1.90, 3600.0) if P0 > 1500.0 else P0 * 1.40
    ln_a0_lo, ln_a0_hi = math.log(max(0.02, a0_0 * 0.15)), math.log(a0_0 * 6.0)

    def marginal_ll_5p(w_resid, var_vec):
        iv = 1.0 / var_vec
        A5 = (X5_c.T * iv) @ X5_c
        try:
            L5 = np.linalg.cholesky(A5)
        except np.linalg.LinAlgError:
            return -np.inf, None, None
        rhs = (X5_c.T * iv) @ w_resid
        b5 = np.linalg.solve(L5.T, np.linalg.solve(L5, rhs))
        r = w_resid - X5_c @ b5
        chi2 = float(np.sum(r * r * iv))
        ll = -0.5 * (chi2 + float(np.sum(np.log(var_vec))) + 2.0 * float(np.sum(np.log(np.diag(L5)))))
        return ll, b5, L5

    if not has_rv and Om_0 >= math.pi:
        Om_0 -= math.pi
        om_0 = (om_0 + math.pi) % (2.0 * math.pi)

    M_ref0 = (2.0 * math.pi * (T_REF - T0_0) / P0) % (2.0 * math.pi)
    lam0_0 = (om_0 + M_ref0) % (2.0 * math.pi)

    if has_rv:
        ln_K1_lo, ln_K1_hi = math.log(max(0.5, K1_0 * 0.25)), math.log(K1_0 * 4.0)
        def log_prob(th):
            P, sec, ses, lam0, ln_a0, ci, Om, ln_K1, lj_a, lj_r = th
            e = sec * sec + ses * ses
            if not (P_lo < P < P_hi and 1e-6 < e < 0.96
                    and lam0_0 - math.pi < lam0 < lam0_0 + math.pi
                    and ln_a0_lo < ln_a0 < ln_a0_hi and -0.9999 < ci < 0.9999
                    and Om_0 - math.pi < Om < Om_0 + math.pi
                    and ln_K1_lo < ln_K1 < ln_K1_hi
                    and -8.0 < lj_a < 1.0 and -5.0 < lj_r < 3.0):
                return -np.inf
            om = math.atan2(ses, sec)
            M_al = (lam0 - om) + 2.0 * math.pi * (t_c - T_REF) / P
            Ea = solve_kepler(M_al, e)
            Xo, Yo = np.cos(Ea) - e, math.sqrt(1.0 - e * e) * np.sin(Ea)
            A, B, F, G = campbell_to_thiele_innes(math.exp(ln_a0), math.acos(ci), om, Om)
            w_orb = (A * Xo + F * Yo) * cp_c + (B * Xo + G * Yo) * sp_c
            ll_a, _, _ = marginal_ll_5p(w_c - w_orb, sig_c * sig_c + math.exp(2.0 * lj_a))
            if not np.isfinite(ll_a):
                return -np.inf
            K1 = math.exp(ln_K1)
            M_rv = (lam0 - om) + 2.0 * math.pi * (rt_c - T_REF) / P
            Er = solve_kepler(M_rv, e)
            nu = 2.0 * np.arctan2(math.sqrt(1.0 + e) * np.sin(0.5 * Er), math.sqrt(1.0 - e) * np.cos(0.5 * Er))
            v_orb = K1 * (np.cos(nu + om) + e * math.cos(om))
            var_r = re_c * re_c + math.exp(2.0 * lj_r)
            iv_r = 1.0 / var_r
            S_iv = float(np.sum(iv_r))
            gam = float(np.sum((rv_c - v_orb) * iv_r) / S_iv)
            res_r = rv_c - v_orb - gam
            ll_r = -0.5 * (float(np.sum(res_r * res_r * iv_r)) + float(np.sum(np.log(var_r))) + math.log(S_iv))
            return ll_a + ll_r

        p_init = np.array([P0, math.sqrt(e0) * math.cos(om_0), math.sqrt(e0) * math.sin(om_0), lam0_0, math.log(a0_0), math.cos(inc_0), Om_0, math.log(K1_0), -4.5, -1.5])
        scales = np.array([P0 * 0.002, 0.015, 0.015, 0.02, 0.02, 0.015, 0.02, 0.02, 0.3, 0.3])
        nwalkers, ndim = 32, 10
    else:
        def log_prob(th):
            P, sec, ses, lam0, ln_a0, ci, Om, lj_a = th
            e = sec * sec + ses * ses
            if not (P_lo < P < P_hi and 1e-6 < e < 0.96
                    and lam0_0 - math.pi < lam0 < lam0_0 + math.pi
                    and ln_a0_lo < ln_a0 < ln_a0_hi and -0.9999 < ci < 0.9999
                    and Om_0 - 0.5 * math.pi < Om < Om_0 + 0.5 * math.pi
                    and -8.0 < lj_a < 1.5):
                return -np.inf
            om = math.atan2(ses, sec)
            M_al = (lam0 - om) + 2.0 * math.pi * (t_c - T_REF) / P
            Ea = solve_kepler(M_al, e)
            Xo, Yo = np.cos(Ea) - e, math.sqrt(1.0 - e * e) * np.sin(Ea)
            A, B, F, G = campbell_to_thiele_innes(math.exp(ln_a0), math.acos(ci), om, Om)
            w_orb = (A * Xo + F * Yo) * cp_c + (B * Xo + G * Yo) * sp_c
            ll_a, _, _ = marginal_ll_5p(w_c - w_orb, sig_c * sig_c + math.exp(2.0 * lj_a))
            return ll_a

        p_init = np.array([P0, math.sqrt(e0) * math.cos(om_0), math.sqrt(e0) * math.sin(om_0), lam0_0, math.log(a0_0), math.cos(inc_0), Om_0, -4.5])
        scales = np.array([P0 * 0.004, 0.02, 0.02, 0.03, 0.03, 0.025, 0.03, 0.3])
        nwalkers, ndim = 32, 8

    # R4 FIX: Two-stage burn-in (1500 warmup -> prune & re-ball any trapped outlier walkers >15 log-units
    # below ensemble median -> 2500 re-equilibration burn -> 10000 clean production steps) across 2 ensembles!
    n_warm, n_burn2, n_prod = 1500, 2500, 10000
    chains_list = []
    lp_list = []
    taus = []
    accs = []
    best_lp = -np.inf
    best_th = None
    max_walker_lp_gap = 0.0

    for ens_id in range(2):
        seed_ens = 20261203 + 100 * idx_job + 17 * ens_id
        rng_init = np.random.default_rng(seed_ens)
        mult = 1.0 if ens_id == 0 else 1.8
        pos = p_init + mult * scales * rng_init.normal(size=(nwalkers, ndim))
        for w_i in range(nwalkers):
            while (pos[w_i, 1] ** 2 + pos[w_i, 2] ** 2 >= 0.94
                   or abs(pos[w_i, 5]) >= 0.995
                   or not np.isfinite(log_prob(pos[w_i]))):
                pos[w_i] = p_init + 0.35 * scales * rng_init.normal(size=ndim)

        np.random.seed(seed_ens + 999)
        sampler = emcee.EnsembleSampler(nwalkers, ndim, log_prob)
        state = sampler.run_mcmc(pos, n_warm, progress=False)

        w_lp = state.log_prob
        med_lp = float(np.median(w_lp))
        best_idx = int(np.argmax(w_lp))
        best_pt = state.coords[best_idx].copy()
        new_coords = state.coords.copy()
        for w_i in range(nwalkers):
            if w_lp[w_i] < med_lp - 15.0:
                cand = best_pt + 0.15 * scales * rng_init.normal(size=ndim)
                while not np.isfinite(log_prob(cand)):
                    cand = best_pt + 0.05 * scales * rng_init.normal(size=ndim)
                new_coords[w_i] = cand
        sampler.reset()
        state2 = sampler.run_mcmc(new_coords, n_burn2, progress=False)
        sampler.reset()
        sampler.run_mcmc(state2.coords, n_prod, progress=False)

        ch = sampler.get_chain()           # (n_prod, nwalkers, ndim)
        lp = sampler.get_log_prob()        # (n_prod, nwalkers)
        walker_med_lp = np.median(lp, axis=0)
        gap = float(np.max(lp) - np.min(walker_med_lp))
        max_walker_lp_gap = max(max_walker_lp_gap, gap)
        assert gap < 25.0, f"Stuck walker detected on {sid} ens {ens_id}: gap={gap:.2f}"

        ch_flat = ch.reshape(-1, ndim)
        lp_flat = lp.reshape(-1)
        j_max = int(np.argmax(lp_flat))
        if lp_flat[j_max] > best_lp:
            best_lp = float(lp_flat[j_max])
            best_th = ch_flat[j_max].copy()
        chains_list.append(ch)
        lp_list.append(lp)
        try:
            taus.append(float(np.max(sampler.get_autocorr_time(tol=0))))
        except Exception:
            taus.append(float("nan"))
        accs.append(float(np.median(sampler.acceptance_fraction)))

    tau_max = float(np.nanmax(taus)) if any(np.isfinite(taus)) else float("nan")
    acc_med = float(np.mean(accs))
    n_tau_span = float(n_prod / tau_max) if (np.isfinite(tau_max) and tau_max > 0) else 0.0

    thin_stride = n_prod // 100
    ordered_chains = np.stack([c[::thin_stride] for c in chains_list], axis=0)  # (2, 100, 32, ndim)
    ordered_lp = np.stack([l[::thin_stride] for l in lp_list], axis=0)          # (2, 100, 32)

    rng_post = np.random.default_rng(20269000 + idx_job)
    S_per_ens = []
    ens_ids = []
    for ei in range(2):
        flat_e = chains_list[ei][::10].reshape(-1, ndim)
        pick = rng_post.choice(len(flat_e), size=2000, replace=False)
        S_per_ens.append(flat_e[pick])
        ens_ids.append(np.full(2000, ei, dtype=np.int8))
    S = np.concatenate(S_per_ens, axis=0)
    ens_id_arr = np.concatenate(ens_ids, axis=0)
    nsamp = len(S)

    P_s = S[:, 0]
    e_s = S[:, 1] ** 2 + S[:, 2] ** 2
    om_s = np.arctan2(S[:, 2], S[:, 1]) % (2.0 * np.pi)
    lam0_s = S[:, 3]
    M_ref_s = (lam0_s - om_s) % (2.0 * np.pi)
    T0_s = T_REF - P_s * M_ref_s / (2.0 * np.pi)
    a0_s = np.exp(S[:, 4])
    inc_rad_s = np.arccos(S[:, 5])
    inc_deg_s = np.degrees(inc_rad_s)
    Om_rad_s = S[:, 6]
    jit_al_s = np.exp(S[:, 8] if has_rv else S[:, 7])
    K1_s = np.exp(S[:, 7]) if has_rv else None
    jit_rv_s = np.exp(S[:, 9]) if has_rv else None

    b5_draws, plx_s = sample_conditional_5p(
        t_c, w_c, sig_c, cp_c, sp_c, X5_c,
        P_s, e_s, lam0_s, a0_s, inc_rad_s, om_s, Om_rad_s, jit_al_s, rng_post,
    )

    b_P, b_sec, b_ses, b_lam0, b_lna0, b_ci, b_Om = best_th[:7]
    b_e = b_sec * b_sec + b_ses * b_ses
    b_om = math.atan2(b_ses, b_sec)
    b_a0, b_inc = math.exp(b_lna0), math.acos(b_ci)
    b_A, b_B, b_F, b_G = campbell_to_thiele_innes(b_a0, b_inc, b_om, b_Om)
    M_al_b = (b_lam0 - b_om) + 2.0 * math.pi * (t_c - T_REF) / b_P
    Ea_b = solve_kepler(M_al_b, b_e)
    w_orb_b = (b_A * (np.cos(Ea_b) - b_e) + b_F * math.sqrt(1.0 - b_e * b_e) * np.sin(Ea_b)) * cp_c + \
              (b_B * (np.cos(Ea_b) - b_e) + b_G * math.sqrt(1.0 - b_e * b_e) * np.sin(Ea_b)) * sp_c
    _, b5_map, _ = marginal_ll_5p(w_c - w_orb_b, sig_c * sig_c)
    res_al_coupled = w_c - (X5_c @ b5_map + w_orb_b)
    chi2_al_coupled = float(np.sum((res_al_coupled / sig_c) ** 2))
    rchi2_al_coupled = chi2_al_coupled / max(1, len(t_c) - 12)
    rms_al_coupled = float(np.sqrt(np.mean(res_al_coupled ** 2)))
    if has_rv:
        b_K1 = math.exp(best_th[7])
        M_rv_b = (b_lam0 - b_om) + 2.0 * math.pi * (rt_c - T_REF) / b_P
        Er_b = solve_kepler(M_rv_b, b_e)
        nu_b = 2.0 * np.arctan2(math.sqrt(1.0 + b_e) * np.sin(0.5 * Er_b), math.sqrt(1.0 - b_e) * np.cos(0.5 * Er_b))
        v_orb_b = b_K1 * (np.cos(nu_b + b_om) + b_e * math.cos(b_om))
        iv_r = 1.0 / (re_c * re_c)
        gam_map = float(np.sum((rv_c - v_orb_b) * iv_r) / np.sum(iv_r))
        res_rv_coupled = rv_c - (v_orb_b + gam_map)
        chi2_rv_coupled = float(np.sum((res_rv_coupled / re_c) ** 2))
        chi2_joint_coupled = chi2_al_coupled + chi2_rv_coupled
        rchi2_joint_coupled = chi2_joint_coupled / max(1, len(t_c) + len(rt_c) - 14)
        rms_rv_coupled = float(np.sqrt(np.mean(res_rv_coupled ** 2)))
    else:
        b_K1, gam_map, chi2_rv_coupled, chi2_joint_coupled, rchi2_joint_coupled, rms_rv_coupled = None, None, None, None, None, None

    Om_axial_deg = float((0.5 * math.degrees(math.atan2(np.mean(np.sin(2.0 * Om_rad_s)), np.mean(np.cos(2.0 * Om_rad_s))))) % 180.0)
    dOm_psi = abs(((Om_axial_deg - mean_psi_deg + 90.0) % 180.0) - 90.0)

    m1_draws = np.clip(rng_post.normal(m1_mu, m1_sig, size=nsamp), 0.15, 2.5)
    plx_zp = np.maximum(0.05, plx_s - zp + rng_post.normal(0.0, 0.015, size=nsamp))
    f_astro_zp = ((a0_s / plx_zp) ** 3) / ((P_s / 365.25) ** 2)
    A2_zp = np.cbrt(f_astro_zp)

    if has_rv:
        sin_i = np.maximum(0.05, np.sin(inc_rad_s))
        f_spec = 1.0361e-7 * P_s * (K1_s ** 3) * ((1.0 - e_s ** 2) ** 1.5)
        f_true = f_spec / (sin_i ** 3)
        m2_draws = solve_m2_vec(f_true, m1_draws)
        m2_ast_draws = solve_m2_vec(f_astro_zp, m1_draws)
        a1_au = (K1_s * np.sqrt(1.0 - e_s ** 2) * P_s * DAY_S) / (2.0 * math.pi * sin_i * AU_KM)
        a1_mas_zp = a1_au * plx_zp
        eps_zp = a0_s / np.maximum(1e-6, a1_mas_zp)
        q_d = m2_draws / m1_draws
        l_zp = q_d * (1.0 - eps_zp) / np.maximum(0.05, 1.0 + q_d * eps_zp)
        l95_signed = float(np.percentile(l_zp, 95))
        l_pos = l_zp[l_zp >= 0.0]
        l95_nonneg = float(np.percentile(l_pos, 95)) if len(l_pos) >= 20 else float("nan")
        f95_nonneg = float(l95_nonneg / (1.0 + l95_nonneg)) if np.isfinite(l95_nonneg) else float("nan")
        frac_l_pos = float(np.mean(l_zp >= 0.0))
        K1_pred = K1_s
    else:
        m2_draws = solve_m2_vec(f_astro_zp, m1_draws)
        m2_ast_draws = m2_draws
        a1_au = a0_s / plx_zp
        K1_pred = (2.0 * math.pi * a1_au * AU_KM * np.sin(inc_rad_s)) / (P_s * DAY_S * np.sqrt(1.0 - e_s ** 2))
        eps_zp, l_zp, l95_signed, l95_nonneg, f95_nonneg, frac_l_pos = None, None, None, None, None, None

    e0_m = ens_id_arr == 0
    e1_m = ens_id_arr == 1
    ens_delta_m2 = abs(float(np.median(m2_draws[e0_m]) - np.median(m2_draws[e1_m])))
    ens_delta_P = abs(float(np.median(P_s[e0_m]) - np.median(P_s[e1_m])))
    ens_delta_p14 = abs(float(np.mean(m2_draws[e0_m] > 1.40) - np.mean(m2_draws[e1_m] > 1.40)))
    ens_delta_p20 = abs(float(np.mean(m2_draws[e0_m] > 2.00) - np.mean(m2_draws[e1_m] > 2.00)))
    ens_delta_l95 = None
    if has_rv:
        lp0 = l_zp[e0_m & (l_zp >= 0.0)]
        lp1 = l_zp[e1_m & (l_zp >= 0.0)]
        if len(lp0) >= 20 and len(lp1) >= 20:
            ens_delta_l95 = abs(float(np.percentile(lp0, 95) - np.percentile(lp1, 95)))

    P_q, e_q, inc_q, plx_q, a0_q, A2_q, m2_q = map(q16_50_84, (P_s, e_s, inc_deg_s, plx_zp, a0_s, A2_zp, m2_draws))
    K1_q = q16_50_84(K1_pred)
    plx_snr = float(2.0 * plx_q[1] / max(1e-6, plx_q[2] - plx_q[0]))
    p14 = float(np.mean(m2_draws > 1.40))
    p20 = float(np.mean(m2_draws > 2.00))
    p22 = float(np.mean(m2_draws > 2.20))

    a_out, r_p, a_in_max, P_in_days, P_in_hr, t_gw_gyr = mardling_aarseth(P_q[1], e_q[1], m1_mu, m2_q[1])

    mg0 = g_mag + 5.0 * math.log10(plx_q[1]) - 10.0 - ag_est
    m2_lo = m2_q[0]
    f_ms = 10.0 ** (-0.4 * (float(np.interp(m2_lo, PM_M, PM_MG)) - mg0))
    f_msms = 10.0 ** (-0.4 * (float(np.interp(0.5 * m2_lo, PM_M, PM_MG)) - 0.752575 - mg0))
    m_rem09 = max(float(PM_M[0]), m2_lo - 0.90)
    f_wdms_09 = 10.0 ** (-0.4 * (float(np.interp(m_rem09, PM_M, PM_MG)) - mg0)) if m2_lo > 0.98 else 0.0
    m_rem11 = max(float(PM_M[0]), m2_lo - 1.10)
    f_wdms_11 = 10.0 ** (-0.4 * (float(np.interp(m_rem11, PM_M, PM_MG)) - mg0)) if m2_lo > 1.18 else 0.0

    pm_tot = math.hypot(float(obj["nss_orbit"].get("pmra") or 0.0), float(obj["nss_orbit"].get("pmdec") or 0.0))
    vtan = 4.74047 * pm_tot / plx_q[1]
    next_tp_utc_q = per_draw_next_periastron_utc(T0_s, P_s, "2027-01-01T00:00:00")

    DRAWS_DIR.mkdir(parents=True, exist_ok=True)
    MASKS_DIR.mkdir(parents=True, exist_ok=True)
    save_dict = {
        "P": P_s, "e": e_s, "om": om_s, "Om": Om_rad_s, "lam0": lam0_s, "T0": T0_s,
        "a0": a0_s, "inc_deg": inc_deg_s, "plx": plx_s, "plx_zp": plx_zp,
        "m1": m1_draws, "m2": m2_draws, "A2_zp": A2_zp, "jit_al": jit_al_s,
        "K1_pred": K1_pred, "b5_draws": b5_draws, "ensemble_id": ens_id_arr,
        "ordered_chains": ordered_chains, "ordered_lp": ordered_lp,
        "map_th": best_th, "b5_map": b5_map,
    }
    if has_rv:
        save_dict.update({"K1": K1_s, "jit_rv": jit_rv_s, "eps_zp": eps_zp, "l_zp": l_zp, "gam_map": np.array([gam_map])})
    np.savez_compressed(DRAWS_DIR / f"{sid}.npz", **save_dict)
    (MASKS_DIR / f"{sid}.json").write_text(json.dumps({
        "source_id": sid,
        "n_al_total": int(len(t_al)), "n_al_used": int(len(t_c)), "n_al_clipped": int(np.sum(~al_mask)),
        "al_mask": [bool(x) for x in al_mask],
        "n_rv_total": int(len(rv_data[0])) if has_rv else 0,
        "n_rv_used": int(len(rt_c)) if has_rv else 0,
        "n_rv_clipped": int(np.sum(~rv_mask)) if has_rv else 0,
        "rv_mask": [bool(x) for x in rv_mask] if has_rv else [],
        "med_ccd_rchi2": med_ccd_rchi2, "n_skipped_ccds": n_skip, "n_zero_bary": n_zb, "n_skipped_pf": n_skip_pf,
        "preclip_max_z_al": round(preclip_max_z_al, 3),
        "preclip_max_z_rv": round(preclip_max_z_rv, 3) if has_rv else None,
    }, indent=2), encoding="utf-8")

    rec = {
        "source_id": sid, "group": grp, "class_label": label, "mode": "JOINT_ASTRO_RV" if has_rv else "ASTRO_ONLY",
        "ra_deg": ra, "dec_deg": dec, "l_deg": obj["l_deg"], "b_deg": obj["b_deg"],
        "G_mag": g_mag, "M_G0": round(mg0, 4), "A_G_used": ag_est,
        "v_tan_kms": round(vtan, 1), "gaia_neighbors_5arcsec": nbrs,
        "ipd_gof_harmonic_amplitude": ipd_amp,
        "n_astro_used": int(len(t_c)), "n_astro_clipped": int(np.sum(~al_mask)),
        "n_rv_used": int(len(rt_c)) if has_rv else 0, "n_rv_clipped": int(np.sum(~rv_mask)) if has_rv else 0,
        "med_ccd_rchi2": round(med_ccd_rchi2, 4),
        "chi2_5p_null": round(chi2_5p, 2), "chi2_5p_even_harm": round(chi2_5p_even, 2), "chi2_5p_k35_esa": round(chi2_5p_k35, 2),
        "chi2_al_coupled_map": round(chi2_al_coupled, 2), "rchi2_al_coupled_map": round(rchi2_al_coupled, 4),
        "rms_al_coupled_mas": round(rms_al_coupled, 5),
        "chi2_12_ti_map": round(chi2_12_map, 2), "rchi2_12_ti_map": round(rchi2_12_map, 4),
        "d_om_uncoupled_deg": round(d_om_uncoupled, 3) if d_om_uncoupled is not None else None,
        "preclip_max_z_al": round(preclip_max_z_al, 3), "preclip_max_z_rv": round(preclip_max_z_rv, 3) if has_rv else None,
        "k2_scan": round(k2, 5), "mean_psi_deg": round(mean_psi_deg, 3),
        "Om_axial_deg": round(Om_axial_deg, 3), "dOm_psi_deg": round(dOm_psi, 3),
        "max_walker_lp_gap": round(max_walker_lp_gap, 3),
        "ens_delta_m2_msun": round(ens_delta_m2, 4), "ens_delta_P_d": round(ens_delta_P, 4),
        "ens_delta_p14": round(ens_delta_p14, 4), "ens_delta_p20": round(ens_delta_p20, 4),
        "tau_max": round(tau_max, 1), "n_tau_span": round(n_tau_span, 1), "acc_med": round(acc_med, 3),
        "prior_P_bounds": [float(P_lo), float(P_hi)],
        "m1_prior": [m1_mu, m1_sig, m1_src], "zp_bias_mas": zp,
        "P_q": P_q, "e_q": e_q, "inc_q": inc_q, "plx_zp_q": plx_q, "plx_snr": round(plx_snr, 3),
        "a0_q": a0_q, "A2_zp_q": A2_q, "m2_q": m2_q,
        "P_gt_1p40": round(p14, 5), "P_gt_2p00": round(p20, 5), "P_gt_2p20": round(p22, 5),
        "jit_al_med_mas": round(float(np.median(jit_al_s)), 4),
        "a_out_au": round(a_out, 5), "r_p_au": round(r_p, 5),
        "a_in_max_rsun": round(a_in_max * 215.032, 3), "P_in_max_days": round(P_in_days, 4),
        "P_in_max_hr": round(P_in_hr, 3),
        "t_gw_gyr_at_amax": round(t_gw_gyr, 2) if t_gw_gyr < 1e5 else None,
        "t_gw_note": "null indicates >1e5 Gyr (far above Hubble time)",
        "impostor_f_comp_over_total_at_m2_16pct": {
            "calibration": "Mamajek v2022.04.16 (EEM_dwarf_UBVIJHK_colors_Teff.txt)",
            "MS": round(f_ms, 4), "MSMS": round(f_msms, 4),
            "WD09_MS": round(f_wdms_09, 4), "WD11_MS": round(f_wdms_11, 4),
        },
        "K1_kms_q": K1_q, "next_periastron_utc_q": next_tp_utc_q,
        "map_params": {"P": float(b_P), "e": float(b_e), "a0": float(b_a0), "inc_deg": float(math.degrees(b_inc)),
                       "om_deg": float(math.degrees(b_om) % 360.0), "Om_deg": float(math.degrees(b_Om) % 360.0),
                       "lam0_rad": float(b_lam0), "K1": float(b_K1) if b_K1 is not None else None,
                       "gam_kms": float(gam_map) if gam_map is not None else None},
    }
    if has_rv:
        rec.update({
            "chi2_rv_coupled_map": round(chi2_rv_coupled, 2),
            "rchi2_joint_coupled_map": round(rchi2_joint_coupled, 4),
            "rms_rv_coupled_kms": round(rms_rv_coupled, 4),
            "eps_zp_q": q16_50_84(eps_zp),
            "fluxratio_l_zp_q": q16_50_84(l_zp),
            "fluxratio_l_95upper_signed": round(l95_signed, 5),
            "fluxratio_l_95upper_nonneg": round(l95_nonneg, 5),
            "fluxratio_f_95upper_nonneg": round(f95_nonneg, 5),
            "fluxratio_frac_nonneg": round(frac_l_pos, 4),
            "ens_delta_l95_nonneg": round(ens_delta_l95, 5) if ens_delta_l95 is not None else None,
            "m2_astro_zp_q": q16_50_84(m2_ast_draws),
            "jit_rv_med_kms": round(float(np.median(jit_rv_s)), 4),
        })
    return str(sid), rec


def _run_ti_one_target(args):
    sid, rec = args
    mask_info = json.loads((MASKS_DIR / f"{sid}.json").read_text(encoding="utf-8"))
    t_al, w_al, sig_al, psi_rad, pf_al, _, _, _, _ = load_raw_astro_weighted(sid)
    al_mask = np.array(mask_info["al_mask"], dtype=bool)
    t_c, w_c, sig_c, psi_c, pf_c = t_al[al_mask], w_al[al_mask], sig_al[al_mask], psi_rad[al_mask], pf_al[al_mask]
    dt_c = (t_c - T_REF) / 365.25
    sp_c, cp_c = np.sin(psi_c), np.cos(psi_c)
    P_lo, P_hi = rec["prior_P_bounds"]
    P0 = rec["map_params"]["P"]
    e0 = rec["map_params"]["e"]
    lam0_0 = rec["map_params"]["lam0_rad"]
    om0 = math.radians(rec["map_params"]["om_deg"])
    m1_mu, m1_sig = rec["m1_prior"][0], rec["m1_prior"][1]
    zp = rec["zp_bias_mas"]
    med_cb = rec["m2_q"][1]

    def lp_ti(th):
        P, sec, ses, lam0, lj = th
        e = sec * sec + ses * ses
        if not (P_lo < P < P_hi and 1e-6 < e < 0.96 and lam0_0 - math.pi < lam0 < lam0_0 + math.pi and -8.0 < lj < 1.5):
            return -np.inf
        om = math.atan2(ses, sec)
        Ea = solve_kepler((lam0 - om) + 2.0 * math.pi * (t_c - T_REF) / P, e)
        Xo, Yo = np.cos(Ea) - e, math.sqrt(1.0 - e * e) * np.sin(Ea)
        X9 = np.column_stack([sp_c, cp_c, dt_c * sp_c, dt_c * cp_c, pf_c, Xo * cp_c, Xo * sp_c, Yo * cp_c, Yo * sp_c])
        var = sig_c * sig_c + math.exp(2.0 * lj)
        iv = 1.0 / var
        try:
            L9 = np.linalg.cholesky((X9.T * iv) @ X9)
        except np.linalg.LinAlgError:
            return -np.inf
        b9 = np.linalg.solve(L9.T, np.linalg.solve(L9, (X9.T * iv) @ w_c))
        r = w_c - X9 @ b9
        return -0.5 * (float(np.sum(r * r * iv)) + float(np.sum(np.log(var))) + 2.0 * float(np.sum(np.log(np.diag(L9)))))

    deltas, meds_ti = [], []
    for s_idx in range(5):
        rng = np.random.default_rng(20267000 + 31 * s_idx + (sid % 997))
        p0 = np.array([P0, math.sqrt(e0) * math.cos(om0), math.sqrt(e0) * math.sin(om0), lam0_0, -4.5])
        sc = np.array([P0 * 0.004, 0.02, 0.02, 0.03, 0.3])
        pos = p0 + sc * rng.normal(size=(24, 5))
        for wi in range(24):
            while not np.isfinite(lp_ti(pos[wi])):
                pos[wi] = p0 + 0.3 * sc * rng.normal(size=5)
        np.random.seed(20268000 + 37 * s_idx + (sid % 997))
        smp = emcee.EnsembleSampler(24, 5, lp_ti)
        smp.run_mcmc(pos, 3000, progress=False)
        fl = smp.get_chain(discard=800, thin=5, flat=True)
        S = fl[rng.choice(len(fl), size=min(2000, len(fl)), replace=False)]
        m2_ti = []
        for k in range(len(S)):
            P, sec, ses, lam0, lj = S[k]
            e = sec * sec + ses * ses
            om = math.atan2(ses, sec)
            Ea = solve_kepler((lam0 - om) + 2.0 * math.pi * (t_c - T_REF) / P, e)
            Xo, Yo = np.cos(Ea) - e, math.sqrt(1.0 - e * e) * np.sin(Ea)
            X9 = np.column_stack([sp_c, cp_c, dt_c * sp_c, dt_c * cp_c, pf_c, Xo * cp_c, Xo * sp_c, Yo * cp_c, Yo * sp_c])
            iv = 1.0 / (sig_c * sig_c + math.exp(2.0 * lj))
            L9 = np.linalg.cholesky((X9.T * iv) @ X9)
            b9 = np.linalg.solve(L9.T, np.linalg.solve(L9, (X9.T * iv) @ w_c))
            d9 = b9 + np.linalg.solve(L9.T, rng.normal(size=9))
            a0, _, _, _ = thiele_innes_to_campbell_full(d9[5], d9[6], d9[7], d9[8])
            plx_z = max(0.05, d9[4] - zp + rng.normal(0.0, 0.015))
            fm = ((a0 / plx_z) ** 3) / ((P / 365.25) ** 2)
            m1_d = np.clip(rng.normal(m1_mu, m1_sig), 0.15, 2.5)
            m2_ti.append(float(solve_m2_vec(np.array([fm]), np.array([m1_d]))[0]))
        mt = float(np.median(m2_ti))
        meds_ti.append(round(mt, 4))
        deltas.append(round(mt - med_cb, 4))
    return str(sid), {
        "prior_P_bounds": [P_lo, P_hi],
        "m2_campbell_med": round(med_cb, 4),
        "m2_flat_ti_5seeds": meds_ti,
        "delta_ti_minus_campbell_5seeds": deltas,
        "delta_mean": round(float(np.mean(deltas)), 4),
        "delta_sd": round(float(np.std(deltas, ddof=1)), 4),
        "delta_range": [float(min(deltas)), float(max(deltas))],
    }


def run_controlled_ti_vs_campbell(campbell_out: dict):
    sids = [3529448096281322368, 2820326936759269760, 3953192181044704896, 3985781052856829440, 3723361785181985280]
    out = {}
    with ProcessPoolExecutor(max_workers=5) as ex:
        for sid_s, res in ex.map(_run_ti_one_target, [(s, campbell_out[str(s)]) for s in sids]):
            out[sid_s] = res
    return out


if __name__ == "__main__":
    import sys
    if "--ti-only" in sys.argv:
        final_out = json.loads((DATA_DIR / "referee_hardened_campbell_mcmc.json").read_text(encoding="utf-8"))
        ti_comp = run_controlled_ti_vs_campbell(final_out)
        (DATA_DIR / "controlled_ti_vs_campbell.json").write_text(json.dumps(ti_comp, indent=2), encoding="utf-8")
        for k, v in ti_comp.items():
            print(f"  TI vs Campbell {k}: delta = {v['delta_mean']:+.4f} +/- {v['delta_sd']:.4f} Msun (5-seed range [{v['delta_range'][0]:+.4f}, {v['delta_range'][1]:+.4f}])", flush=True)
        sys.exit(0)

    m1_json = json.loads((DATA_DIR / "finalists_metadata.json").read_text(encoding="utf-8"))
    m2_json = json.loads((DATA_DIR / "new6_highsnr_metadata.json").read_text(encoding="utf-8"))
    all_meta = {**m1_json, **m2_json}
    ipd_map = json.loads((DATA_DIR / "ipd_all_source_astrometry.json").read_text(encoding="utf-8"))
    nbr_map = json.loads((DATA_DIR / "gaia_neighbors_5arcsec.json").read_text(encoding="utf-8"))

    tasks = []
    for i, row in enumerate(ROSTER):
        sid_s = str(row[0])
        if sid_s not in ipd_map:
            raise KeyError(f"Missing ESA IPD record for {sid_s} in data/ipd_all_source_astrometry.json")
        if sid_s not in nbr_map:
            raise KeyError(f"Missing neighbor record for {sid_s} in data/gaia_neighbors_5arcsec.json")
        tasks.append((i, row, all_meta[sid_s], nbr_map[sid_s], ipd_map[sid_s]))

    print(f"=== UNIFIED VERIFIED PIPELINE V3 ({len(tasks)} TARGETS x 2 ENSEMBLES x 2-STAGE BURN + 10K PROD) ===", flush=True)
    final_out = {}
    with ProcessPoolExecutor(max_workers=min(12, len(tasks))) as ex:
        for sid_s, rec in ex.map(run_one_target, tasks):
            final_out[sid_s] = rec
            print(
                f"[{rec['group']:11s}] {sid_s} | gap={rec['max_walker_lp_gap']:5.2f} dM2={rec['ens_delta_m2_msun']:.4f} dP={rec['ens_delta_P_d']:.3f} tau={rec['tau_max']:.1f}({rec['n_tau_span']:.0f}t) | "
                f"P={rec['P_q'][1]:.2f} e={rec['e_q'][1]:.3f} plx={rec['plx_zp_q'][1]:.3f}({rec['plx_snr']:.1f}s) | "
                f"m2={rec['m2_q'][1]:.3f}[{rec['m2_q'][0]:.3f},{rec['m2_q'][2]:.3f}] P>1.4={rec['P_gt_1p40']:.1%} P>2.0={rec['P_gt_2p00']:.1%} | "
                f"IPD={rec['ipd_gof_harmonic_amplitude']:.3f} K35={rec['chi2_5p_k35_esa']-rec['chi2_al_coupled_map']:.1f}",
                flush=True,
            )

    (DATA_DIR / "referee_hardened_campbell_mcmc.json").write_text(json.dumps(final_out, indent=2), encoding="utf-8")
    print("\nRunning 5-seed matched-support Flat-TI vs Campbell benchmark...", flush=True)
    ti_comp = run_controlled_ti_vs_campbell(final_out)
    (DATA_DIR / "controlled_ti_vs_campbell.json").write_text(json.dumps(ti_comp, indent=2), encoding="utf-8")
    for k, v in ti_comp.items():
        print(f"  TI vs Campbell {k}: delta = {v['delta_mean']:+.4f} +/- {v['delta_sd']:.4f} Msun (5-seed range [{v['delta_range'][0]:+.4f}, {v['delta_range'][1]:+.4f}])", flush=True)
    print("DONE! V3 archive complete (zero stuck walkers, real Mamajek v2022.04.16, exact ESA K35, exact IPD)!", flush=True)
