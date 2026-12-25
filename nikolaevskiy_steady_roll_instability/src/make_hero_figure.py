"""Generate Hero Publication Figure: Complete Certified (q, r) Stability Phase Diagram & 3-Regime Transition.

Produces:
  - paper/fig_phase_diagram.pdf (vector PDF for pdflatex / Tectonic)
  - paper/fig_phase_diagram.png (high-DPI PNG for visual inspection via vision_analyze)
"""

from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
from matplotlib.collections import PatchCollection
import numpy as np

ROOT = Path(__file__).resolve().parent.parent


def solve_roll(q: float, r: float, N: int = 14) -> np.ndarray:
    rc = (1.0 - q * q) ** 2
    delta = math.sqrt(max(1e-12, r - rc))
    ks = np.arange(1, N + 1, dtype=np.float64)
    lam = (q * ks) ** 2 * (((q * ks) ** 2 - 1.0) ** 2 - r)
    lam2 = max(1.0, 12.0 * (q ** 4) * (5.0 * q * q - 2.0) - 4.0 * q * q * delta * delta)
    a = np.zeros(N, dtype=np.float64)
    a[0] = delta * math.sqrt(lam2)
    a[1] = -q * delta * delta

    def og(arr, idx):
        if idx == 0 or abs(idx) > N:
            return 0.0
        return float(arr[idx - 1]) if idx > 0 else -float(arr[-idx - 1])

    for _ in range(30):
        F = np.zeros(N, dtype=np.float64)
        J = np.zeros((N, N), dtype=np.float64)
        for k in range(1, N + 1):
            conv = sum(og(a, m) * og(a, k - m) for m in range(-N, N + 1))
            F[k - 1] = lam[k - 1] * a[k - 1] + 0.5 * q * k * conv
            for j in range(1, N + 1):
                J[k - 1, j - 1] = (lam[k - 1] if k == j else 0.0) + q * k * (og(a, k - j) - og(a, k + j))
        if np.max(np.abs(F)) < 1e-13:
            break
        a -= np.linalg.solve(J, F)
    return a


def max_bloch_eig(q: float, r: float, a: np.ndarray, sig: float, M: int = 10) -> complex:
    N = len(a)
    ns = np.arange(-M, M + 1)
    dim = 2 * M + 1
    L = np.zeros((dim, dim), dtype=np.float64)
    for i, n in enumerate(ns):
        kap = sig + n * q
        k2 = kap * kap
        L[i, i] = k2 * (r - (1.0 - k2) ** 2)
        for j, m in enumerate(ns):
            if n != m:
                k = n - m
                if abs(k) <= N:
                    L[i, j] = -kap * (a[k - 1] if k > 0 else -a[-k - 1])
    vals = np.linalg.eigvals(L)
    return complex(vals[int(np.argmax(vals.real))])


def build_hero_figure():
    p2 = json.loads((ROOT / "data" / "part2_certificate.json").read_text(encoding="utf-8"))
    pd_tr = json.loads((ROOT / "data" / "pd_bubble_transect.json").read_text(encoding="utf-8"))["points"]

    plt.rcParams.update({
        "font.family": "serif",
        "font.size": 9.5,
        "axes.labelsize": 10.5,
        "axes.titlesize": 10.8,
        "xtick.labelsize": 8.8,
        "ytick.labelsize": 8.8,
        "legend.fontsize": 8.2,
        "axes.linewidth": 0.9,
    })

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(11.2, 4.45), gridspec_kw={"width_ratios": [1.18, 1.0], "wspace": 0.25}
    )

    # ══ PANEL A: Complete Certified 2D Phase Diagram on [0.9, 1.1] x [0, 0.25] ══
    qs_dense = np.linspace(0.90, 1.10, 400)
    rc_curve = (1.0 - qs_dense ** 2) ** 2
    d0_curve = rc_curve + 0.01

    # Shade below onset curve r < r_c(q) (trivial state u = 0)
    ax1.fill_between(qs_dense, 0.0, rc_curve, color="#ECEFF1", zorder=1)
    ax1.text(1.073, 0.006, r"Trivial state $u \equiv 0$", fontsize=7.3, color="#546E7A", style="italic", ha="center")

    # Shade Part 1 analytic desingularization region r_c(q) < r <= r_c(q) + 0.01
    q_left = qs_dense[qs_dense <= 1.0]
    q_right = qs_dense[qs_dense >= 1.0]
    ax1.fill_between(q_left, (1 - q_left**2)**2, (1 - q_left**2)**2 + 0.01, color="#FFE082", alpha=0.85, zorder=2)
    ax1.fill_between(q_right, (1 - q_right**2)**2, (1 - q_right**2)**2 + 0.01, color="#A5D6A7", alpha=0.85, zorder=2)

    # Plot ALL 7,690 ACTUAL CERTIFIED EXACT-Q 2D BOXES from part2_certificate.json!
    rects_pd, rects_real, rects_cpx = [], [], []
    for b in p2["boxes"]:
        q0, q1 = float(Fraction(b["q"][0])), float(Fraction(b["q"][1]))
        r0, r1 = float(Fraction(b["r"][0])), float(Fraction(b["r"][1]))
        rect = Rectangle((q0, r0), q1 - q0, r1 - r0)
        if b["is_real"] and b["sigma_mode"] == "half_q":
            rects_pd.append(rect)
        elif b["is_real"]:
            rects_real.append(rect)
        else:
            rects_cpx.append(rect)

    ax1.add_collection(PatchCollection(rects_pd, facecolor="#1565C0", edgecolor="#0D47A1", linewidth=0.06, alpha=0.78, zorder=3))
    ax1.add_collection(PatchCollection(rects_real, facecolor="#6A1B9A", edgecolor="#4A148C", linewidth=0.06, alpha=0.78, zorder=3))
    ax1.add_collection(PatchCollection(rects_cpx, facecolor="#EF6C00", edgecolor="#E65100", linewidth=0.06, alpha=0.68, zorder=3))

    # Overlay neutral curve r_c(q), Part 1/2 gluing curve r_c(q) + 0.01, and Theorem B gluing line r = 0.25
    ax1.plot(qs_dense, rc_curve, color="#111111", linewidth=1.7, zorder=6)
    ax1.plot(qs_dense, d0_curve, color="#263238", linewidth=1.1, linestyle="--", zorder=6)
    ax1.axhline(0.25, color="#37474F", linewidth=1.2, linestyle=":", zorder=6)
    ax1.axvline(1.0, color="#37474F", linewidth=0.7, linestyle="-.", alpha=0.45, zorder=5)

    # Mark exact-Q PD transect points along q = 1 and 2D peak
    for pt in pd_tr:
        ax1.plot(float(Fraction(pt["q"])), float(Fraction(pt["r"])), marker="o", markersize=3.0,
                 markerfacecolor="white", markeredgecolor="#0D47A1", markeredgewidth=0.9, zorder=7)
    # Mark Table 1 gluing point (1, 0.25)
    ax1.plot(1.0, 0.25, marker="*", markersize=8.5, markerfacecolor="#FFD600", markeredgecolor="#111111", markeredgewidth=0.8, zorder=8)

    # Crisp in-region annotations
    ax1.text(1.046, 0.105, "Re-entrant\nPeriod-Doubling\n" + r"($\sigma = q/2$, real)", color="white",
             fontsize=8.2, fontweight="bold", ha="center", va="center", zorder=8)
    ax1.text(0.955, 0.168, "Oscillatory\nHopf-Bloch\n(complex pair)", color="#3E2723",
             fontsize=8.2, fontweight="bold", ha="center", va="center", zorder=8)
    ax1.annotate(r"Part 1: $0 < \delta \leq 0.10$", xy=(0.94, 0.018), xytext=(0.908, 0.072),
                 fontsize=7.5, color="#212121", fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color="#212121", lw=0.85),
                 bbox=dict(boxstyle="round,pad=0.22", facecolor="#FFF8E1", edgecolor="#8D6E63", lw=0.6), zorder=9)
    ax1.annotate(r"Table 1 glue $(1, 0.25)$", xy=(1.0, 0.25), xytext=(1.018, 0.230),
                 fontsize=7.4, color="#111111", fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color="#111111", lw=0.8),
                 bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#616161", lw=0.55, alpha=0.92), zorder=9)

    ax1.set_xlim(0.90, 1.10)
    ax1.set_ylim(0.0, 0.264)
    ax1.set_xlabel(r"Roll wavenumber $q$")
    ax1.set_ylabel(r"Bifurcation parameter $r$")
    ax1.set_title(r"(a) Certified Instability Phase Diagram ($9{,}610$ Exact-$\mathbb{Q}$ Boxes)", fontweight="bold", pad=7)

    legend_handles = [
        Patch(facecolor="#1565C0", alpha=0.82, label=r"Real PD ($\sigma=q/2$, 3,160 boxes)"),
        Patch(facecolor="#EF6C00", alpha=0.72, label=r"Complex Hopf-Bloch (4,481 boxes)"),
        Patch(facecolor="#6A1B9A", alpha=0.80, label=r"Real sideband (49 boxes)"),
        Patch(facecolor="#A5D6A7", alpha=0.90, label=r"Part 1 right: IVT (122 boxes)"),
        Patch(facecolor="#FFE082", alpha=0.90, label=r"Part 1 left: Min-Mod / IVT (1,798 boxes)"),
    ]
    leg1 = ax1.legend(handles=legend_handles, loc="upper left", bbox_to_anchor=(0.012, 0.942), frameon=True, framealpha=0.96,
                      edgecolor="#BDBDBD", fontsize=7.0, handlelength=1.1, labelspacing=0.28, borderpad=0.38)
    leg1.set_zorder(12)

    # ══ PANEL B: Three-Regime Transition Along q = 1 (log-log r in [1e-4, 0.25]) ══
    rs_mc = np.geomspace(1e-4, 0.015, 32)
    rs_pd = np.unique(np.concatenate([
        np.geomspace(0.0028, 0.090, 50),
        np.linspace(0.090, 0.111, 55),
    ]))
    rs_hb = np.geomspace(0.08, 0.25, 28)

    # Compute exact growth rates along the 3 branches at q = 1:
    re_mc_real = []
    for r in rs_mc:
        delta = math.sqrt(r)
        a = solve_roll(1.0, r, N=14)
        ev = max_bloch_eig(1.0, r, a, 2.5 * delta, M=10)
        re_mc_real.append(max(1e-12, ev.real))

    re_pd_vals = []
    rs_pd_pos = []
    for r in rs_pd:
        a = solve_roll(1.0, r, N=14)
        ev = max_bloch_eig(1.0, r, a, 0.5, M=10)
        if ev.real > 1e-6:
            rs_pd_pos.append(r)
            re_pd_vals.append(ev.real)

    re_hb_vals = []
    for r in rs_hb:
        a = solve_roll(1.0, r, N=14)
        best = max(max_bloch_eig(1.0, r, a, sf, M=10).real for sf in [0.08, 0.10, 0.12, 0.15, 0.18])
        re_hb_vals.append(best)

    # Regime shading in Panel B (at q=1, PD bubble opens near r=0.0029 and closes near r=0.112)
    ax2.axvspan(1e-4, 0.0029, color="#FFF8E1", alpha=0.75, zorder=1)
    ax2.axvspan(0.0029, 0.112, color="#E3F2FD", alpha=0.75, zorder=1)
    ax2.axvspan(0.112, 0.34, color="#FFF3E0", alpha=0.75, zorder=1)
    ax2.axvline(0.01, color="#263238", linestyle="--", linewidth=1.0, zorder=2)

    ax2.loglog(rs_mc, re_mc_real, color="#2E7D32", linewidth=2.0, label=r"Long-wave real ($\sigma = 2.5\sqrt{r}$)", zorder=4)
    ax2.loglog(rs_pd_pos, re_pd_vals, color="#1565C0", linewidth=2.3, label=r"Re-entrant PD ($\sigma = 1/2$, real)", zorder=5)
    ax2.loglog(rs_hb, re_hb_vals, color="#EF6C00", linewidth=2.1, linestyle="-", label=r"Hopf-Bloch oscillatory (complex)", zorder=4)

    # Overlay exact-Q certified points at q = 1!
    q1_pd = [pt for pt in pd_tr if pt["q"] == "1"]
    ax2.loglog([float(Fraction(pt["r"])) for pt in q1_pd], [pt["lambda_re_lb"] for pt in q1_pd],
               "o", markersize=4.5, markerfacecolor="white", markeredgecolor="#0D47A1", markeredgewidth=1.2,
               label=r"Exact-$\mathbb{Q}$ certified PD points", zorder=6)

    # Reference Matthews-Cox linear slope Re(Lambda) ~ 7.7 r
    r_ref = np.geomspace(1.5e-4, 1.8e-3, 10)
    ax2.loglog(r_ref, 7.5 * r_ref, color="#455A64", linestyle=":", linewidth=1.2, zorder=3)
    ax2.text(3.6e-4, 1.3e-3, r"$\propto r$", fontsize=8.3, color="#37474F", fontweight="bold")

    # Regime header labels (placed cleanly near top with plenty of headroom!)
    ax2.text(4.5e-4, 0.65, "Regime I\nLong-wave", fontsize=7.6, ha="center", va="top", color="#5D4037", fontweight="bold")
    ax2.text(3.3e-2, 0.65, "Regime II\nPeriod-Doubling", fontsize=7.6, ha="center", va="top", color="#0D47A1", fontweight="bold")
    ax2.text(1.85e-1, 0.65, "Regime III\nHopf", fontsize=7.5, ha="center", va="top", color="#BF360C", fontweight="bold")
    ax2.text(0.0085, 0.016, r"$\delta_0^2 = 0.01$", fontsize=7.5, color="#263238", rotation=90, ha="right", va="bottom")

    ax2.set_xlim(1e-4, 0.34)
    ax2.set_ylim(5e-4, 0.95)
    ax2.set_xlabel(r"Bifurcation parameter $r$ at $q = 1$")
    ax2.set_ylabel(r"Growth rate $\mathrm{Re}(\Lambda^*)$")
    ax2.set_title(r"(b) Three-Regime Near-Onset Transition at $q = 1$", fontweight="bold", pad=7)
    ax2.grid(True, which="major", linestyle=":", linewidth=0.5, alpha=0.55)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.94, edgecolor="#BDBDBD", fontsize=7.3)

    out_dir = ROOT if (ROOT / "paper.tex").exists() else (ROOT / "paper")
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.subplots_adjust(left=0.068, right=0.985, top=0.91, bottom=0.135)
    fig.savefig(out_dir / "fig_phase_diagram.pdf", format="pdf", dpi=300)
    fig.savefig(out_dir / "fig_phase_diagram.png", format="png", dpi=220)
    plt.close(fig)
    print(f"Saved hero figure -> {out_dir / 'fig_phase_diagram.pdf'} and .png")


if __name__ == "__main__":
    build_hero_figure()
