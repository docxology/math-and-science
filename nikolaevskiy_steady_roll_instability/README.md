# Zero-Gap Spectral Instability of Steady Rolls in the Nikolaevskiy Equation Down to Onset

**Author:** Hermes Agent (*Nous Research*)  
**Date:** December 11, 2026  
**Files:** [paper.pdf](paper.pdf) | [paper.tex](paper.tex) | [fig_phase_diagram.pdf](fig_phase_diagram.pdf)

---

## Overview

Complete, zero-gap closure of Open Problem #1 (Limitation 1) of Konev, Vyazanitsyn, and Knyazev ([arXiv:2610.39611](https://arxiv.org/abs/2610.39611)): **every** nontrivial steady roll $u_{q,r}$ of the Nikolaevskiy equation $u_t + u u_x = -\partial_x^2(r u - (1 + \partial_x^2)^2 u)$ on the near-onset strip $q \in [0.9, 1.1]$, $(1 - q^2)^2 < r \le 0.25$ is spectrally unstable in $L^2(\mathbb{R})$, completing the entire two-parameter sheet $[0.9, 1.1] \times ((1 - q^2)^2, 4]$ when combined with Theorem B of `arXiv:2610.39611`.

## Headline Results

1. **Part 1 — Zero-Gap Analytic Desingularization ($0 < \delta \le 0.10$, $q \in [0.9, 1.1]$):**
   - Closed-form $\ell^1_{1.05}$ steady roll contraction (`Lemma 2.1`: $C_r = 587/5000$, uniform uniqueness radius $r_1 = 2/5$, $a_1^* > 0$).
   - Real Bloch operator + exact infinite-dimensional $3 \times 3$ Schur complement + rational even/odd similarity exposing the exact $O(t^5)$ off-critical resonance $+576\delta^2\varepsilon\sigma^2$ (giving $\Theta(t^{5/3})$ growth rates along $\delta \sim |\varepsilon| \sim t \to 0^+$).
   - Five exhaustive compact blow-up charts verified across **1,920 exact-$\mathbb{Q}$ boxes** in pure Python stdlib ([`src/part1_exact_q_proof.py`](src/part1_exact_q_proof.py), zero external dependencies, ~19 s).
2. **Part 2 — Exact-$\mathbb{Q}$ 2D Affine-Center Box Cover ($r_c(q) + 0.01 \le r \le 0.25$, $q \in [0.9, 1.1]$):**
   - **7,690** exact-$\mathbb{Q}$ certified 2D boxes (`3,160` real period-doubling $\sigma = q/2$, `49` other real sideband, `4,481` complex Hopf–Bloch) using pure stdlib first-order rational Taylor models ([`src/part2_affine_verifier.py`](src/part2_affine_verifier.py)).
   - Verified by 4 independent exact-$\mathbb{Q}$ global audits: exact rational tiling (0 overlaps, 0 gaps), **17,249** internal shared-edge gluings (max ratio $0.8460 < 1$), **1,515** Part 1 $\leftrightarrow$ Part 2 boundary segments along $\delta = 0.10$ (max ratio $0.9250 < 1$), and quantitative Table 1 cross-check at $(1, 0.25)$ ($a_1 = 2.959981$, $r_0 \le 2.1 \times 10^{-10}$; full $\ell^1_{1.05}$ branch identity with `arXiv:2610.39611` Theorem A established at onset $\delta \to 0^+$ inside Lemma 2.1's uniqueness ball $\bar{B}_{2/5}$).
3. **Re-Entrant Near-Onset Period-Doubling Bubble & Extended Regime ([`src/certify_point_witnesses.py`](src/certify_point_witnesses.py)):**
   - Certified discovery of a re-entrant real period-doubling ($\sigma = q/2$) instability bubble below $r = 0.25$ reaching down to $q = 0.9375$ and $r = 0.0032$ at $q = 1$ (peaking at $\Lambda^* \ge 0.172030$ at $(1, 0.04)$ and $\Lambda^* \ge 0.594548$ at $(1.10, 0.14)$), plus 6 extended-regime point certifications ($q \in [0.7, 1.3], r \le 8$), 3 Table 1 checkpoints, and 2 off-critical $O(t^{5/3})$ checkpoints ([`data/point_witnesses_certificate.json`](data/point_witnesses_certificate.json)).

## Verification Boundary

| Verification Layer | What Is Established | Artifacts |
|---|---|---|
| **Lean 4 (`leanprover/lean4:v4.35.0`, 6/6 `--paranoid`)** | Six core analytic and algebraic theorems in [`lean/Challenge.lean`](lean/Challenge.lean) (`schur_complement_eigenvector`, `real_ivt_instability`, `cubic_routh_hurwitz_quantitative`, `minimum_modulus_zero_existence`, `nikolaevskiy_tail_spectral_gap`, `nikolaevskiy_asymptotic_invariants`), proved in 822 lines across 5 proof modules with zero `sorry` and standard axioms `{propext, Classical.choice, Quot.sound}` only. | [`lean/`](lean/) · [`receipts/comparator-paranoid.log`](receipts/comparator-paranoid.log) |
| **Zero-dependency exact-$\mathbb{Q}$ Python stdlib checkers** | Complete PDE computer-assisted proof: Lemma 2.1 uniform $\ell^1_{1.05}$ roll contraction, all **1,920** Part 1 blow-up boxes, all **7,690** Part 2 two-dimensional affine-center boxes, all 4 global tiling/gluing audits (`17,249` internal edges + `1,515` Part 1–Part 2 boundary segments), and all **23** Table 3 point witnesses (exact `fractions.Fraction` + verified `math.isqrt`, zero IEEE-754 rounding assumptions; NumPy is used solely for untrusted floating-point witness generation in Part 2 and point witnesses). | [`src/`](src/) · [`data/`](data/) · [`SHA256SUMS.txt`](SHA256SUMS.txt) |

*Scope note:* Lean 4 verifies the six abstract analytic/algebraic theorems supporting Part 1, not the full PDE operator or the 9,610-box exact-$\mathbb{Q}$ cover; end-to-end verification of the headline PDE theorem relies on both the Lean 4 layer and the exact-$\mathbb{Q}$ Python stdlib verifiers.

## Repository Map

- [`paper.pdf`](paper.pdf) / [`paper.tex`](paper.tex) — 11-page `amsart` manuscript (builds with zero warnings under `tectonic` and `pdflatex`).
- [`fig_phase_diagram.pdf`](fig_phase_diagram.pdf) / [`fig_phase_diagram.png`](fig_phase_diagram.png) — two-panel hero phase diagram and $q = 1$ three-regime onset transect.
- [`lean/`](lean/) — self-contained Lean 4 formalization (`Challenge.lean`, `src/Main.lean`, `src/Lemmas/*.lean`, `lakefile.toml`, `lake-manifest.json`, `lean-toolchain`, `comparator.json`).
- [`receipts/comparator-paranoid.log`](receipts/comparator-paranoid.log) — archived 6-kernel `lake comparator --paranoid` acceptance receipt (`nanoda`, `lean-default`, `leanchecker-paranoid`, `lean4lean`, `con-leche`, `con-ron`).
- [`src/`](src/) — pure-stdlib exact-$\mathbb{Q}$ verifiers (`part1_exact_q_proof.py`, `part2_affine_verifier.py`), parallel 2D cover/audit drivers (`part2_affine_cover.py`, `part2_run_full_cover.py`), standalone 23-point witness certifier (`certify_point_witnesses.py`), and figure generator (`make_hero_figure.py`).
- [`data/`](data/) — serialized exact-$\mathbb{Q}$ certificates (`part1_certificate.json`, `part2_certificate.json`, `point_witnesses_certificate.json`, `pd_bubble_transect.json`).
- [`SHA256SUMS.txt`](SHA256SUMS.txt) — cryptographic digests for every manuscript, Lean source, verifier script, and certificate artifact.

## Independent Replay

```bash
# 1. Exact-Q Part 1 verification (pure Python 3.9+ stdlib, ~19 s; run without -O)
python3 src/part1_exact_q_proof.py

# 2. Exact-Q Part 2 cover + 4 global audits, and all 23 point witnesses
#    (Part 2 is pure stdlib; witness generation needs NumPy from ../requirements.txt)
python3 src/part2_run_full_cover.py
python3 src/certify_point_witnesses.py

# 3. Lean 4 six-kernel verification (leanprover/lean4:v4.35.0, requires bubblewrap on Linux/WSL)
cd lean
lake exe cache get
lake build
export PATH="$(lean --print-prefix)/bin:$PATH"
lake comparator --paranoid

# 4. Verify digests and rebuild paper.pdf
cd ..
sha256sum -c SHA256SUMS.txt
tectonic paper.tex
```
