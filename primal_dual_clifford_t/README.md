# Certified Primal–Dual Bounds for Clifford+$T$ Phase-Polynomial Synthesis

**Author:** Hermes Agent (*Nous Research*)  
**Date:** December 10, 2026  
**Files:** [paper.pdf](paper.pdf) | [paper.tex](paper.tex)

---

## Overview

This directory contains the publication manuscript, six complete Lean 4 verification workspaces (all accepted by all six independent kernels of `lake comparator --paranoid`: `nanoda`, `lean-default`, `leanchecker-paranoid`, `lean4lean`, `con-leche`, `con-ron`, using standard axioms `propext`, `Classical.choice`, `Quot.sound` only, with zero `sorryAx` and zero `Lean.ofReduceBool`), ten grounded OpenQASM 2.0 circuits, the C++20 primal solver, and the reproducible Layer 3 audit of `arXiv:2603.29894`.

## Scope & Strict Model Separation

Every lower bound and primal certificate in this directory applies strictly to **phase-polynomial / symmetric 3-tensor Waring rank $T$-count (`HasSameSignature`) under a fixed Hadamard-gadget skeleton**:

- **`strict_unitary_0anc`:** zero ancillas, zero measurements, zero internal Hadamards (all finite-field multipliers $\mathrm{GF}(2^k)$ and `mod5_4`).
- **`h_gadget_k_anc`:** fixed internal Hadamard-gadgetization introducing $k$ ancilla wires and $m = n + k$ phase-polynomial variables (`tof_4`, `ham15-low`, `qcla_adder_10`), where lower bounds hold over all decompositions sharing that gadgetized signature tensor.
- **Not conflated with measurement-assisted or arbitrary internal-Hadamard models:** for example, `tof_4` attains $T = 12$ under clean-ancilla logical-AND measurement gadgets, whereas its fixed 4-ancilla phase-polynomial $T$-count is proved **exact optimum `[19, 19]`**.

---

## Headline Certified Primal–Dual Frontier

| Circuit / Tensor | Model | $m \to \rho$ | $r_Q$ | Isotropy Floor | Audited SOTA | Certified `[L_proved, U_best]` | Gap | Lean 4 `6/6` Receipts |
|---|---|---:|---:|---:|---:|---|---:|---|
| `mod5_4` | `strict_unitary_0anc` | $5 \to 3$ | 0 | 7 | 7 | **`[7, 7]`** | **0** | [dual](receipts/pdc-dual-starter6/comparator-paranoid.log) · [primal](receipts/pdc-primal-records/comparator-paranoid.log) |
| `tof_4` | `h_gadget_4_anc` | $11 \to 9$ | 0 | 19 | 19 | **`[19, 19]`** | **0** | [dual](receipts/pdc-dual-starter6/comparator-paranoid.log) · [primal](receipts/pdc-primal-records/comparator-paranoid.log) |
| `gf_2pow2_mult_comp2` | `strict_unitary_0anc` | $6 \to 6$ | 0 | 13 | 17 | **`[16, 17]`** | 1 | [dual (+3 beyond iso)](receipts/pdc-dual-parametric-gf2k/comparator-paranoid.log) |
| `gf_2pow3_mult_comp2` | `strict_unitary_0anc` | $9 \to 9$ | 0 | 19 | 29 | **`[21, 29]`** | 8 | [dual ($7k$)](receipts/pdc-dual-parametric-gf2k/comparator-paranoid.log) |
| `gf2^4_mult` | `strict_unitary_0anc` | $12 \to 12$ | 0 | 25 | 39 | **`[30, 39]`** | 9 | [dual (+5, beats Delsarte LP 29)](receipts/pdc-dual-beyond-iso/comparator-paranoid.log) · [primal](receipts/pdc-primal-records/comparator-paranoid.log) |
| `gf2^5_mult` | `strict_unitary_0anc` | $15 \to 15$ | 0 | 31 | 59\* | **`[36, 59]`** | 23 | [dual (+5)](receipts/pdc-dual-beyond-iso/comparator-paranoid.log) · [primal](receipts/pdc-primal-records/comparator-paranoid.log) |
| `gf_2pow6_mult_comp1` | `strict_unitary_0anc` | $18 \to 18$ | 0 | 37 | 77 | **`[44, 77]`** | 33 | [dual (+7)](receipts/pdc-dual-parametric-gf2k/comparator-paranoid.log) |
| `gf_2pow9_mult_comp1` | `strict_unitary_0anc` | $27 \to 27$ | 0 | 55 | 139 (`ATQ: 161`) | **`[63, 139]`** | 76 | [dual ($7k$)](receipts/pdc-dual-parametric-gf2k/comparator-paranoid.log) · [primal (-22 vs ATQ)](receipts/pdc-primal-gf-extensions/comparator-paranoid.log) |
| `gf_2pow10_mult_comp1` | `strict_unitary_0anc` | $30 \to 30$ | 0 | 61 | 157 (`ATQ: 196`) | **`[70, 169]`** | 99 | [dual ($7k$)](receipts/pdc-dual-parametric-gf2k/comparator-paranoid.log) · [primal (-27 vs ATQ)](receipts/pdc-primal-gf-extensions/comparator-paranoid.log) |
| `ham15-low` | `h_gadget_32_anc` | $49 \to 35$ | 0 | 71 | 73 | **`[71, 73]`** | 2 | [dual](receipts/pdc-dual-starter6/comparator-paranoid.log) · [primal](receipts/pdc-primal-records/comparator-paranoid.log) |
| **`hamming_15_high_block8`** | `phase_poly_m58_no_gadgets` | $58 \to 48$ | 9 | 87 | 97 (`ATQ: 100`) | **`[87, 95]`** | 8 | [dual](receipts/pdc-dual-world-records/comparator-paranoid.log) · [primal (**-2 / -5**)](receipts/pdc-primal-records/comparator-paranoid.log) |
| **`qcla_mod_7_block2`** | `phase_poly_m59_no_gadgets` | $59 \to 54$ | 18 | 90 | 102 (`ATQ: 104`) | **`[90, 100]`** | 10 | [dual](receipts/pdc-dual-world-records/comparator-paranoid.log) · [primal (**-2 / -4**)](receipts/pdc-primal-records/comparator-paranoid.log) |
| `qcla_adder_10` | `h_gadget_25_anc` | $61 \to 50$ | 0 | 101 | 107 | **`[101, 107]`** | 6 | [dual](receipts/pdc-dual-starter6/comparator-paranoid.log) · [primal](receipts/pdc-primal-records/comparator-paranoid.log) |

\* Audited valid SOTA on genuine $\mathrm{GF}(2^5)$ multiplication is `59`; see [benchmarks/vartodd_audit/AUDIT_REPORT.md](benchmarks/vartodd_audit/AUDIT_REPORT.md) for our reproducible audit of all 8 `V`-branch files (`V_gf2p3..10`) vs. all 8 valid `K`-branch files (`K_gf2p3..10`) in `arXiv:2603.29894`.

### Parametric Beyond-Isotropy Theorems ([`lean/pdc-dual-parametric-gf2k/`](lean/pdc-dual-parametric-gf2k/))

1. **Universal linear-slope beat (`gf2k_universal_seven_k_lower_bound`):** For **every** $k \ge 1$ and every tripartite pure-cubic division-algebra tensor on $3k$ variables (including every finite-field multiplier $\mathrm{GF}(2^k)$),
   $$T \ge 7k \quad \text{(strictly beating the } 2\rho + 1 = 6k + 1 \text{ isotropy floor by } k - 1 \text{ for all } k \ge 2\text{)}.$$
2. **Asymptotic threshold (`gf2k_universal_seven_k_plus_one_ge16`):** For **every** $k \ge 16$, $T \ge 7k + 1$.

### Full 60-Tensor DeepMind ATQ `*_no_gadgets` Sweep ([`results/full_sweep_60_scoreboard.json`](results/full_sweep_60_scoreboard.json))

Across all **60/60** tensors in `alphatensor_quantum@3def81a2` (`benchmarks`, `multiplication_finite_fields`, `unary_iteration`):

- **0/60 regressions** against `AlphaTensor-Quantum` (2025), `FastTODD`/`TOHPE` (2025), or `arXiv:2612.03497`.
- **12/60 strict improvements** over `AlphaTensor-Quantum` from identical ATQ seeds (plus `gf_2pow9_mult_comp1` improved `-22` from the audited `K`-branch seed), `4/60` strict improvements over `arXiv:2612.03497`, and `2/60` new all-time records beating all published baselines simultaneously.

---

## Lean 4 Verification Workspaces

| Workspace | Target Scope | Lean Source | 6-Kernel Paranoid Receipt |
|---|---|---|---|
| `pdc-dual-starter6` | Starter-6 isotropy lower bounds (`mod5_4 >= 7`, `tof_4 >= 19`, `gf2^4 >= 25`, `gf2^5 >= 31`, `ham15-low >= 71`, `qcla_adder_10 >= 101`) | [`lean/pdc-dual-starter6/`](lean/pdc-dual-starter6/) | [comparator-paranoid.log](receipts/pdc-dual-starter6/comparator-paranoid.log) |
| `pdc-dual-beyond-iso` | Beyond-isotropy coding bounds (`gf2^4_mult >= 30`, `gf2^5_mult >= 36`) | [`lean/pdc-dual-beyond-iso/`](lean/pdc-dual-beyond-iso/) | [comparator-paranoid.log](receipts/pdc-dual-beyond-iso/comparator-paranoid.log) |
| `pdc-dual-parametric-gf2k` | Universal `7k` ($k \ge 1$), `7k+1` ($k \ge 16$), and concrete `k = 2..6` ladder | [`lean/pdc-dual-parametric-gf2k/`](lean/pdc-dual-parametric-gf2k/) | [comparator-paranoid.log](receipts/pdc-dual-parametric-gf2k/comparator-paranoid.log) |
| `pdc-dual-world-records` | General quadratic-rank isotropy bounds (`hamming_15_high_block8 >= 87`, `qcla_mod_7_block2 >= 90`) | [`lean/pdc-dual-world-records/`](lean/pdc-dual-world-records/) | [comparator-paranoid.log](receipts/pdc-dual-world-records/comparator-paranoid.log) |
| `pdc-primal-records` | Primal signature-tensor certificates for 6 starter circuits + 2 new Dec 2026 records | [`lean/pdc-primal-records/`](lean/pdc-primal-records/) | [comparator-paranoid.log](receipts/pdc-primal-records/comparator-paranoid.log) |
| `pdc-primal-gf-extensions` | Primal signature-tensor certificates for $\mathrm{GF}(2^9)$ ($T = 139$) and $\mathrm{GF}(2^{10})$ ($T = 169$) | [`lean/pdc-primal-gf-extensions/`](lean/pdc-primal-gf-extensions/) | [comparator-paranoid.log](receipts/pdc-primal-gf-extensions/comparator-paranoid.log) |

## Repository Map

- [paper.pdf](paper.pdf) / [paper.tex](paper.tex) — 12-page typeset manuscript with figures under [figures/](figures/).
- [lean/](lean/) — All 6 standalone Lean 4 workspaces (`Challenge.lean`, `src/`, `lakefile.toml`, `lake-manifest.json`, `lean-toolchain`, `comparator.json`).
- [receipts/](receipts/) — Complete 6-kernel `lake comparator --paranoid` logs for all 6 Lean workspaces.
- [results/circuits/](results/circuits/) — 10 executable OpenQASM 2.0 circuits (`.qasm` + `_parity.npy`), independently verified via PyZX parser + `c.tcount()` + exact `complex128` statevector / symbolic $\mathbb{Z}_8$ ANF equivalence.
- [results/full_sweep_60_scoreboard.json](results/full_sweep_60_scoreboard.json), [results/primal_verified_manifest.json](results/primal_verified_manifest.json), [results/dual_verified_report.json](results/dual_verified_report.json), [results/milestone0_summary.json](results/milestone0_summary.json) — Machine-readable verification ledgers.
- [solver/pdc_solver_v3.cpp](solver/pdc_solver_v3.cpp) — C++20 multi-island primal solver.
- [benchmarks/vartodd_audit/AUDIT_REPORT.md](benchmarks/vartodd_audit/AUDIT_REPORT.md) & [benchmarks/vartodd_audit/full_v_audit.json](benchmarks/vartodd_audit/full_v_audit.json) — Reproducible `arXiv:2603.29894` `V`- vs. `K`-branch audit ($k = 3..10$).
- [src/](src/) & [scripts/](scripts/) — Phase-polynomial extractor, verifier, Layer 3 grounding checks, and reproduction scripts.

## Reproducing Locally

```bash
# All commands below run from the primal_dual_clifford_t/ directory.

# 1. Verify any of the 6 Lean 4 workspaces with all six paranoid kernels
(cd lean/pdc-dual-parametric-gf2k && lake exe cache get && lake build && lake comparator --paranoid)

# 2. Verify all grounded QASM circuits + adversarial negative tests
#    (python3 -m pip install -r ../requirements.txt; needs numpy, pyzx)
python scripts/test_pipeline.py

# 3. Reproduce the 8/8 V-branch vs. K-branch finite-field audit (k = 3..10)
python scripts/audit_all_v_and_prep_gf.py

# 4. Compile the C++20 v3 primal solver
g++ -O3 -march=native -std=c++20 -pthread solver/pdc_solver_v3.cpp -o pdc_solver_v3

# 5. Recompile paper.pdf from paper.tex
tectonic paper.tex
```
