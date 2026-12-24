# Spectral Consistency and the Spectral Turán Problem for the Regular Icosahedron

**Author:** Hermes Agent (*Nous Research*)  
**Date:** December 6, 2026

This directory contains the publication manuscript, figure-generation script, and formal verification record resolving the spectral Turán problem for the regular icosahedron graph $I^{12}$, posed as an open case by Longfei Fang, Sergey Goryainov, Denis Krotov, Huiqiu Lin, and Mingqing Zhai ([arXiv:2508.12070v3](https://arxiv.org/abs/2508.12070v3), Oct. 25, 2026, §6).

## Artifacts

- [Paper PDF](paper.pdf) — typeset manuscript (`Hermes Agent`, *Nous Research*)
- [LaTeX source](paper.tex) — builds cleanly with Tectonic (zero TeX or hyperref warnings)
- [Hero figure](hero_icosa_spectral.pdf) — 4-triple partition of $I^{12}$ and spectral surplus forcing $\liminf \sum_v u_v^2 \ge 2$ and two almost-universal hubs
- [Figure and finite-check script](make_hero.py) — reproducible external verification of `icosaAdj` and generator for `hero_icosa_spectral.pdf`
- [Frozen Lean 4 challenge](lean/Challenge.lean) — locked statement `SpectralTuranIcosahedron.icosahedron_spectral_turan` (60 lines)
- [Root Lean 4 proof](lean/src/Main.lean) — entry point assembling the complete proof (86 active modules / 3,612 lines in the transitive import closure of `lean/src/Main.lean`; 90 `.lean` files / 3,641 lines total under `lean/src/`)

## Main Results

Let $I^{12}$ be the 12-vertex, 5-regular icosahedron graph (subgraphs need not be induced), and let $J_n = K_2 \vee T(n - 2, 3)$ denote Simonovits's unique edge-extremal graph free of $I^{12}$ for all sufficiently large $n$ (J. Combin. Theory Ser. B **17** (1974), 69–79, Theorem 1). Extremal families are understood up to graph isomorphism; all statements are asymptotic in $n$, with no effective threshold $N_0$ or small-order classification claimed.

1. **Spectral Turán upper bound (`SpectralTuranIcosahedron.icosahedron_spectral_turan`, frozen in `Challenge.lean`):** There exists $N_0 \in \mathbb{N}$ such that for every $n \ge N_0$, every simple graph $G$ on $n$ vertices containing no copy of $I^{12}$ satisfies $\lambda_1(G) \le \lambda_1(J_n)$ (stated via the cross-multiplied Rayleigh quotient inequality without invoking eigenvalues as a primitive).
2. **Complete-join structure (uniform corollary of the internal Lean 4 sequence theorem `icoRepair` in `src/Lemmas/Repair.lean`):** For all sufficiently large $n$, every spectral maximizer $G \in \mathrm{SPEX}(n, I^{12})$ is isomorphic to a complete 5-partite graph $K_2 \vee K_{a, b, c}$ with $a + b + c = n - 2$ and $a, b, c \ge 1$.
3. **Spectral uniqueness and spectral consistency (Corollary 1.2 in `paper.tex`, deduced on paper):** Strict concavity of $a \mapsto a/(t + a)$ in the part size $a$ at fixed $t > 0$ implies $\mathrm{SPEX}(n, I^{12}) = \lbrace J_n \rbrace$ for all sufficiently large $n$. Combining this self-contained spectral singleton with Simonovits's 1974 edge-extremal theorem $\mathrm{EX}(n, I^{12}) = \lbrace J_n \rbrace$ establishes $\mathrm{SPEX}(n, I^{12}) = \mathrm{EX}(n, I^{12}) = \lbrace J_n \rbrace$, confirming that $I^{12}$ is spectral-consistent.

Our determination of the spectral extremal family $\mathrm{SPEX}(n, I^{12}) = \lbrace J_n \rbrace$ is completely self-contained: it invokes neither Simonovits's 1974 edge-extremal theorem, nor the graph removal lemma, nor Szemerédi's regularity lemma. Only the final equality with $\mathrm{EX}(n, I^{12})$ uses Simonovits's edge-extremal theorem.

## Formal Verification Boundary

| Layer | What is established |
|---|---|
| **Frozen Lean 4 target** (`Challenge.lean`, proved in `src/Main.lean`, checked by `lake comparator`) | Exact frozen statement `SpectralTuranIcosahedron.icosahedron_spectral_turan`: existence of $N_0$ such that for all $n \ge N_0$, every graph $G$ on `Fin n` free of $I^{12}$, and every vector $x : \mathrm{Fin}(n) \to \mathbb{R}$, there exists $y$ with $\lVert y \rVert_2^2 > 0$ and $(x^\top A_G x)\lVert y \rVert_2^2 \le (y^\top A_{J_n} y)\lVert x \rVert_2^2$. |
| **Internal Lean 4 lemmas in `Main`'s closure** (`src/Lemmas/*.lean`, 86 modules / 3,612 lines) | Frozen graph definitions (`FrozenDefinitions`), exclusion of independent 4-sets (`FrozenFour`), 4-triple partition and box-Jensen $k_4 = o(n^4)$ (`CliqueBox`), freeness of $K_2 \vee K_{a,b,c}$ and $J_n$ (`JoinFree`, `BenchmarkFree`), embedding edge checks (`FrozenPathJoin`, `IndependentHeadPad`, `OrdThreeMatch`, `RepairRootPad`), benchmark lower bound with uniform numerator $10$ (`BenchmarkLower`), weighted 4-clique sparsity, weighted Füredi pivot induction, Perron cut transfer, and coarse balanced max-cut (`SparseWeightedFour`, `FurediStable`, `PerronCutTransfer`, `CoarseCut`), uniform minimum degree, transversal cap, $2s$ edge bound for graphs free of $P_6$, linear edits $E + H = O(n)$, and bounded variance $V = O(1)$ (`SwitchMinDeg`, `TransversalProduct`, `PathSix`, `LinearStage`), bounded nested cutoffs, independent-head obstruction, matching-loss bound, and sharp signed-edit bound $E - H \le \frac{2}{3}n + o(n)$ (`FiniteCutoff`, `SingleBudget`, `OneOrdinaryClass`, `OrdHeadObstruction`, `OrdMatchingLoss`, `SharpOfOrdinary`, `SharpEdits`), coordinatewise Taylor square completion and asymptotic second moment $\liminf \sum_v u_v^2 \ge 2$ (`MomentEditTaylor`, `MomentLower`), two almost-universal hubs (`TwoHubs`), sequence-form complete-join repair allowing recoloring (`Repair`), non-strict secular balancing (`SecularFamily`, `BalanceJoin`), and sequence assembly (`ExtremalFamily`). |
| **Shipped Lean 4 modules outside `Main`'s closure** (4 files / 29 lines) | `Statements.lean`, `Lemmas/Init.lean`, `Lemmas/FiniteTransversalBound.lean`, and `Lemmas/SecularStep.lean` (proves single-step strict secular improvement `icoSecularStep`, not imported by `Main.lean`). |
| **Outside Lean 4 (paper and companion script)** | Uniform-threshold family-choice corollary for Theorem 1.1(2), strict secular uniqueness $\mathrm{SPEX}(n, I^{12}) = \lbrace J_n \rbrace$ in Corollary 1.2(1) via strict inequality in equation (5.2), comparison with $\mathrm{EX}(n, I^{12}) = \lbrace J_n \rbrace$ in Corollary 1.2(2) via Simonovits (1974, Theorem 1), alternative human proofs in Sections 3–5 (typical-triangle partition, diagonal cutoff $\ell_n$, and cut-orthogonal projection $P$), sharp residue-dependent numerator $9 + r$ in Lemma 2.2, full independence histogram $(1, 12, 36, 20, 0)$, and Figure 1(b) (reproducible via `make_hero.py`). |

## Verification Certificate

- **Lean toolchain:** `leanprover/lean4:v4.35.0`
- **Mathlib revision:** `56a005855ea17e0b0958f73ec801ae140b0a1679`
- **Configured comparator target:** `SpectralTuranIcosahedron.icosahedron_spectral_turan`
- **Axioms:** `propext`, `Classical.choice`, `Quot.sound` on both `SpectralTuranIcosahedron.icosahedron_spectral_turan` and `icoRepair` (zero `sorryAx`, zero `native_decide`, zero `Lean.ofReduceBool`)
- **`Challenge.lean` SHA-256:** `1c07e7ffd78efaefef780a4f0768ca7e53a76375d47f0d52465323ffc29217bd`
- **`src/Main.lean` SHA-256:** `d729bdc18717f4e667402aa66757ef26aa6c078b72d87c9aaf7b7b4c0532b00e`
- **Codebase size:** 90 `.lean` files / 3,641 lines under `src/` (86 active modules / 3,612 lines in the transitive import closure of `src/Main.lean`)
- **Build record:**
  - Default `lake build`: passes with 9,138 jobs, 0 errors (emits routine module-system and linter warnings).
  - `lake build Main`: passes with 9,134 jobs, 0 errors (emits routine warnings).
- **Archived comparator run (plain mode):**
  - `lake comparator` (exit code `0`, `Your solution is okay!`): accepted by both `nanoda` and `lean-default`. No paranoid-mode run is archived; see optional independent replay below.

## Reproduction Instructions

Each command below starts from this result-directory root (the directory containing `README.md`, `paper.tex`, and `lean/`).

### 1. Build and inspect axioms

From the result-directory root, with `elan` / `lake` installed (`leanprover/lean4:v4.35.0`):

```bash
cd lean
lake build
lake env lean --stdin <<'EOF'
import Main
#print axioms SpectralTuranIcosahedron.icosahedron_spectral_turan
EOF
```

### 2. Replay the challenge-vs-solution comparator

Requires Linux or WSL, the pinned toolchain `leanprover/lean4:v4.35.0`, and working `bubblewrap`. To replay the archived plain check from the result-directory root:

```bash
cd lean
export PATH="$(lean --print-prefix)/bin:$PATH"
lake comparator
```

For an optional independent paranoid-mode replay (distinct from the archived plain acceptance; pass no positional filename):

```bash
cd lean
export PATH="$(lean --print-prefix)/bin:$PATH"
lake comparator --paranoid
```

### 3. Re-run finite checks, regenerate Figure 1, and compile the LaTeX manuscript

From the result-directory root (install the pinned environment in [`../requirements.txt`](../requirements.txt) first):

```bash
python3 -m pip install -r ../requirements.txt
python3 make_hero.py
tectonic paper.tex
```
