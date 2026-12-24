# Evidence for the 26 endpoints in the pinned Clifford+T table

This table describes the [13 headline intervals in the original release](https://github.com/NousResearch/math-and-science/blob/0cd09ee741e400dbb8fa2f08b53485259d3eca32/primal_dual_clifford_t/README.md#L24-L39). A named target is a theorem listed in the original workspace's `comparator.json`. [replays.json](replays.json) records the exact names and fresh checker outcomes separately. Lower and upper bounds concern the row's stated fixed-signature model.

| Target | Lower endpoint and basis | Upper endpoint and basis |
|---|---|---|
| mod5_4 | 7, named starter6 lower bound | 7, named primal-records witness |
| tof_4 | 19, named starter6 lower bound | 19, named primal-records witness |
| GF(2²), comp2 | 16, named parametric concrete lower bound | 17, target list itself has length 17 |
| GF(2³), comp2 | 21, named parametric concrete lower bound | 29, target list itself has length 29 |
| GF(2⁴) | 30, named beyond-isotropy and parametric concrete lower bounds | 39, named primal-records witness |
| GF(2⁵) | 36, named beyond-isotropy and parametric concrete lower bounds | 59, named primal-records witness |
| GF(2⁶), comp1 | 44, named parametric concrete lower bound | 77, matching AlphaTensor-Quantum decomposition |
| GF(2⁹), comp1 | 63, universal theorem applied to this tensor after checking its hypotheses | 139, named primal-gf-extensions witness |
| GF(2¹⁰), comp1 | 70, universal theorem applied to this tensor after checking its hypotheses | 169, named primal-gf-extensions witness |
| ham15-low | 71, named starter6 lower bound | 73, named primal-records witness |
| hamming_15_high_block8 | 87, named dual-world-records lower bound | 95, named primal-records witness |
| qcla_mod_7_block2 | 90, named dual-world-records lower bound | 100, named primal-records witness |
| qcla_adder_10 | 101, named starter6 lower bound | 107, named primal-records witness |

Of the 26 endpoints, 21 have at least one named declaration in the six original configurations (11 lower and 10 upper). Two bounds each occur twice, for 23 declarations attaining these endpoints. The other four named theorems establish two weaker concrete bounds and two universal bounds. The remaining five follow from separate evidence. A new three-theorem Lean workspace has since proved the 17-, 29- and 77-column upper bounds explicitly. A separate two-theorem workspace now directly proves the degree-9 and degree-10 lower endpoints 63 and 70. Both supplemental workspaces passed the six distinct checkers, so each of these 26 historical numerical endpoints now has a concrete six-checker witness or lower-bound declaration. [New declarations and replay](https://github.com/NousResearch/math-and-science/pull/100)

- **Upper 17 and 29.** Use the entire frozen parity list as its own witness. Length is computed directly, and equality to itself in the signature predicate is reflexive. [Frozen target lists](../lean/pdc-dual-parametric-gf2k/Challenge.lean)
- **Upper 77.** The frozen degree-6 target has 150 columns. The 77 distinct nonzero 18-bit columns in the bundled `gf_2pow6_mult_comp1` solution give the identical symmetric trilinear tensor. An independent check compared all 1,140 sorted triples with repetition, which determines all 5,832 ordered entries. The archive's SHA-256 is `281de9162aeeacb9316d974e957e3a9810130f328749e2874e1981df7f16528b`. [Bundled archive](../benchmarks/atq/multiplication_finite_fields_no_gadgets.npz) · [Original AlphaTensor-Quantum source](https://github.com/google-deepmind/alphatensor_quantum/blob/3def81a2a42666416a4a8041eea6e1bc98bc8e9f/decompositions/multiplication_finite_fields_no_gadgets.npz)
- **Lower 63 and 70.** In the frozen degree-9 and degree-10 tensors all entries outside the tripartite pattern vanish. All 511 and 1,023 nonzero left contractions, respectively, have full binary rank. Thus multiplication has no nonzero zero-divisor pair and the checked universal bound gives $7k$. PR #100 supplies both concrete corollaries. The Linux strict comparator exported both corollaries from the independent Challenge and Solution, and all six checkers accepted (exit 0, 4,615.31 s). [Universal theorem](../lean/pdc-dual-parametric-gf2k/Challenge.lean) · [Frozen targets](../lean/pdc-primal-gf-extensions/Challenge.lean)

Separate proposals tighten several of these mathematical bounds. This inventory preserves the values against which the six original configurations were authored. [GF(4) exact count](https://github.com/NousResearch/math-and-science/pull/86) · [Shadow lower bounds](https://github.com/NousResearch/math-and-science/pull/97) · [Transported 157-column witness](https://github.com/NousResearch/math-and-science/pull/99)
