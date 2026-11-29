# Claims ledger

Every statement this project makes lives here. A status may be raised only through a pull request that adds the evidence the level requires (see [CONTRIBUTING.md](CONTRIBUTING.md)).

## Status scale
| Level | Meaning |
|---|---|
| C0 | Conjecture: stated, not checked |
| C1 | Checked: an exact-arithmetic script in this repo (`tests/` or `tools/`) passes |
| C2 | Independently checked: code written without reading this repo's code agrees with C1 |
| C3 | Proved: a complete argument in `docs/`, with every step justified or cited |
| C4 | Machine-checked: Lean proof, with the statement audited against `docs/` |
| C5 | Expert-reviewed: a named human expert in the field has reviewed it |

**Prior-art tags.** P? = not searched. P0 = searched, nothing found (see PRIOR_ART.md). P1 = partly known (credit given). P2 = known (cite it; it is not ours).

## One incoming graviton (all n−1 plus legs outgoing, ω > 0)
| ID | Claim | Status | Prior art | Evidence |
|---|---|---|---|---|
| L1 | The retarded GLSSW vertex V vanishes whenever all blocks have ω > 0, in every chamber | C3, C2, C1; arithmetic core C4 (`lean/`) | P1: implicit in GLSSW eqs. 40–42 (stated there for one chamber) | docs, Lemma; `test_L1`; independent agent: m = 2–8, entries up to 10⁹ |
| T1 | M_n = V̄, a single spanning-tree sum, in every chamber | C3, C2, C1 | P1: GLSSW eq. 44, one chamber only | `test_T1`; independent agent: 274/274 with GLSSW eqs. 28–33 coded literally |
| T2 | V̄ = Euler characteristic of the moduli space of thin stable representations of the bracket quiver, θ_i = [i, P] | C3 (two proofs), C2, C1; arithmetic of the stability criterion C4 | P1: Kehoe's root cones give the tree/flow form; the quiver identification is P0 | `test_T2`; independent agent: 4 methods, about 6,300 samples, k = 2–8 |
| T3 | M_n = Kontsevich–Soibelman / tropical-vertex coefficient = tropical count, in every chamber | C3 (via Reineke, GPS), C1; tropical side C2 | P0 | `test_T3`; earlier project runs |
| T4 | M_n > 0 in every chamber (≥ 1 for integer kinematics) | C3, C1 | P0 | `test_T4`; 3,360-point scan |
| T5 | In GLMS's decay chamber, χ = ∏ m_a (their eq. 5.12) and P(q) = ∏ [m_a]_q | C3, C1 | χ: P2 (GLMS). Refined product: P0 | `test_T5` |
| T6 | Symmetrized Poincaré polynomial = Block–Göttsche refined tropical count = q-deformed double copy | C1 (n ≤ 6, three values of t) | P1: polynomial = refined tropical count is known mathematics. Double-copy part: P0 | `test_T6`; task T-03 |

## Open
| ID | Claim | Status | Notes |
|---|---|---|---|
| O1 | Several incoming gravitons: M_n = tropical count | C1 (46/46 points, n = 4–6, plus earlier project runs) | The naive quiver Euler characteristic fails here. Task T-02 |
| O2 | GLMS's physical index equals the quiver Euler characteristic in every one-incoming chamber | C0 | This is the physics step. It holds if their index follows the standard wall-crossing formula. GLMS conjecture it |

C4 entries cover only the arithmetic steps. The graph-theoretic steps are still informal (task T-04); see `lean/README.md`.

"Independent agent" means a separate Claude instance that wrote its own code from the definitions. It is an AI check, not a human one.
