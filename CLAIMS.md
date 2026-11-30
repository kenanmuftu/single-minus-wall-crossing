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
| T6 | Symmetrized Poincaré polynomial = Block–Göttsche refined tropical count = q-deformed double copy | C3 ([docs/gluons.md](docs/gluons.md) §5a: the double copy is the quantum-torus image of T13's free coefficient, then Reineke's Harder–Narasimhan system; written review by an independent agent, fixes applied), C1 (n ≤ 7; three values of t at n = 7) | P1: polynomial = refined tropical count is known mathematics (Reineke; Filippini–Stoppa; Bousseau). Double-copy part: P0 | `test_T6_*` (three tests); task T-03 (solved); review: `contrib/claude/T-03/REVIEW.md` |

## Any number of incoming gravitons (any signs of ω)
Proofs: [docs/several-incoming.md](docs/several-incoming.md).

| ID | Claim | Status | Prior art | Evidence |
|---|---|---|---|---|
| T7 | M_n = tropical count = Kontsevich–Soibelman coefficient of the ray of P for the n−1 lines ℝ·λ̃_a pointing in **all** directions, in every generic configuration. Hence M_n ≥ 0 everywhere | C3 (proof; independent agent review, gaps fixed), C2, C1 | Amplitude statement: P0 (searched 29 Nov; see PRIOR_ART.md). Tropical count = coefficient: P2 (Gross–Pandharipande–Siebert, Thm 2.8) | `test_T7`; `tools/check_formula.py contrib/claude/T-02/candidate.py`: PASS in all three regions, n = 4–6 (100 points each) and n = 7–8 (surrounding, 30 each); scratch runs n = 4–9; independent agent: 338 surrounding + 203 half-plane points, k = 3–7, literal B11 |
| T8 | Half-plane reduction: if the plus legs lie in an open half-plane, whatever the signs of ω, then M_n = V̄ and every one-incoming result holds | C3, C1 | P0 (B11 is SL₂(ℝ)-invariant, and under GL₂(ℝ) it scales by \|det g\|^(n−2); a short observation) | `test_T8`, `test_gl2_scaling`; 468/468 half-plane points; GL₂ scaling 180/180, n = 4–6 |
| T9 | Flow decomposition: F(S; θ) = Σ_{π⊢S} χ_θ(Q_π) ∏_B A(B) is the wall function of class S at **every** stability θ; B11 is F(L; θ₊), and the nested retarded vertices make F vanish at the attractor point θ₋ | C3, C2, C1 | P1: the shape of the Manschot–Pioline–Sen Coulomb branch formula, here with the potential-free abelian index | `test_T9`; about 2,000 random (S, offsets, x), n = 4–7; independent agent: Lemma 2 600/600, Prop. 4 693/693 |
| T10 | Refined version: replacing V̄, V in the resummed B11 by symmetrized potential-free point counts χ_t (E-polynomials; Poincaré polynomials only for acyclic block quivers), with the same recursion for A, gives the Block–Göttsche refined tropical count, in every configuration (integer λ̃) | C3 (Theorem 3 in [docs/several-incoming.md](docs/several-incoming.md): a refined jump rule for the combinatorial point counts, then the induction of Theorem 2; independent review: sound, minor gaps fixed), C2, C1 | P1: refined tropical count = refined scattering coefficient is known (Filippini–Stoppa; Bousseau) | `test_T10_*` (three tests); 118/118 points, n = 4–6; the jump rule directly at 1,668 crossings; independent agent: 3,000 crossings, 7,694 points for Proposition R4, 450 points for Theorem 3 |
| T18 | Positivity in every configuration: M_n ≥ max over binary trees T of ∏_v |[m_left m_right]| > 0 (≥ 1 for integer kinematics); refined: M_n(t) is a nonzero Laurent polynomial, invariant under t → 1/t, with nonnegative coefficients. At n = 4 the bound is an equality (Jacobi identity) | C3 (Corollary P in [docs/several-incoming.md](docs/several-incoming.md): realize any tree by choosing offsets, then offset-independence, T7; independent agent: sound), C2, C1 | P0 for the bound; positivity of tropical multiplicities is standard | `test_T18_positivity_lower_bound`; 225 points, n = 4–6; independent agent: 1,452 (point, tree) pairs, n = 4–7 |

## The Lw₁₊∞ connection
Write-up: [docs/lw-infinity.md](docs/lw-infinity.md).

| ID | Claim | Status | Prior art | Evidence |
|---|---|---|---|---|
| T11 | GLSSW's Lw₁₊∞ Ward identity (their eq. 22, which they assumed) holds for the amplitude in **every** generic configuration whenever scaling the inserted leg to zero crosses no wall. Each half (the sum over [s i] > 0, resp. < 0) equals M separately; eq. 22 is their average | C3 (proof from T7; independent agent review, gaps fixed), C2, C1 | P1: eq. 22 is GLSSW's (assumed; checked in the decay region). The two-halves form: P2, implicit in GLSSW App. C (decay region) and derived for GLMS's index in any chamber (arXiv:2608.25239 §7, string-web wall crossing). New here: a proof for the amplitude itself in every chamber (P0, searched 29 Nov) | `test_T11`; 264 + 185 + 75 soft points, n = 4–7, every region type; independent agent: 1,910/1,910 |
| T12 | In half-collinear kinematics the plane-wave Hamiltonians e^{i[μλ̃]} on the single twistor fibre satisfy {e_a, e_b} ∝ [ab] e_{a+b}: the Lie algebra of the tropical vertex group, so T7's coefficient lives in (the half-collinear restriction of) Lw₁₊∞ | C3 (elementary; an interpretation) | P1: both algebras are standard (Adamo–Mason–Sharma; Gross–Pandharipande–Siebert). The identification for these amplitudes: P0 | docs §1 |

## Gluons
Write-up: [docs/gluons.md](docs/gluons.md).

| ID | Claim | Status | Prior art | Evidence |
|---|---|---|---|---|
| T13 | Put a free letter T_a on each plus leg and complete the lines ℝλ̃_a in the current algebra Lie(T) ⊗ ℂ[ℝ²], [x e_u, y e_v] = [x, y] e_{u+v}. The coefficient of every word w in the outgoing coefficient C_L is the colour-ordered single-minus gluon amplitude A(reverse(w), n) of GLSSW's gluon recursion, in **every** generic configuration (any signs of ω). Equivalently: the colour-dressed amplitude is a free wall-crossing coefficient, and each colour-ordered amplitude is an ordered tropical count | C3 (proof along T7's steps: gluon resummation, free jump rule, local commutator scattering, deformed-diagram induction; independent agent review: sound, five minor gaps fixed), C2, C1 | P0 (searched 29 Nov). P1 context: GLSSW gluon paper (recursion; expect S-algebra covariance); Guevara 2610.10673 (chamber constancy, jump ±A_L A_R, knot state sum) | `test_T13_*`; `tools/check_gluons.py` (387 points, n = 4–8, 107,280 orderings); `contrib/claude/T-07/check.py` (300 points, 11,460 orderings); independent agent: 1,400 points, 146,860 orderings, n = 3–7, plus every proof step |
| T14 | Naturality: under T_a ↦ e_{λ̃_a} in the Poisson algebra, C_L maps to the graviton amplitude, so M_n = Σ_σ A(x,σ,n) ∏_j [P_j λ̃_{σ_j}] (DDM double copy) in every chamber | C3 (from T13 + T7 + functoriality of consistent completion), C2, C1 | P2: the DDM double copy for self-dual theories, applied to half-collinear amplitudes, is Serrani–Skvortsov (arXiv:2604.24873, §4; four-point check). New here: the derivation as the image of a single free wall-crossing coefficient | `test_T14_double_copy_all_kinematics`; `tools/check_gluons.py` (387 points); independent agent: 813 points, n = 4–7, four computations agreeing |
| T15 | With the quantum torus, [e_u, e_v] = [det(u,v)]_q e_{u+v}, the same image is the Block–Göttsche refined count, i.e. T10's refined amplitude, in every chamber: the q-deformed double copy (T6) holds in all kinematics once the general gluon amplitude is used | C3 (T13 + naturality + refined tropical vertex), C2, C1 | P1: refined tropical vertex (Filippini–Stoppa, Bousseau). The q-double copy outside one-incoming kinematics: P0 | `test_T15_refined_double_copy_all_kinematics`; `tools/check_gluons.py` (330 points, n = 4–6); independent agent: 180 points vs two direct quantum-torus completions |

## GLMS's matrix-theory index
Write-up: [docs/glms-index.md](docs/glms-index.md). "GLMS's rules" are: the index changes only where a web junction meets a D3-brane; there it jumps by the primitive wall-crossing formula; it is 0 where no classical web exists; and a single primitive string has index 1. GLMS assume these rules for their problem; we do not derive them.

| ID | Claim | Status | Prior art | Evidence |
|---|---|---|---|---|
| T16 | GLMS's index, computed by their rules, equals M_n at their star configuration in **every** generic configuration (any signs of ω). With the plus-leg branes star-like and the minus-leg brane at x on its line, the index is T9's F(L; θ(x)), θ_a(x) = det(λ̃_a, p_a − x). The path that moves only the minus-leg brane meets only primitive constituents, so GLMS's assumption that composite charges are primitive (their footnote 6) is not needed. By parity it cannot hold for all composites once n ≥ 4 | C3, conditional on GLMS's rules (it shows what the rules force, not that they are consistent; independent agent review: sound with gaps, all fixed), C2, C1 | P1: the rules are GLMS's and Sen's (arXiv:1203.4889); string webs as tropical curves is known geometry (Ray, arXiv:0804.1870). The index as a tropical web count, its equality with M_n outside the decay chamber, and the T9 reading: P0 (searched 30 Nov) | `test_T16_*` (five tests); `tools/check_glms_index.py` (n = 3–7: 476 points, 2,856 brane positions); independent agent: 792/792 star configurations, n = 4–7, plus 2,712 positions (`contrib/claude/O2/`) |
| T17 | Refined: assuming also Sen's motivic primitive rule (jumps [m]_t) for GLMS's refined index, the index at the star is the Block–Göttsche refined count, hence T15's refined double copy and T10's refined amplitude | C3, conditional as stated (the T10 link is now proved too), C2 | P1: Sen gives the motivic rule and computes examples. The identification: P0 | `test_T16_refined_index_at_star`; `tools/check_glms_index.py` (676 checks, n = 3–6); independent agent: 204 checks |

## Open
| ID | Claim | Status | Notes |
|---|---|---|---|
| O1 | Several incoming gravitons: M_n = tropical count | **Resolved by T7** (29 Nov) | Kept for the record. The naive quiver Euler characteristic V̄ fails exactly in the surrounding configurations (0/342 sampled) |
| O2 | GLMS's physical index equals the quiver Euler characteristic in every one-incoming chamber | **Resolved by T16** (30 Nov), conditional on GLMS's own wall-crossing rules, and in every configuration, not only one-incoming ones | What remains is the physics of those rules for GLMS's 1+1-dimensional problem, which GLMS assume |
| O6 | At **every** generic D3 configuration, the leading coefficient of GLMS's index is the weighted count of string webs with ends on the D3-branes | C1 (GLMS's rules with every brane moving, strings of composite charge counted 1, agree with the web count at every tested point, n = 3–7) | Away from star-like positions the computation can need strings of non-primitive charge. Sen's examples (Stern–Yi networks, his Example 2) give exactly the tropical multiplicities there |
| O3 | M_n ≥ 1 in surrounding configurations (some tropical curve always exists) | **Resolved by T18** (30 Nov) | Every binary tree is realized as a curve for suitable offsets, and the count does not depend on the offsets |
| O5 | GLSSW's soft bootstrap (Ward identity + analyticity in chambers) does not reach every chamber | C1, C2 (straight single-leg soft paths, whole-path check; `tools/soft_reachability.py`): surrounding points reachable 13/22 at n = 5, 3/17 at n = 6, 0/7 at n = 7; independent agent agrees | Open: can some other soft path reach them? Either way, T7 determines M there |
| O4 | Refined version in all kinematics | **Resolved by T10** (C3) | The q-deformed double copy (T6) failed at surrounding points (12/36) only because the one-incoming gluon formula was used outside its region. With GLSSW's general gluon recursion it holds everywhere: **T15** |

C4 entries cover only the arithmetic steps. The graph-theoretic steps are still informal (task T-04); see `lean/README.md`.

"Independent agent" means a separate Claude instance that wrote its own code from the definitions. It is an AI check, not a human one.
