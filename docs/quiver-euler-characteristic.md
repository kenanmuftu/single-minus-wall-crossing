# Single-minus graviton amplitudes as Euler characteristics of quiver moduli (28 Nov 2026)

**Status.** Proof sketch assembled from standard results plus one short lemma, with every step checked numerically in exact arithmetic. It covers one-incoming ("decay") kinematics in **every** chamber. Several incoming gravitons are not covered.

**Independent verification (29 Nov).** A separate agent re-derived everything with its own code and found no counterexample and no gap in the proof.
- *Lemma.* Tested for m = 2–8 blocks, entries up to 10⁹, and slopes within 10⁻¹² of each other. A mixed-sign control confirmed the code is not trivially zero. It also gave a second proof, using the block of maximal slope.
- *M = V̄.* Holds at 274/274 points with GLSSW's eqs. 28–33 coded literally.
- *χ = V̄.* χ was computed four ways: Reineke's resolution formula, a separate Harder–Narasimhan point count, brute-force F₂/F₃ counts, and flow-polytope vertex counts. About 6,300 samples for k = 2–8 covering every chamber type, with no mismatch.

No human expert has reviewed it.

## Summary
In one-incoming half-collinear kinematics, the GLSSW single-minus graviton amplitude M_n (arXiv:2603.04330, eq. B11) has three equivalent forms:
1. **One spanning-tree sum, in every chamber.** M_n = V̄(λ̃₁, …, λ̃ₙ₋₁). GLSSW derive this only in the chamber R_{n,n−1} (their eq. 44).
2. **An Euler characteristic.** V̄ is the Euler characteristic of the moduli space of stable thin representations of an abelian quiver built from the kinematics, by torus localization.
3. **A wall-crossing coefficient.** By Reineke's factorization theorem, M_n equals the Kontsevich–Soibelman coefficient (`smwc.ks`). By Gross–Pandharipande–Siebert it is also the tropical count.

Consequences:
- The identities KS coefficient = amplitude and tropical count = amplitude, previously checked only numerically, become theorems in one-incoming kinematics.
- M_n > 0 in every such chamber.
- In GLMS's chamber the formula reproduces their index ∏ m_a, and it predicts a refined (Poincaré-polynomial) index everywhere.

## Setup
- Legs 1…n−1 have plus helicity and are outgoing: λ̃_a = ω_a(1, z̃_a) with ω_a > 0. Leg n has minus helicity, and λ̃_n = −P with P = Σ_{a<n} λ̃_a.
- Bracket: [ab] = ω_a ω_b (z̃_a − z̃_b). In GLMS variables, [ab] = −μ⟨Γ_a, Γ_b⟩.
- For a set X, p_X is the sum of its momenta and z̃_X the ω-weighted mean of its z̃'s.
- Kinematics are generic: no two disjoint subset sums are parallel.
- GLSSW's vertices for blocks b₁…b_m are sums over Cayley trees T, with A_e ∋ u and B_e ∋ v the two sides of edge e = (u, v):
  - V = Σ_T ∏_e |[uv]| Θ(−[A_e, B_e]/[uv]) ("retarded"; [A_e, B_e] means [p_{A_e}, p_{B_e}]);
  - V̄ is the same with +[A_e, B_e]/[uv] inside Θ ("advanced").
  - In B11 every internal vertex carries −V of its children, and the root carries −(V − V̄).
- **Quiver Q.**
  - Vertices are 1…n−1, with a_ij = max([ij], 0) arrows i → j, i.e. arrows run from higher z̃ to lower z̃.
  - Dimension vector (1,…,1) and stability θ_i = [i, P] ∝ z̃_i − z̃_P, so Σθ_i = 0.
  - A representation is stable iff θ(U) < 0 for every proper nonzero subrepresentation U.
  - M_Q is the moduli space of stable representations.

## Statements and proofs
**Lemma (retarded vertices vanish on outgoing data).** If every block has ω > 0, then V = 0 for any m ≥ 2, in any chamber.
- Proof. Let ℓ be the block with the lowest z̃. In a Cayley tree T, let D₁…D_p be the components of T∖{ℓ}, joined to ℓ by edges (u_j, ℓ).
- Since [u_j ℓ] > 0, the retarded factor of edge (u_j, ℓ) is nonzero only if [D_j, P] < 0, i.e. z̃_{D_j} < z̃_P.
- But z̃_P is a positive-weight average of z̃_ℓ and the z̃_{D_j}, and z̃_ℓ < z̃_P too. An average cannot exceed all of its terms, so some factor vanishes. ∎
- Lean: the arithmetic core of this proof, and the sign rule for the step function, are machine-checked in `lean/` (`lemma_L1`, `retarded_edge_iff`). The tree decomposition at ℓ is not yet formalized.
- GLSSW prove this only inside R_{n,n−1} (eq. 40), via a "tree weighted-variance identity" they do not derive. Their argument uses only ω > 0, so the extension to all chambers is essentially implicit in their paper; we state and prove it.

**Corollary 1.** In one-incoming kinematics, M_n = V̄(λ̃₁,…,λ̃ₙ₋₁) in every chamber.
- Every internal vertex of B11 carries −V of outgoing blocks, which is 0, so only the star tree survives: −(V − V̄) = V̄. ∎
- Explicitly: M_n = Σ_T ∏_{(u,v)∈T} |[uv]| · ∏_e 1[the endpoint of e with larger z̃ lies on the side X of e with z̃_X > z̃_P].
- This is manifestly ≥ 0.

**Proposition 2.** V̄ = χ(M_Q).
- M_Q is a GIT quotient of C^{arrows} by (C*)^{vertices}/C*, a smooth projective toric variety: θ is generic, the dimension vector is thin, and Q is acyclic. Its dimension is Σ_{a<b}|[ab]| − (n−2).
- The fixed points of the residual torus are the stable "tree modules": the support is a spanning tree of the complete graph, with one of the |[uv]| parallel arrows chosen on each edge (Weist, arXiv:0903.5442; Reineke, math/0509361).
  - The torus must be the full arrow torus (C*)^{#arrows}, which scales parallel arrows independently. A point is fixed iff its support contains no undirected cycle, and two parallel arrows count as a cycle.
  - A stable representation has connected, spanning support, so a fixed stable point is exactly one spanning tree with one chosen arrow per edge.
  - χ(M) = χ(M^T) holds for any algebraic torus action, so this count needs neither smoothness nor projectivity.
- **A tree module is stable iff, for every edge, the side its arrow points into has θ < 0.**
  - That side is a subrepresentation, so the condition is necessary.
  - Conversely, the complement of any subrepresentation splits into tree components. Each is cut off by edges pointing out of it, so its θ is a sum of edge-side values, each positive.
- This edge condition is exactly the advanced step function Θ([A_e, P]/[uv]) = 1. Counting fixed points gives χ(M_Q) = V̄. ∎
- *Prior art for the combinatorial half.* J. Kehoe (with OpenAI Codex) already shows that each GLSSW vertex is a weighted sum of directed spanning trees whose open root cone contains the netflow vector x_i = [q_i, Q], with walls in the resonance arrangement. That is "Half-collinear graviton vertices as weighted root-cone enumerators", github.com/jimpeebles/graviton-root-cones, v0.3.0, 9 Aug 2026, with a Lean-checked core and no human review.
  - Their root-cone (positive-flow) condition is the stability condition for tree modules above.
  - Their resonance-arrangement chambers are the stability chambers of the thin quiver.
  - Credit them for the tree/flow form. What is ours is the quiver-moduli identification and what follows from it.
- *Elementary second proof, by counting points.* Stability depends only on the pattern E of vertex pairs that carry at least one nonzero arrow.
  - So #M_Q(F_q) = Σ_{stable E} ∏_{e∈E}(q^{a_e} − 1)/(q − 1)^{n−2} = Σ_{stable E} (q − 1)^{|E|−(n−2)} ∏_{e∈E} [a_e]_q.
  - A stable pattern is connected, so |E| ≥ n − 2. At q = 1 only spanning-tree patterns survive, which gives P(1) = V̄.
  - For this polynomial-count variety, P(1) = χ(M_Q). No torus action is needed.

**Corollary 3 (wall-crossing and tropical forms).**
- Reineke's factorization theorem (arXiv:0804.3214; see also 0903.0261 and Gross–Pandharipande 0909.5153) applies to the Poisson torus of Q, whose bracket is the antisymmetrized Euler form, det(λ̃_a, λ̃_b).
- The theorem identifies χ(M_Q) with the t₁⋯tₙ₋₁ coefficient on the ray of P in the ordered-product factorization of ∏_a exp(t_a e_{λ̃_a}). That coefficient is our Kontsevich–Soibelman coefficient, so **M_n = KS coefficient in every one-incoming chamber**.
- By Gross–Pandharipande–Siebert (0902.0779) the same coefficient is the tropical count with Mikhalkin multiplicities. This proves the tropical-count conjecture in this kinematics.

**Corollary 4 (positivity).**
- The representation with all arrows nonzero is stable. Its subrepresentations are exactly the sets of the r lowest-z̃ legs, whose weighted mean lies below z̃_P.
- So M_Q ≠ ∅ and M_n = χ(M_Q) ≥ 1 for integer kinematics; M_n > 0 for generic real kinematics.
- GLSSW prove non-vanishing only in R_{n,n−1}.

**GLMS's chamber.**
- In R_{n,n−1} only leg n−1 has θ > 0. A representation is therefore stable iff every vertex can be reached from n−1 along nonzero arrows.
- Work down in z̃. Vertex a is reachable iff at least one of the m_a = Σ_{b>a}[ba] arrows coming into it from above is nonzero, which gives (q^{m_a} − 1) choices.
- Hence #M_Q(F_q) = ∏_a (q^{m_a} − 1)/(q − 1)^{n−2} = ∏_{a=1}^{n−2} [m_a]_q.
- At q = 1 this is GLMS's index (5.12), ∏_a m_a, and the refined product is proved too (it also matched numerically).

## Numerical checks (exact rational arithmetic)
| Check | n | Points | Result |
|---|---|---|---|
| V = 0 for outgoing blocks | m = 2–7 blocks | up to 935 | never nonzero |
| B11 = V̄ (Corollary 1) | 4–7 | 115 | all equal |
| V̄ = χ(M_Q), χ from Reineke's Harder–Narasimhan point count over F_q (no trees, no KS) | 4–8 | 121 | all equal |
| Exact F_q point count by support pattern = Harder–Narasimhan polynomial at q = 2, 3, 5, 7; its q → 1 limit = V̄ | 4–6 | 28 | all equal |
| χ(M_Q) = KS coefficient | 4–7 | 115 | all equal |
| = GLMS closed form (5.12) in R_{n,n−1} | 4–8 | 96 | all equal |
| M_n > 0 (small, wide-range and nearly-parallel samples) | 4–7 | 3,360 | no zero or negative value |
| Poincaré polynomial P(q) palindromic with positive coefficients | 4–7 | 88 | all |
| P(q) = ∏ [m_a]_q in R_{n,n−1} (now also proved) | 4–5 | 23 | all |
| Symmetrized P = Block–Göttsche refined tropical count = q-deformed double copy (`smwc.gluon.ddm_q`) (t = 2, 3, 5/2) | 4–6 | 13 | all |

The equality P(q) = refined tropical count is expected from known results (Reineke–Weist arXiv:1103.5283; Filippini–Stoppa 1212.4976; Bousseau's quantum tropical vertex). The match with the q-deformed double copy is a numerical observation only.

## What it means for GLMS (arXiv:2608.25239)
- Their conjecture is that the index equals the amplitude in more general chambers. On the wall-crossing side this is now settled for one-incoming kinematics: the amplitude is the KS coefficient in every chamber.
- So their index equals the amplitude everywhere in this kinematics, provided it obeys the standard wall-crossing formula along any path from the concurrent-lines configuration, where the index is 0. They already make that assumption in their chamber.
- Physically, the natural reading is that their string-web states are governed by abelian quiver quantum mechanics: one node per D3-brane, with ⟨Γ_a, Γ_b⟩ bifundamentals. M_n is then χ of its Higgs-branch moduli space.
- They use no quiver language, so this identification is for them to confirm.
- **Prediction.** Sen's spin-refined index B(ν, y), which GLMS mention but don't develop, should equal y^{−dim} P(y²). In R_{n,n−1} that is ∏_a [m_a]_y. This is a prediction, not a check.

## Not covered
- **Several incoming gravitons** (mixed signs of ω among the plus legs). The lemma fails there and B11's nested terms survive.
  - A probe at 46 points (n = 4–6): B11 equals the tropical count at all 46.
  - B11 equals the naive quiver χ only at the 26 points where the retarded vertex vanishes.
  - So the tropical/wall-crossing form seems to persist there, but the quiver reading needs changing, probably to quivers with oriented cycles. We have not attempted this.
  - From n = 5 the nested terms are genuinely needed: B11 ≠ V̄ − V at about half of 33 points.
  - The retarded vertices then look like attractor-side invariants of sub-blocks, which suggests a flow-tree / Coulomb-branch structure (Manschot–Pioline–Sen; Alexandrov–Pioline). This is a lead only.
- **Dependence on GLSSW.** We take GLSSW's B11 as the amplitude.
- **Literature.** None of GLSSW, GLMS, or "Gluons and Knots" (arXiv:2610.10673) mentions quivers or Euler characteristics, and only GLMS cite Kontsevich–Soibelman. Neither our searches nor the verifier's found a prior statement of this identification.
  - It sits close to GLMS. They identify the amplitude with Sen's index for string networks with the same charges and pairing. In the standard Denef / Manschot–Pioline–Sen picture, such indices are Euler characteristics of abelian quiver moduli.
  - So what is new is mainly the proof that the amplitude side equals this invariant in every chamber, which removes GLMS's expected "delicate cancellations" there. The ingredients are standard, and an expert may regard the assembly as immediate.
  - **Kehoe's root-cone paper** (GitHub, Aug 2026; see Proposition 2) has the spanning-tree / positive-flow form of the vertices. It has no quivers, Euler characteristics, tropical or KS language, BPS/GLMS link, or positivity claim. Its own open question "relate chamber adjacency to wall-crossing identities" is what the quiver dictionary answers in one-incoming kinematics.
  - A deep-research novelty check (29 Nov) found the quiver/Euler-characteristic, KS/tropical, all-chamber positivity and refined claims nowhere. It confirmed the lemma is essentially implicit in GLSSW and the all-chamber statement is a GLMS conjecture. INSPIRE lists 16 papers citing GLSSW; none is related by title.

## References
- **Amplitudes and physics.**
  - GLSSW, arXiv:2603.04330.
  - GLMS, arXiv:2608.25239.
- **Quiver moduli.**
  - L. Hille, "Toric quiver varieties" (1998).
  - M. Reineke, "The Harder–Narasimhan system in quantum groups and cohomology of quiver moduli", Invent. Math. 152 (2003).
  - M. Reineke, "Localization in quiver moduli", arXiv:math/0509361.
  - T. Weist, "Localization in quiver moduli spaces", arXiv:0903.5442.
- **Wall-crossing and the tropical vertex.**
  - M. Reineke, "Poisson automorphisms and quiver moduli", arXiv:0804.3214.
  - M. Reineke, arXiv:0903.0261.
  - M. Gross, R. Pandharipande, arXiv:0909.5153.
  - M. Gross, R. Pandharipande, B. Siebert, arXiv:0902.0779.
  - M. Kontsevich, Y. Soibelman, arXiv:0811.2435.
- **Refined counts.**
  - M. Reineke, T. Weist, arXiv:1103.5283.
  - S. Filippini, J. Stoppa, arXiv:1212.4976.
  - P. Bousseau, "The quantum tropical vertex".

Code: `src/smwc/` (library) and `tests/test_claims.py` (one check per claim). Reference values: `data/reference_values.json`. Status of each claim: `CLAIMS.md`.
