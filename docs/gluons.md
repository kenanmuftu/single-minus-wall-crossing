# Gluons: the colour-dressed single-minus amplitude is a free wall-crossing coefficient (29–30 Nov 2026)

**Status.**
- Claim T13 has a proof built on the same steps as T7 (docs/several-incoming.md), with exact checks for n = 3–8 in every configuration type.
- T14 and T15 follow from T13 by naturality, and are checked numerically.
- No human expert has reviewed any of it. An independent re-check is under way (see the end of this document).

## Summary
GLSSW's gluon paper (arXiv:2602.12176) gives a recursion for the colour-ordered single-minus gluon amplitude in all half-collinear kinematics (their eqs. 18–22 and B11), and a closed form in the one-incoming region R₁ (eq. 39). Guevara (arXiv:2610.10673) showed that the amplitude is constant in chambers, that it jumps by ±A_L A_R at walls, and that it has a knot-theoretic state sum.

What this document adds:
1. **T13 (main).** Put a free generator T_a (a "colour") on each plus leg. Take the consistent completion of the lines ℝλ̃_a in the current algebra Lie(T) ⊗ ℂ[ℝ²], with [x e_u, y e_v] = [x, y] e_{u+v}. Its coefficient C_L on the ray of P is a Lie polynomial. **The coefficient of each word in C_L is a colour-ordered amplitude**, in every chamber and for any signs of ω. So the colour-dressed amplitude is a wall-crossing coefficient of the free current algebra: the "S-algebra" restricted to one twistor fibre.
2. **T14 (double copy, by naturality).** Wall-crossing is functorial in the Lie algebra. Mapping T_a ↦ e_{λ̃_a} into the Poisson algebra of T7 sends the gluon coefficient to the graviton one. Hence the DDM double copy M_n = Σ_σ A(x,σ,n) ∏_j [P_j λ̃_{σ_j}] holds in every chamber.
   - The double copy itself is known: Serrani–Skvortsov (arXiv:2604.24873) derive it for all self-dual theories from the DDM decomposition and check it at four points in half-collinear kinematics.
   - Here it appears as a corollary of T13 and T7, with a structural reason: colour and kinematics enter only through the Lie algebra of the same scattering diagram.
3. **T15 (refined double copy in all kinematics).** Mapping into the quantum torus instead gives the Block–Göttsche refined count, i.e. T10's refined amplitude, in every chamber.
   - This **resolves the failure recorded under O4** (12/36 surrounding points). That check used GLSSW's one-incoming gluon formula outside its region. With the general gluon amplitude, the q-deformed double copy holds at every tested point.
4. **T-07 deliverable.** The theorem gives a formula for each colour-ordered amplitude as an **ordered tropical count**. Each tropical curve contributes ±1 to the colour orders that read it as a planar tree, and 0 to the others. See `contrib/claude/T-07/`.

## 1. The gluon formula (GLSSW gluon paper, minus leg last)
- **Legs.** Plus legs L = {1, …, k} with λ̃_a ∈ ℝ², minus leg n = k+1 with λ̃_n = −P. Kinematics are generic as in T7.
- **Words and blocks.** A word is an ordering of a set of legs. A composition of a word cuts it into consecutive blocks b₁, …, b_m, with momenta m_{b} = Σ_{a∈b} λ̃_a.
- **Vertices** (their eq. 20):
  V(b₁…b_m) = ∏_{j=1}^{m−1} sg[b_j b_{j+1}] · Θ(−[b_{≤j}, b_{>j}] / [b_j b_{j+1}]).
  V̄ is the same with +. V = V̄ = 1 for a single block.
- **Preamplitudes** (their eqs. 18–19, compositions in place of their ordered partitions): Ā(w) = 1 for |w| = 1, 0 for |w| = 2, and otherwise
  Ā(w) = −Σ_{π ⊢ w, |π| ≥ 2} V(π) ∏_{B∈π} Ā(B).
- **Amplitude** (their eq. B11, minus leg last):
  A(w, n) = −Σ_{π ⊢ w} (V − V̄)(π) ∏_{B∈π} Ā(B).
- **Code.** `smwc.colour.gluon_general(order, lt)`. In R₁ it equals their closed form (eq. 39), i.e. `smwc.gluon.gluon_amplitude` (test `test_gluon_general_matches_one_incoming_formula`).
- **Sub-configurations.** For S ⊆ L, A_S(w) denotes the same formula for the plus legs in S, with minus leg −m_S.

## 2. The free scattering diagram
- **Lie algebra.** h = Lie(T₁, …, T_k) ⊗ ℂ[ℝ²], with [x e_u, y e_v] = [x, y] e_{u+v}. We work multilinearly: each letter appears at most once.
  - Equivalently, compute in the tensor algebra: (x e_u)(y e_v) = xy e_{u+v}, and since the e's only record charges they can be dropped.
  - For a physicist: T_a is the colour generator and e_u the plane wave e^{i[μ u]} on the twistor fibre. h is the current algebra g ⊗ (functions on the fibre), with the colour algebra g made free. Compare T12, where the Poisson algebra plays this role for gravitons.
- **Initial lines.** Each line ℝλ̃_a is crossed counterclockwise at +λ̃_a by exp(T_a) and at −λ̃_a by exp(−T_a), the same convention as in T7.
- **Completion.** Outgoing rays ℝ_{≥0} m_S (|S| ≥ 2) carry exp(C_S), where C_S is a multilinear Lie polynomial in {T_a : a ∈ S}. The counterclockwise product around the origin, with later crossings composed on the left, is 1. For generic kinematics this determines every C_S uniquely (Kontsevich–Soibelman; the argument works for any graded nilpotent Lie algebra).
- **Code.** `smwc.colour.free_ks(vecs)` returns C_L as a dict word → coefficient, with 0-based letters.

## 3. Statement (claim T13)
**Theorem G.** For every generic configuration, with any signs of ω,

  C_L = Σ_w A(ρ(w), n) · w,

where w runs over the orderings of L and ρ reverses a word. Equivalently, by GLSSW's reflection identity, C_L = (−1)^n Σ_w A(w, n) · w. The same holds for every C_S with A_S.

- **Remarks.**
  - The reversal is only a convention: with later crossings composed on the right, words would read the other way.
  - That C_L is a Lie element is the Kleiss–Kuijf relations. In the comb basis with first letter x, the coefficients are the DDM amplitudes (−1)^n A(x, σ, n).
  - So the colour-dressed amplitude is 𝒜 = Σ_σ c(x,σ,n) A(x,σ,n) = (−1)^n ⟨T_n, C_L⟩ for any colour algebra, once the T_a are taken in it.

## 4. Proof
The proof follows T7 step by step. The only change is that Euler characteristics and multiplicities |[m m']| become signed path counts and Lie brackets.

**Gluon stability data.** Let S ⊆ L and let θ be a real function on legs with θ(S) = 0. For a composition π = (B₁, …, B_m) of a word w, each consecutive pair (B_j, B_{j+1}) is an edge of the path. Its "arrow" points into the suffix B_{j+1}…B_m if [m_{B_j} m_{B_{j+1}}] > 0, and into the prefix otherwise. Set

  χ_θ(π) = ∏_j sg[m_{B_j} m_{B_{j+1}}] · 1[θ(side the arrow points into) < 0],

  F_w(S; θ) = Σ_{π ⊢ w} χ_θ(π) ∏_{B∈π} Ā(B),  F(S; θ) = Σ_w F_w(S; θ) · w.

This is the A_m-quiver (path) version of χ_θ(Q_π) in T9, with one arrow per edge and a sign. Code: `smwc.colour.gluon_flow`.

**Proposition G1 (resummation).** With θ_±^S(a) = ±[λ̃_a m_S]: χ_{θ₊}(π) = V̄(π) and χ_{θ₋}(π) = V(π). Hence F_w(S; θ₊^S) = A_S(w) and F_w(S; θ₋^S) = 0 for |S| ≥ 2.
- *Proof.* The arrow of edge j points into the suffix exactly when [b_j b_{j+1}] > 0. Then θ₊(suffix) = [m_{>j}, m_S] = −[m_{≤j}, m_{>j}] < 0 iff the Θ-argument of V̄ is positive; the prefix case is the same. Given the vertex identities, the two equalities are the definitions of Ā and of A, exactly as in Proposition 3 of the note (T9).

**Lemma G2 (free jump rule).** Let S = B₁ ⊔ B₂. As θ crosses θ(B₁) = 0 from < 0 to > 0 at a generic point,

  F(S; ·) jumps by [F(B₁), F(B₂)] = F(B₁)F(B₂) − F(B₂)F(B₁),

with F(B_i) = F(B_i; θ|_{B_i}).
- *Proof.* A path changes only if exactly one of its edges separates B₁ from B₂. Then w = w₁w₂ or w = w₂w₁ with set(w_i) = B_i, and π = π₁|π₂. The other edges' conditions are those of the restricted paths, since the two differ by θ(B₂) → 0.
- Let w = w₁w₂ and let the crossing edge be (b, b′) with b ∈ π₁.
  - If [b b′] > 0, the arrow points into B₂. The condition θ(B₂) < 0 switches on, and the path is gained with sign sg = +1.
  - If [b b′] < 0, the arrow points into B₁. The condition switches off, and the path is lost with sign −sg = +1.
  - Either way the jump is +F_{w₁}(B₁)F_{w₂}(B₂).
- For w = w₂w₁ the same case analysis gives −F_{w₂}(B₂)F_{w₁}(B₁).
- So the orientation signs of the gluon vertex are exactly what turns the graviton's multiplicity [m_{B₁} m_{B₂}] into a commutator.

**Lemma G3 (local scattering in h).** Let two walls cross at a point x*. They carry multilinear elements X (charge m) and Y (charge m′), with disjoint letter sets and m′ counterclockwise of m. The consistent completion near x* adds one ray x* + ℝ_{≥0}(m + m′), carrying [X, Y].
- *Proof.* Order the five rays counterclockwise and solve exp(−Y)exp(−X)exp(Y)exp(Z)exp(X) = 1. To multilinear order, Z = [X, Y]. All higher BCH terms repeat a letter and vanish.
- If the letter sets meet, the commutator vanishes and nothing is added.

**Deformed diagram and induction.** Choose generic offsets c_a and lines ℓ_a = {θ_a(x) := [λ̃_a x] + c_a = 0}. As in T7, every class-T wall lies on ℓ_T = {Σ_{a∈T} θ_a = 0}. By Lemma G3 the diagram generated from the ℓ_a by local scatterings is consistent: with generic offsets, every joint is a crossing of exactly two walls.
- Let Ω(S; x) be the total element of the class-S walls through x ∈ ℓ_S. Code: `smwc.colour.ordered_trop`.
- **Claim.** Ω(S; x) = ρ F(S; θ(x)). Argue by induction on |S|.
  - Far toward −m_S both sides are 0. Ω has no wall there; F vanishes because θ(x) has the signs of θ₋^S (Proposition G1).
  - Moving along +m_S, θ(B₁) changes at rate [m_{B₁} m_{B₂}], and vanishes exactly at x* = ℓ_{B₁} ∩ ℓ_{B₂}. By Lemma G2, F jumps there by [F(B_a), F(B_b)], with (a, b) ordered so that [m_{B_a} m_{B_b}] > 0.
  - Since ρ is an anti-automorphism, ρ of that jump is [ρF(B_b), ρF(B_a)]. Here m_{B_a} is counterclockwise of m_{B_b}. By induction and Lemma G3, this is exactly Ω's jump.
- **Asymptotics.** Rescaling x → x/λ with λ → ∞ gives a consistent diagram with the same initial lines and only outgoing rays. By uniqueness it is the completion of §2, and its ray coefficient is the sum of the class-L walls far along +P:

  C_L = Ω(L; far) = ρ F(L; θ₊) = Σ_w A(w, n) ρ(w).  ∎

- **Checks of each step.**
  - Proposition G1 and Lemma G2 are finite combinatorics.
  - The identity Ω = ρF was tested at random (S, c, x) (test `test_T13_deformed_free_diagram_equals_gluon_flow`).
  - The orientation in Lemma G3 was confirmed independently: the other orientation fails at k = 4.

## 5. Consequences
**Naturality.** Let f : Lie(T) → 𝔤 be a Lie homomorphism into an ℝ²-graded Lie algebra, with f(T_a) of degree λ̃_a. Then the consistent completion of the lines carrying f(T_a) has coefficients f(C_S). The image of a consistent factorization is consistent, and completions are unique.
- **T14 (gravity).** Take 𝔤 to be the Poisson algebra of T7: f(T_a) = e_{λ̃_a}, with [e_u, e_v] = det(u, v) e_{u+v}. By T7, f(C_L) = M_n. Writing C_L in the comb basis with first letter x gives
  M_n = Σ_σ A(x, σ, n) ∏_{j=1}^{n−2} [P_j λ̃_{σ_j}],  P_j = λ̃_x + λ̃_{σ_1} + … + λ̃_{σ_{j−1}},
  in every chamber. The DDM double copy is known in substance: Serrani–Skvortsov (arXiv:2604.24873, eqs. 4.13 and 4.28; four-point check in eq. 4.40). Code: `smwc.colour.dc_image`.
- **T15 (refined).** Take the quantum torus instead, ê_u = x^u/(q^{1/2} − q^{−1/2}), with [ê_u, ê_v] = [det(u, v)]_q ê_{u+v}. Multilinearly, the quantum dilogarithm on each line is exp(t_a ê_{λ̃_a}). So the refined coefficient is the same sum with [·]_q in place of [·]. It is the Block–Göttsche refined count (Filippini–Stoppa; Bousseau), and it equals T10's `refined_amplitude` at every tested point.
- **Moyal remark (not checked independently).** The Moyal bracket of plane waves is (2/ℏ) sin(ℏ det/2) = (2/ℏ) sin(ℏ/2) · [det]_q with q = e^{iℏ}. Serrani–Skvortsov's DDM reduction applies to any self-dual theory with a kinematic Lie algebra.
  - Applied to Moyal-deformed self-dual gravity (Bu–Heuveline–Skinner), it would give single-minus amplitudes ((2/ℏ) sin(ℏ/2))^{n−2} × (refined amplitude at q = e^{iℏ}).
  - This bears on the note's open question about Moyal deformations. It has not been checked against a direct Moyal computation.
  - The refinement is local at **tropical vertices**, not at the Cayley-tree edges of B11. Replacing each edge weight |[uv]| in B11 by the quantum integer [|[uv]|]_q does **not** give the refined amplitude: 0 of 24 points agree at n = 4, 5 (t = 2), in all three configuration types (`tools/edge_substitution.py`). So a Moyal version of GLSSW's tree formula cannot be obtained edge by edge. This is expected: the DDM ladder ∏_j [P_j λ̃_{σ_j}] expands into a sum over trees with one bracket per edge because each bracket is linear in P_j, and quantum brackets are not linear.

**Ordered tropical count (T-07).** Expand C_L = Ω(L; far) tree by tree. Each tropical curve Γ (a binary tree with charges) contributes the nested commutator in which every vertex brackets [clockwise child, counterclockwise child].
- The coefficient of a word w is ±1 if w reads Γ as a planar tree (each vertex's two subtrees occupy adjacent intervals). Its sign is (−1)^{number of vertices read counterclockwise-first}. Otherwise the coefficient is 0.
- Hence A(ρ(w), n) is a signed count of tropical curves compatible with the colour order: the gluon analogue of Mikhalkin's count, with multiplicities replaced by orientation signs.
- In R₁ the signs cancel to {−1, 0, 1}, as they must.

## 6. Evidence (exact arithmetic)
| Check | Points | n | Result |
|---|---|---|---|
| `gluon_general` = GLSSW eq. 39 in R₁, all orderings | 60 points, 2,280 orderings (scratch); CI test | 3–6 | all agree |
| T13: C_L[w] = A(ρw, n), all orderings | 387 points (330 at n = 4–6, 57 at n = 7–8), 107,280 orderings; plus 110 scratch points at n = 3–6 | 3–8 | all agree |
| Ω(S; x) = ρF(S; θ(x)) at random (S, c, x) | 255 (scratch), plus CI | 4–6 | all agree |
| Ω(L; far) = C_L | 54 (scratch), plus CI | 4–6 | all agree; the other orientation fails at n = 5 |
| T14: dc_image(C_L) = M_n (B11); also the explicit DDM sum with `gluon_general` | 387 points; 27 | 4–8 | all agree |
| T15: refined image = `refined_amplitude`, t = 2, 5/3, 3/2 | 330 points | 4–6 | all agree |

Scripts: `tools/check_gluons.py --seed 11 --plan 3:40,4:40,5:30 --refined-max 5` and `--seed 12 --plan 6:15,7:4 --refined-max 0` reproduce the large rows (about 1 and 6 minutes). `tests/test_claims.py` has the CI versions (T13–T15) and `contrib/claude/T-07/check.py` the T-07 acceptance run (300 points, 11,460 orderings).

## 7. Prior art and credit
- **GLSSW, gluon paper (arXiv:2602.12176).** The general recursion (eqs. 18–22, B11), the R₁ formula (39), and the consistency checks (cyclicity, reflection, Kleiss–Kuijf, U(1) decoupling, soft theorem). They expect the results to "transform under the S-algebra". T13 is one precise form of that expectation.
- **Guevara, "Gluons and Knots" (arXiv:2610.10673).** Chamber constancy, the jump ±A_L A_R at walls, and a uniqueness theorem from wall-crossing laws plus the soft theorem. There are no Lie-algebra scattering diagrams there. Lemma G2 is the algebraic form of his jump law.
- **Serrani–Skvortsov (arXiv:2604.24873).** The DDM reduction of every self-dual theory to SDYM partial amplitudes times kinematic-algebra ladders, applied to half-collinear amplitudes. T14's double copy is theirs in substance.
- **Standard.** DDM colour decomposition (Del Duca–Dixon–Maltoni); Kleiss–Kuijf relations ⇔ Lie elements; Kontsevich–Soibelman and Gross–Pandharipande–Siebert for consistent completions and the deformation argument; Monteiro–O'Connell for the kinematic algebra of the self-dual sector; Bousseau and Filippini–Stoppa for the refined tropical vertex.
- **Not found** (searches of 29 Nov 2026, PRIOR_ART.md): colour-ordered or colour-dressed amplitudes as coefficients of a consistent scattering diagram in a free or current Lie algebra; the ordered tropical count; the refined double copy outside one-incoming kinematics.

## 8. Open
- Positivity-type statements for gluons, and the Catalan counts in Guevara's star kinematics, read through the ordered tropical count.
- The Moyal remark above, checked against a direct half-collinear computation in Moyal-deformed self-dual gravity.
- A loop-level or form-factor version: is the half-collinear BG current itself a wall-crossing object off shell?
- Lean: Lemma G2 is finite combinatorics on paths, a natural target next to T-04's.
