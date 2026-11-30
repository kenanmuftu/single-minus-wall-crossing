# Several incoming gravitons: the amplitude is a wall-crossing coefficient in every configuration (29 Nov 2026)

**Status.** An elementary proof, with every step checked numerically in exact arithmetic (n = 4–9). It covers **all** generic half-collinear kinematics: any signs of ω, any chamber. It resolves the open problem O1 and task T-02.
- An independent AI agent re-derived everything with its own code and reviewed the proof. It found no counterexample and four minor gaps, now fixed; see the end of this document.
- No human expert has reviewed it.

## Summary
Write l_a = λ̃_a for the plus legs a ∈ L = {1, …, n−1}, with any signs of ω_a, and P = Σ_a l_a. Brackets are [xy] = x₁y₀ − x₀y₁.

**Theorem 1 (all kinematics).** For every generic configuration, the GLSSW amplitude M_n (B11) equals
- the tropical count N^trop: rational tropical curves with one end on each of the generic lines parallel to l_a, weighted by Mikhalkin multiplicities (`smwc.tropical.trop_count`); and
- the Kontsevich–Soibelman coefficient of the ray ℝ≥0·P in the consistent completion of the n−1 lines ℝ·l_a through the origin, now pointing in **all** directions (`smwc.scattering.ks_all_directions`).

**Theorem 2 (the structure behind B11).** For a subset S ⊆ L and a stability θ, let
F(S; θ) = Σ_{π ⊢ S} χ_θ(Q_π) · ∏_{B∈π} A(B),
a sum over set partitions π of S, where χ_θ(Q_π) is the potential-free index of the "block quiver" of π and A(B) are numbers defined below.
- F(S; θ) is the wall-crossing coefficient of class S at **every** stability θ.
- B11 is this formula at the stability θ₊ = [·, P]. GLSSW's nested retarded vertices are what make it vanish at the opposite, attractor-side stability θ₋ = −θ₊.

**Consequences.**
- M_n > 0 in every configuration, and M_n ≥ 1 for integer kinematics. More precisely, M_n is at least the product of vertex brackets of every binary tree (Corollary P below, claim T18).
- **Half-plane reduction.** If the plus legs lie in an open half-plane, whatever the signs of ω, every one-incoming result applies verbatim (M = V̄ = quiver Euler characteristic ≥ 1). The genuinely new configurations are the "surrounding" ones, where the plus legs positively span the plane. There the bracket quiver always has an oriented cycle, and M ≠ V̄ at every sampled point.
- T-02's three candidate ideas all turn out right. The lines may point in all directions. The internal retarded vertices are attractor-side invariants of sub-blocks, making B11 a flow / Coulomb-branch-type formula. The relevant quiver has oriented cycles; see "Interpretation" for what is and isn't claimed about a potential.

## Setup and notation
- **Genericity.** No two distinct nonempty subset sums are parallel or antiparallel (`smwc.kinematics.generic`). For S ⊆ L, write m_S = Σ_{a∈S} l_a.
- **Invariance.** B11 depends on the kinematics only through brackets of subset sums, so it is invariant under SL₂(ℝ) (in fact GL₂(ℝ)). "One incoming" (all ω > 0) is therefore not an invariant notion. The invariant dichotomy is:
  - **half-plane configurations**: the l_a lie in an open half-plane;
  - **surrounding configurations**: they do not, i.e. 0 is in the interior of their convex hull.
- **Block quiver.** For a set partition π of S, the block quiver Q_π has one vertex per block B ∈ π and a_{BB'} = max([m_B m_{B'}], 0) arrows B → B'. It may have oriented cycles. A stability is a real function θ on blocks with Σ_B θ(B) = 0; a function on legs induces θ(B) = Σ_{a∈B} θ_a.
- **Potential-free index.** χ_θ(Q_π) is the sum over spanning trees T of the complete graph on the blocks of ∏_{e∈T} |[m_B m_{B'}]|, keeping only trees in which, for every edge, the side its arrow points into has θ < 0. (King convention, as in the main write-up.) By the torus argument of the main write-up, this is the Euler characteristic of the moduli space of stable thin representations of Q_π without potential, cycles allowed. The proof below uses only the combinatorial definition.
- **The two stabilities of a class.** For S ⊆ L:
  - θ₊^S(B) = [m_B, m_S], the stability used in the main write-up ("anti-attractor");
  - θ₋^S = −θ₊^S ("attractor").

## Step 1. B11 in terms of potential-free indices
**Lemma 1.1 (tree criterion, any vectors).** For blocks with vectors b_1, …, b_k:
- V̄(b) = χ_{θ₊}(Q), and
- V(b) = χ_{θ₋}(Q),

where Q is their block quiver and θ± = ±[·, Σ b].
- Proof. GLSSW's advanced edge factor Θ([p_A, p_B]/[b_u b_v]) is exactly the condition that the side the arrow points into has θ₊ < 0. This is Proposition 2 of [the main write-up](quiver-euler-characteristic.md); that argument never uses ω > 0.
- The retarded factor reverses the inequality on every edge, which is the same condition for −θ₊. ∎

**Lemma 1.2 (resummation of B11).** Define A({a}) = 1, and for |S| ≥ 2
A(S) = − Σ_{σ ⊢ S, |σ| ≥ 2} V(σ) · ∏_{C∈σ} A(C),
where V(σ) is the retarded vertex of the blocks of σ. Then
M_n = Σ_{π ⊢ L} V̄(π) · ∏_{B∈π} A(B),
where the one-block partition π = {L} contributes V̄ = 1 times A(L).
- Proof. Group B11's rooted trees by the children of the root: they form a partition π with |π| ≥ 2.
  - Summing over everything below a child B gives exactly A(B), because internal vertices carry −V of their children.
  - The root carries −(V − V̄) = V̄ − V. Its V̄ part gives the sum over |π| ≥ 2, and its −V part gives A(L) by definition. ∎
- In the notation of Theorem 2, with Lemma 1.1: M_n = F(L; θ₊^L). Moreover A is the unique choice with F(S; θ₋^S) = 0 for every |S| ≥ 2, since that equation is the recursion for A(S).

## Step 2. Potential-free indices obey the thin wall-crossing rule
**Lemma 2 (jump rule).** Let π ⊢ S, and let B₁ be a union of blocks of π with complement B₂ = S ∖ B₁. Move θ across θ(B₁) = 0 at a generic point, from θ(B₁) < 0 to θ(B₁) > 0. Then χ_θ(Q_π) changes by
[m_{B₁} m_{B₂}] · χ(Q_{π|B₁}) · χ(Q_{π|B₂}),
the indices of the restrictions with the restricted stabilities. If no union of blocks equals B₁, it does not change.
- Proof. A tree's condition at an edge e involves only θ of the side e points into. On the wall, the only sides with θ = 0 are B₁ and B₂, so only trees with **exactly one** edge e crossing the cut (B₁, B₂) can change.
- For such a tree, every other edge f has, near the wall, the same condition as in the restricted tree on B₁ or B₂: if the side f points into contains B₂, its θ differs from the restricted one by θ(B₂) → 0.
- If e points into B₁, the tree needs θ(B₁) < 0, so it is lost. If e points into B₂, it needs θ(B₂) = −θ(B₁) < 0, so it is gained.
- The net count of arrow choices for e is Σ_{i∈B₁, j∈B₂} (a_ij − a_ji) = Σ [b_i b_j] = [m_{B₁} m_{B₂}]. ∎
- Summing over π: F(S; ·) is locally constant off the walls θ(B₁) = 0 (B₁ ⊂ S), and jumps across each by [m_{B₁} m_{B₂}] · F(B₁) · F(B₂), because the partitions refining {B₁, B₂} are exactly the pairs (π₁ ⊢ B₁, π₂ ⊢ B₂).

## Step 3. The deformed scattering diagram, as tropical curves
Choose generic offsets c_a and set θ_a(x) = [l_a x] + c_a for x ∈ ℝ².
- **Generic offsets** means c avoids finitely many hyperplanes. Then all tropical curves below are trivalent, and for every split S = B₁ ⊔ B₂ the point x* defined in (iii) lies on no other line ℓ_C (C ⊂ S, C ∉ {B₁, B₂, S}) and is not a jump point of ℓ_{B₁} or ℓ_{B₂}.
  - Each such coincidence is a linear condition on c. Writing m_C = α m_{B₁} + β m_{B₂}, one gets θ_C(x*) = c(C) − α c(B₁) − β c(B₂). Its coefficient vector 1_C − α 1_{B₁} − β 1_{B₂} vanishes only for C ∈ {∅, B₁, B₂, S}.
- Leg a lives on the line ℓ_a = {θ_a = 0}. For S ⊆ L let ℓ_S = {Σ_{a∈S} θ_a = 0} = {[m_S x] + c(S) = 0}, a line parallel to m_S.
- A **tropical curve of class S** is a rational trivalent graph with one incoming unbounded edge on each line ℓ_a (a ∈ S), coming from the −l_a side. Every other edge points along its charge (the sum of the l_a feeding into it). The outgoing root ray has direction m_S. Its multiplicity is ∏_vertices |[m_left m_right]| (Mikhalkin; Gross–Pandharipande–Siebert).
- **(i)** An edge of charge m_T lies on ℓ_T, by induction from the leaves: if p ∈ ℓ_{T₁} ∩ ℓ_{T₂}, then [m_{T₁}+m_{T₂}, p + s(m_{T₁}+m_{T₂})] = −c(T₁) − c(T₂). In particular the root ray lies on ℓ_S.
- **(ii) Local wall function.** For x ∈ ℓ_S, let Ω(S; x) be the total multiplicity of class-S curves whose root ray contains x. Root rays point along +m_S, so Ω(S; x) = 0 far toward −m_S, and Ω(S; x) = N^trop(S) (all curves) far toward +m_S. For |S| = 1, Ω = 1 on the whole line.
- **(iii) Jumps.** For each split S = B₁ ⊔ B₂ the three lines ℓ_{B₁}, ℓ_{B₂}, ℓ_S meet in one point x* (since θ(B₁) + θ(B₂) = θ(S)).
  - A class-S curve with root vertex at x* is the same thing as a class-B₁ curve and a class-B₂ curve whose root rays both contain x* in their interior, joined there. (By genericity x* is not a jump point of ℓ_{B₁} or ℓ_{B₂}, so these local wall functions are well defined at x*.)
  - So, moving along ℓ_S in the +m_S direction, Ω(S; ·) jumps at x* by |[m_{B₁} m_{B₂}]| · Ω(B₁; x*) · Ω(B₂; x*), and is constant elsewhere. (Generic offsets keep all these points distinct.)
- These are the multilinear rules of a scattering diagram with shifted lines, written as curves: GPS ("The tropical vertex", arXiv:0902.0779) §1.4, Lemma 1.9 and Thm 2.4 (rays of the deformed diagram ↔ tropical curves, function = multiplicity).

## Step 4. Induction: F is the wall function everywhere
**Proposition 4.** For every S ⊆ L and every x ∈ ℓ_S off the jump points, Ω(S; x) = F(S; θ(x)).
- Proof, by induction on |S|; the case |S| = 1 is clear. Both sides are step functions along ℓ_S.
- **Same jump points.** On ℓ_S we have θ(B₁)(x) = −θ(B₂)(x), and θ(B₁)(x) vanishes exactly at x*. So F can jump only at the points x* of Step 3.
- **Same jumps.** Moving along +m_S, θ(B₁) changes at rate [m_{B₁} m_S] = [m_{B₁} m_{B₂}]. Lemma 2 then gives a jump of +|[m_{B₁} m_{B₂}]| · F(B₁) · F(B₂) whichever way θ(B₁) crosses zero. By the induction hypothesis at x* (which lies on ℓ_{B₁} and ℓ_{B₂}), this is the tropical jump.
- **Same starting value.** Far toward −m_S, θ(x)(B) has the sign of [m_B, −m_S] = θ₋^S(B) for every B ⊂ S. So F = F(S; θ₋^S) = 0 (Lemma 1.2) = Ω. ∎

Every generic stability θ for S arises as some θ(x): take x = 0 and c_a = θ_a. So Proposition 4 is Theorem 2.

**Corollary (Theorem 1, first half).** Far toward +m_S, θ(x) lies in the chamber of θ₊^S, so N^trop(S) = F(S; θ₊^S). For S = L, Lemma 1.2 gives M_n = N^trop. As a by-product the tropical count does not depend on the offsets.

## Step 5. From tropical curves to the wall-crossing coefficient
- Gross–Pandharipande–Siebert (arXiv:0902.0779, Thm 2.8, with Prop. 2.7 for offset-independence) identify N^trop with the coefficient of the ray ℝ≥0·P in the consistent completion of the central lines.
  - Their lines may have any primitive directions; there is no half-plane condition.
  - A non-primitive λ̃_a is an incoming edge of weight equal to its index.
  - In our normalization the coefficient is c in exp(c · t₁⋯t_{n−1} · e_P), with [e_a, e_b] = det(a, b) e_{a+b} and lines exp(±t_a e_{λ̃_a}), as in `smwc.ks`. Then c = N^trop, including for non-primitive vectors.
- **Conventions** (these fix the sign of c).
  - Go around the origin counterclockwise, composing later crossings on the left.
  - Crossing the ray +l_a acts by exp(+t_a e_{l_a}), crossing −l_a by exp(−t_a e_{l_a}), and crossing an outgoing ray ℝ≥0·m_S by exp(c_S t^S e_{m_S}).
  - Consistency means the full product is the identity.
  - With these conventions, the half-plane case is exactly the factorization in `smwc.ks`: the ordered product of the lines equals the product over rays in the opposite order.
- **Direct argument (avoids the citation).** In the deformed diagram the only local scatterings are two-ray commutators at the points x*(B₁, B₂), because no other line passes through them (genericity above). Each such commutator creates the ray of class B₁ ⊔ B₂ with coefficient |[m_{B₁} m_{B₂}]| times the product: this is GPS Lemma 1.9 in multilinear form. So the deformed diagram is consistent, and its asymptotic diagram is a consistent completion of the central lines by outgoing rays, which is unique (GPS §1.4). Its coefficient of the ray of P is therefore N^trop(L).
- `smwc.scattering.ks_all_directions` computes this coefficient directly: it solves "path-ordered product around the origin = 1" degree by degree. For lines in a half-plane it reproduces `smwc.ks.ks_coefficient`. This completes Theorem 1. ∎

## Consequences and interpretation
- **Positivity (Corollary P, claim T18; resolves O3).** For every generic configuration,

  M_n ≥ max_T ∏_{v ∈ T} |[m_left(v) m_right(v)]| > 0,

  the maximum over binary trees T with leaves L, rooted at the outgoing ray. So M_n ≥ 1 for integer kinematics.
  - *Proof.* Fix T. Build its curve from the root: put the root vertex at 0, and each child vertex at its parent minus s·(the child's charge), with s > 0. Then choose each offset c_a so that ℓ_a passes through the parent vertex of leg a. This gives a class-L curve of type T for these offsets.
  - Each vertex of the curve lies on the lines of its two children, p_v = ℓ_{X₁} ∩ ℓ_{X₂}, which is linear in the offsets c (the system is block-diagonal, with determinant ±∏_v [m_{X₁} m_{X₂}] ≠ 0). So every edge length is affine in c, and it stays positive after a small perturbation of the offsets to generic ones. The curve persists.
  - Hence N^trop ≥ mult(T) at those offsets. By Theorem 1, N^trop does not depend on the offsets and equals M_n. ∎
  - *Refined* (integer kinematics, Theorem 3). M_n(t) = N^trop_t at any generic offsets, so it is a nonzero Laurent polynomial in t, invariant under t → 1/t, with nonnegative coefficients. Tree-adapted offsets add the lower bound: coefficientwise, M_n(t) ≥ ∏_v [m_v]_t for every tree.
  - *n = 4.* The bound is an equality: M_4 is the largest of the three tree products. *Proof.*
    - Modulo translations, the three offsets have one free parameter Δ, and the single bounded edge of each tree has length κ_T·Δ with κ_T ≠ 0. So each tree is realized on exactly one side of Δ = 0.
    - The count is the same on both sides (Theorem 1), so the products split into two groups with equal sums.
    - The Jacobi identity Σ_cyc det(a,b) det(a+b,c) = 0 makes the largest product the sum of the other two. So the only possible split is {largest} versus {the other two}, and M_4 equals the largest.
    - This is GLMS's §5.3 example, 24 = 9 + 15. For n ≥ 5 the bound is usually strict.
  - *Independent check* (AI agent, own code): sound, no counterexample. The tree's curve persists and the count equals M_n, also refined, at 1,452 (point, tree) pairs, n = 4–7. The bound held at 201/201 points. At n = 4 the count equaled the maximum at 90/90 points, and the realized trees were exactly one of the two groups at 1,350/1,350 adapted offsets.
- **Half-plane reduction.** By SL₂(ℝ) invariance, a half-plane configuration is a one-incoming configuration in disguise. There all the main write-up's results hold: Lemma L1 makes every V vanish, so A = 0 on every block, and the decomposition collapses to M = V̄.
- **Lemma L1, reread.** L1 says the potential-free index at the attractor-side stability vanishes when the block quiver comes from a half-plane (it is then acyclic). This is the thin case of the known fact that attractor indices of quivers without oriented loops are trivial (Manschot–Pioline–Sen).
- **A Coulomb-branch-type decomposition.** Theorem 2 has the shape of the Manschot–Pioline–Sen Coulomb branch formula (arXiv:1302.5498):
  - invariants at θ = Σ over decompositions into constituents of (an abelian index of the constituents at θ) × (θ-independent constituent invariants);
  - here the abelian index is the potential-free one, and the constituent invariants A(B) are fixed by vanishing at the attractor point;
  - A(B) ≠ 0 requires B to be a surrounding block. This is where several incoming gravitons differ from one.
- **Cluster scattering diagram.** The deformed diagrams of Step 3 are the 2D affine slices of the rank-(n−1) consistent scattering diagram whose initial walls are the hyperplanes θ_a = 0, with Lie bracket ⟨e_a, e_b⟩ = det(l_a, l_b). This is the Gross–Hacking–Keel–Kontsevich cluster scattering diagram of the bracket form (multilinear part), and F gives its thin wall functions. (This reading is standard but not needed for Theorems 1–2.)
  - Bridgeland and Mou relate cluster scattering diagrams to DT invariants of quivers with potential under genteelness / nondegeneracy hypotheses. Whether the amplitude is such a DT invariant in surrounding configurations is **not claimed** here.
- **Physics remark.** The curves of Step 3 are classical "Landau-type" diagrams: massless particles travel along lines fixed by impact parameters c_a and merge with momentum conservation. GLMS asked whether a Landau-type diagram could give a simpler way to compute their index. It does, in every chamber: the curves are GLMS's string webs, the offsets c_a are the D3-brane positions, and their own wall-crossing rules give index = M_n (claim T16, [docs/glms-index.md](glms-index.md)).

## Refined version (claim T10; proved 30 Nov 2026)
**Theorem 3 (T10).** Let λ̃_a ∈ ℤ², generic, with any signs of ω. Replace, in Lemma 1.2, V̄(π) and V(π) by the refined indices V̄_t(π) = χ_t(Q_π; θ₊^S) and V_t(π) = χ_t(Q_π; θ₋^S) defined below, where S is the union of the blocks of π, and run the same recursion for A. The result M_n(t) = F_t(L; θ₊^L) equals the Block–Göttsche refined tropical count N^trop_t, in every generic configuration and as Laurent polynomials in t. So it is also T15's refined double copy.

The proof is the proof of Theorem 2 with two refined inputs, Lemma R2 and Lemma R3 below. Everything is combinatorial, so no geometry of moduli spaces is used. (The block quivers may have oriented cycles. Then χ_t is a symmetrized point count, an E-polynomial, and not a Poincaré polynomial. For example, the blocks (1,0), (0,1), (−1,−1) form a 3-cycle with #_q = q: the moduli space is 𝔸¹, and χ_t = t is not palindromic.)

**Definitions.**
- **Support patterns.** Let Q be a block quiver with k vertices (blocks b_i, a_ij = max([b_i b_j], 0) arrows i → j), and θ a generic stability: Σθ = 0 and θ(U) ≠ 0 for every proper nonempty U. A *support pattern* is a set E of ordered pairs (i, j) with a_ij > 0. A set U is *E-closed* if i ∈ U and (i, j) ∈ E imply j ∈ U.
- **Stability.** E is θ-stable if every proper nonempty E-closed U has θ(U) < 0 (King's convention, as in Lemma 2). Integer brackets are needed here, since a_ij counts arrows.
  - A stable E is connected. Otherwise a component and its complement would both be E-closed, both would need θ < 0, and θ sums to 0.
- **The refined index.** Set

  #_q(Q; θ) = Σ_{E θ-stable} ∏_{(i,j)∈E} (q^{a_ij} − 1) / (q − 1)^{k−1},  χ_t(Q; θ) = t^{−d} · #_{t²}(Q; θ),  d = Σ_{i,j} a_ij − (k − 1).

  - For k = 1, χ_t = 1.
  - #_q is a polynomial: a stable E is connected, so |E| ≥ k − 1, and each factor q^a − 1 is divisible by q − 1.
  - This is the point count over 𝔽_q of the potential-free thin moduli space: a stable thin representation has connected support, on which the torus acts freely. That reading is not used below.
  - This is `smwc.flow.refined_index` / `potential_free_poincare`. The latter name is historical: it is a Poincaré polynomial only for acyclic quivers.
- **At t = 1.** A term with |E| > k − 1 keeps a factor q − 1 and vanishes at q = 1. So only spanning trees survive, each weighted by ∏ a_e. A tree pattern is stable if and only if the side each arrow points into has θ < 0 (Proposition 2 of [the main write-up](quiver-euler-characteristic.md); those sides are E-closed, and the converse is the content of that proposition). So χ₁ = χ_θ, the potential-free index of Lemma 1.1.
- **Refined flow function.** A_t({a}) = 1 and A_t(S) = −Σ_{σ ⊢ S, |σ| ≥ 2} χ_t(Q_σ; θ₋^S) ∏_{C∈σ} A_t(C). Then

  F_t(S; θ) = Σ_{π ⊢ S} χ_t(Q_π; θ) ∏_B A_t(B).

  By construction F_t(S; θ₋^S) = 0 for |S| ≥ 2, and M_n(t) = F_t(L; θ₊^L) = Σ_π V̄_t(π) ∏ A_t(B) (`smwc.flow.refined_amplitude`).
- **Refined wall function.** Ω_t(S; x) is defined as Ω(S; x) in Step 3, with each curve weighted by its Block–Göttsche multiplicity ∏_vertices [|[m_left m_right]|]_t, where [m]_t = (t^m − t^{−m})/(t − t^{−1}). Its value far toward +m_S is N^trop_t(S) (`local_wall_function(..., refine=t)`, `refined_trop_count`).

**Lemma R2 (refined jump rule).** In the setting of Lemma 2, cross θ(B₁) = 0 at a generic point, from θ(B₁) < 0 to θ(B₁) > 0. If B₁ or B₂ is a single block, its factor below is 1 and the corresponding cases of the proof are vacuous. Then χ_t(Q_π) changes by

  [[m_{B₁} m_{B₂}]]_t · χ_t(Q_{π|B₁}) · χ_t(Q_{π|B₂}),

the refined indices of the restrictions at the restricted stabilities. If no union of blocks equals B₁, it does not change.

*Proof.* Let θ* be the wall point. Genericity means the only proper nonempty unions of blocks with θ*(U) = 0 are B₁ and B₂. "Near θ*" means: close enough that θ(U) has the sign of θ*(U) for every proper nonempty U ∉ {B₁, B₂}. So near θ*, the stability of a pattern E can change only through the conditions for U = B₁ and U = B₂, and only when B₁ or B₂ is E-closed. Split E = E₁ ⊔ E₂ ⊔ E₁₂ ⊔ E₂₁, by where the edges start and end.
- **E₁₂ = E₂₁ = ∅.** E is disconnected, so it is unstable on both sides.
- **Both nonempty.** Neither B₁ nor B₂ is E-closed, so E's stability is the same on both sides.
- **Only E₂₁ ≠ ∅.** B₁ is E-closed, so E is unstable when θ(B₁) > 0. When θ(B₁) < 0, near θ*, E is stable if and only if E₁ is θ*|_{B₁}-stable and E₂ is θ*|_{B₂}-stable. Let U ⊆ B₁ ⊔ B₂ be a proper nonempty E-closed set, and write U₁ = U ∩ B₁ (E₁-closed) and U₂ = U ∩ B₂ (E₂-closed).
  - *If U₂ = ∅:* for U₁ ⊊ B₁, θ*(U₁) < 0 by E₁'s stability, so θ(U₁) < 0 near θ*. For U₁ = B₁, θ(U) = θ(B₁) < 0 on this side.
  - *If U₂ = B₂:* U₁ contains the heads of E₂₁ ≠ ∅, and U ≠ everything, so U₁ is proper and nonempty. Then θ(U) = θ(B₂) + θ(U₁) ≈ θ*(U₁) < 0.
  - *Otherwise:* θ(U) ≈ θ*(U₁) + θ*(U₂) < 0, since θ*(U₂) < 0 and θ*(U₁) ≤ 0.
  - *Conversely:* an E₁-closed proper nonempty U₁ is E-closed (no edges leave B₁), so θ(U₁) < 0. For an E₂-closed proper nonempty U₂, the set U₂ ∪ B₁ is E-closed, so θ(U₂) + θ(B₁) < 0. Near θ*, by genericity, these give θ*(U₁) < 0 and θ*(U₂) < 0.
- **Only E₁₂ ≠ ∅.** The same, with the sides exchanged: stable exactly on the side θ(B₂) < 0, i.e. θ(B₁) > 0.
- **Counting.** Summing ∏(q^{a_e} − 1) over nonempty E₂₁ gives ∏_{e: B₂→B₁} q^{a_e} − 1 = q^{a₂₁} − 1, where a₂₁ = Σ_{i∈B₂, j∈B₁} a_ij, and similarly q^{a₁₂} − 1. Also (q − 1)^{k−1} = (q − 1)^{k₁−1} (q − 1)^{k₂−1} (q − 1). So the jump of #_q is #_q(B₁) · #_q(B₂) · (q^{a₁₂} − q^{a₂₁})/(q − 1).
- **Symmetrizing.** With d = d₁ + d₂ + a₁₂ + a₂₁ − 1, one gets t^{−(a₁₂+a₂₁−1)} (t^{2a₁₂} − t^{2a₂₁})/(t² − 1) = [a₁₂ − a₂₁]_t. Finally a₁₂ − a₂₁ = Σ_{i∈B₁, j∈B₂} [b_i b_j] = [m_{B₁} m_{B₂}], as in Lemma 2.
- **If B₁ is not a union of blocks,** every proper union of blocks has θ* ≠ 0, and nothing changes. ∎

*Summing over π:* F_t(S; ·) jumps across θ(B₁) = 0 by [[m_{B₁} m_{B₂}]]_t · F_t(B₁) · F_t(B₂), exactly as in Lemma 2.

**Lemma R3 (refined curves).** Ω_t(S; ·) vanishes far toward −m_S, equals 1 on the line for |S| = 1, and jumps at each x* by [|[m_{B₁} m_{B₂}]|]_t · Ω_t(B₁; x*) · Ω_t(B₂; x*). This is Step 3 (iii) verbatim, since Block–Göttsche multiplicities are products over vertices.

**Proposition R4.** For every S and every x ∈ ℓ_S off the jump points, Ω_t(S; x) = F_t(S; θ(x)).
- *Proof.* This is the induction of Step 4 with Lemmas R2 and R3. Moving along +m_S, θ(B₁) changes at rate [m_{B₁} m_{B₂}]. The quantum integer is odd, [−m]_t = −[m]_t, so the jump is [|[m_{B₁} m_{B₂}]|]_t · F_t(B₁) · F_t(B₂) whichever way θ(B₁) crosses zero. Far toward −m_S, F_t = F_t(S; θ₋^S) = 0 = Ω_t. ∎

*Proof of Theorem 3.* Far toward +m_L, θ(x) lies in the chamber of θ₊^L, so M_n(t) = F_t(L; θ₊^L) = Ω_t(L; far) = N^trop_t. ∎

**The quantum-torus coefficient.** Use the lines exp(t_a ê_{λ̃_a}) with ê_u = x^u/(t − t^{−1}), so that [ê_u, ê_v] = [det(u, v)]_t ê_{u+v}, as in T15. Then N^trop_t is the multilinear coefficient of the ray of P in the consistent completion.
- This is Step 5's direct argument, refined. In the deformed diagram the only local scatterings are two-ray commutators at the points x*, and each multiplies by [|[m_{B₁} m_{B₂}]|]_t.
- For primitive λ̃_a this is Filippini–Stoppa's theorem (arXiv:1212.4976). Their line functions are quantum dilogarithms, which agree with ours in multilinear order after rescaling each t_a. Bousseau's quantum tropical vertex is the general context.
- T15 identifies the refined double copy φ_t(C_L) with this same coefficient, and its proof does not use T10. So M_n(t) is T15's refined double copy (both C3).

**Remarks.**
- At t = 1, Theorem 3 is Theorem 1, since χ₁ = χ.
- **Half-plane configurations.** No support pattern at all is θ₋-stable. The blocks lie in an open half-plane, so there is an extreme block ℓ with [b_ℓ b_j] < 0 for all j ≠ ℓ (the block of lowest z̃ after an SL₂ rotation, as in Lemma L1). It is a sink, so {ℓ} is E-closed for every E. But θ₋^S({ℓ}) = −[b_ℓ m_S] > 0, so #_q(θ₋) ≡ 0 and, by induction, A_t ≡ 0 on every block with |B| ≥ 2.
  - So M_n(t) = χ_t(Q; θ₊), the symmetrized point count of the bracket quiver.
  - That quiver is acyclic, so by Reineke (Thm 6.7, as in T6) the count is the Poincaré polynomial: M_n(t) = t^{−dim} P(t²). Geometry enters only at this last step.
- **Palindromic and positive.** By Theorem 3 and Corollary P, M_n(t) is invariant under t → 1/t and has nonnegative coefficients. This does not hold term by term: in surrounding configurations, individual χ_t(Q_π; θ₊) and A_t are not palindromic.
- **Checks.**
  - Lemma R2 directly: 1,668 crossings with k = 3–5 blocks and t ∈ {2, 5/3, −3/2}, 705 of them nonzero jumps.
  - Proposition R4: 180 points.
  - Theorem 3 against the Block–Göttsche count: 118 points, n = 4–6.
  - **Independent agent** (own implementation, 30 Nov; it did not open the repository's refined code). No failure in any check, all as Laurent polynomials:
    - Lemma R2: 3,000 crossings (1,068 nonzero), and the near-wall equivalence checked pattern by pattern (1,899,840 checks).
    - Proposition R4: 7,694 points.
    - Theorem 3: 420 points (n = 4–6), plus 30 at n = 7. M_n(1) = B11 throughout.
    - Half-plane remark: no θ₋-stable pattern in 10,700 block quivers.
    - χ_t is non-palindromic on every cyclic quiver tested, while M_n(t) is palindromic and nonnegative at all 420 points.
    - Its review: sound, with minor gaps, all fixed above. The gaps were the half-plane remark (now combinatorial), naming χ_t an E-polynomial rather than a Poincaré polynomial, the integrality hypothesis, the normalization of the quantum-torus citation, a citation for the tree criterion, and wording in R2.
  - CI tests: `test_T10_refined_jump_rule`, `test_T10_refined_local_wall_function` and `test_T10_refined_all_kinematics`.

## Evidence (exact arithmetic; scripts in `tests/` and `tools/`)
| Check | Points | Result |
|---|---|---|
| B11 = `ks_all_directions`, general region | n = 4: 40; n = 5: 230; n = 6: 92; n = 7: 185; n = 8: 60; n = 9: 15 | all agree |
| B11 = tropical count, general region | n = 4–7, about 270 | all agree |
| Half-plane points: M = V̄ and every V vanishes | n = 4–7: 468 | all |
| Surrounding points: M ≠ V̄; the bracket quiver has an oriented cycle | n = 4–7: 342 | all |
| Proposition 4 at random (S, offsets, x), both configuration types | n = 4–7: about 2,000 | all agree |
| Lemma 1.1 on every block partition | about 5,200 partitions | all agree |
| M ≥ 1 | every sampled point | holds |
| M ≥ max over trees of the product of vertex brackets (Corollary P); the tropical count at offsets built from a random tree equals M | n = 4–6, 225 points in all three regions | all; equality at every n = 4 point |

## Not yet done
- Human review.
- Lean formalization of Lemma 2 and Proposition 4 (both are finite combinatorics on trees, and fit task T-04).
- An independent review of the refined proof (Theorem 3).
- The physics: what GLMS's index does in surrounding configurations (O2).

## Independent re-check (29 Nov 2026)
A separate Claude agent wrote its own code from the definitions only, without reading this repository's `src/`, `tests/` or `tools/` or the author's scratch code. It then reviewed this document. Everything was exact, with the standard library only. **No counterexample was found.**
- **What it built.**
  - B11 coded literally: all rooted trees (4, 26, 236, 2752 for k = 3–6).
  - The resummed formula of Lemma 1.2.
  - N^trop as an explicit linear system per binary tree.
  - The all-directions KS coefficient, solved degree by degree. Its orientation was fixed by the half-plane check c_full = V̄ (30/30).
  - χ_θ, Lemma 2 and Proposition 4.
- **Theorem 1.** Literal M = resummed M = c_full = N^trop, with two offset sets each:
  - surrounding: 60/60 (k = 3), 60/60 (k = 4), 150/150 (k = 5), 60/60 (k = 6), 8/8 (k = 7);
  - half-plane: 60, 60, 60, 20, 3 points, all agreeing.
  - M = V̄ held at every half-plane point and at **no** surrounding point. This included all 1,944 generic surrounding k = 3 configurations with entries |·| ≤ 3, and 3,000 at k = 4.
- **Lemmas.**
  - Lemma 1.1: 400/400, 150 of them with oriented cycles.
  - Lemma 2: 600/600 with cycle-heavy blocks (481 with oriented cycles, 337 nonzero jumps), plus 200/200 half-plane controls. All 3,523 trees whose stability changed at a wall had exactly one crossing edge.
  - Proposition 4: 693/693 points. F was 0 far toward −m_S and M(S) far toward +m_S.
  - A(B) = 0 on all 1,698 half-plane sub-blocks.
- **Positivity.** M ≤ 0 never occurred. The smallest values seen were 6 (k = 3) and 136 (k = 4).
- **Review verdict.** Theorem 1 (M = N^trop, Steps 1–4) is proved. Four minor gaps were raised, and all are now addressed above:
  1. genericity of the offsets had to be stated more strongly;
  2. "root rays contain x* in their interior";
  3. the orientation conventions, plus a direct argument for Step 5 and the index check for non-primitive vectors;
  4. M ≥ 1 in surrounding configurations is still open (O3). *(Resolved 30 Nov: Corollary P.)*

It is an AI check, not a human one.
