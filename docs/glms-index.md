# GLMS's matrix-theory index equals the amplitude in every chamber (30 Nov 2026)

**Status.** A proof, conditional on GLMS's own rules for computing their index (stated below as R1–R4), plus checks in exact arithmetic (n = 3–7) by code in `src/smwc/webs.py`. It resolves open problem O2 in that form, for every sign pattern of ω. An independent AI agent's review is pending (see the end). No human expert has reviewed it.

## Summary
Guevara, Lupsasca, Maldacena and Strominger (GLMS, arXiv:2608.25239) relate the single-minus amplitude to a BPS index of matrix theory. That index counts planar string webs between D3-branes, as in Sen's work. The amplitude is the index for a "star" arrangement of the D3-branes, where all string lines meet at one point. GLMS evaluated the index only in the decay chamber, with Sen's primitive wall-crossing rule. They expect agreement in other chambers but anticipate that it "involves delicate cancellations".

**Theorem (claim T16).**
- Compute GLMS's index by their own rules: it changes only where a web junction meets a D3-brane; primitive wall-crossing applies there; it is zero where no classical web exists; and a single primitive string has index 1.
- Then, at the star configuration, the index equals M_n, the GLSSW amplitude, in every generic chamber and for any signs of ω.
- More precisely, keep the plus-leg branes in star position and put the minus-leg brane at a point x of its line. Then the index is T9's flow function F(L; θ(x)), with θ_a(x) = det(λ̃_a, p_a − x).
  - With the brane upstream of every junction (the attractor side), the index is 0.
  - With it downstream (the anti-attractor side, which contains the star), the index is the tropical count, which T7 shows equals M_n.

**What makes it work.**
1. In the frame where the BPS phase is 0, GLMS's string webs are exactly the tropical curves of T7. Their incoming ends start at the D3-branes instead of at infinity. T7's offsets c_a are the moments det(λ̃_a, p_a) of the branes.
2. The index can be computed by moving only the minus-leg D3-brane, and recursively only the absorbing brane of each smaller problem. Every wall met on that path splits the web into two pieces, each containing a plus-leg brane. So every constituent is primitive, and GLMS's primitive rule applies as stated. This holds although some subset sums of the charges are always even for n ≥ 4 (parity), and webs at the star often have edges of non-primitive charge.
3. On that path, GLMS's rules are, step for step, the recursion that defines T7's function Ω(S; x).

**Consequences.**
- No cancellations occur in the index: each web contributes +∏ |det| (up to one global sign that GLMS absorb). The signs and cancellations live in B11, and the flow decomposition (T9) resolves them.
- GLMS's side comment in their §5.3 becomes explicit (example below).
- GLMS asked whether a picture with "Landau-type" diagrams could simplify the index. These diagrams are such a picture: classical massless trajectories with impact parameters set by the D3-brane positions.
- **Refined version.** With the motivic primitive rule (jump [m]_t instead of m, the rule Sen gives for his refined index B₁), the index at the star is the Block–Göttsche refined count. That is T10's refined amplitude, and T15's refined double copy.

## 1. Setting (GLMS §§3–5; Sen, arXiv:1203.4889)
- **Charges.** Plus leg a ∈ L = {1, …, n−1} has a primitive charge Γ_a = λ̃_a ∈ ℤ². GLMS write Γ = (N, n) and [ij] = −μ⟨Γ_i, Γ_j⟩; we set μ = 1, so ⟨u, v⟩ = det(u, v) = −[uv]. The minus leg has Γ_n = λ̃_n = −P.
- **Branes.** There is one D3-brane per leg, at p_b ∈ ℝ², the (τ, x⁸) plane. Brane b *emits* charge Γ_b: Γ_a = λ̃_a for a ∈ L, and Γ_n = −P. The charges sum to zero.
- **BPS webs.** A BPS state of charge γ = (Γ_b)_b and phase θ is a planar web of (p,q) strings whose edges point along e^{iθ} times their charge.
  - The central charge is Z_γ(p) = −Σ_b Γ̄_b p_b, with Γ and p read as complex numbers, and θ = arg Z_γ.
  - For a web with every edge along its charge, Z = Σ_edges |Γ_e| · length > 0.
  - Rotating every position by −θ, which preserves the index, we work in the **phase-0 frame** Σ_b det(Γ_b, p_b) = 0.
- **Tree webs.** A tree web is a tree whose leaves are the branes. The edge cutting off a set W of branes carries Γ_W = Σ_{b∈W} Γ_b and points along Γ_W, away from W. Its weight is ∏ over junctions of |det(Γ_left, Γ_right)|. An edge of non-primitive charge s·(m, n) is s coincident (m, n) strings (Sen's rule 2).
- **GLMS's index.** I_n is the coefficient of ν^{2(n−1)} in their B₂(ν) (eq. 4.13). Webs with faces contribute only at higher order in ν (GLMS §5.2; Sen §5), so I_n sees tree webs only. GLMS identify the amplitude with I_n at the star configuration, where all string lines meet at one point (their Fig. 1). Their argument for this identification does not depend on the chamber (their §4).

## 2. Dictionary: string webs are T7's tropical curves
Fix the phase-0 frame.
- An edge carrying Γ_W lies on the line ℓ_W = {x : det(Γ_W, x) = μ_W}, where μ_W = Σ_{b∈W} det(Γ_b, p_b) is the **moment** of W. Moments add at junctions, so every edge of every web lies on one of these lines.
- For W ⊆ L these are T7's lines {θ_W(x) = 0}, with offsets c_a = det(λ̃_a, p_a), i.e. θ_a(x) = [λ̃_a x] + c_a = det(λ̃_a, p_a − x).
- The phase-0 condition says that ℓ_L passes through the minus-leg brane p_n.
- So a tree web is a class-L curve of T7 (rooted at the minus leg) with two differences: each incoming end *starts* at its brane p_a instead of coming from infinity along ℓ_a, and the root ray must *reach* p_n.
- Moving a brane along its own line ℓ_b changes no moment, so it changes no line.

**Star-like configurations.** Call a configuration *star-like* if, on the line of every brane b, every point where another line ℓ_W crosses it lies in front of b along the charge b emits. Equivalently:
- every plus-leg brane is upstream of every potential junction;
- the minus-leg brane (it emits −P) is downstream of every potential junction.

GLMS's star configuration, moved off the common point by a small generic amount, is star-like: the junctions stay within that small distance of the centre, while the branes stay at distance of order one. In a star-like configuration the finite branes cut off nothing. The webs are exactly T7's curves for the full lines, and the web count is T7's tropical count N^trop.

## 3. GLMS's rules (the physics input)
These are the rules GLMS use (their §5, following Sen), stated for tree webs.
- **R1 (walls).** The index is locally constant in the D3 positions, except on walls of marginal stability. For tree webs these are where a junction meets a D3-brane. There the web splits into two webs γ₁, γ₂ that share that brane and have Z_{γ₁} ∥ Z_{γ₂}. Other walls produce a constituent with a face: a face touching two D3-branes, or a string passing through another D3-brane, which then carries two strings of one cycle. Following GLMS §5.2, these change only higher orders in ν, so they do not affect I_n.
- **R2 (primitive wall-crossing).** If γ₁ and γ₂ are primitive, the index jumps by |⟨γ₁, γ₂⟩| I(γ₁) I(γ₂). The jump is a gain on the side where Denef's condition ⟨γ₁, γ₂⟩ Im(Z_{γ₁} Z̄_{γ₂}) > 0 holds (GLMS eq. 5.2, with Sen's sign (−1)^{⟨γ₁,γ₂⟩+1} absorbed; see Remark 4). Here ⟨γ, γ′⟩ = Σ_b det(γ_b, γ′_b) over branes.
- **R3 (empty side).** The index is zero where no classical web exists, in either orientation (all edges along their charges, or all against).
- **R4 (one string).** A single string of primitive charge between two branes has index 1 (B₂ = h(ν)).

GLMS assume these rules apply to their 1+1-dimensional problem, and note that a proof would be of interest. We do not derive them; the theorem is conditional on them.

## 4. Theorem and proof
For S ⊆ L and x ∈ ℓ_S, let I(S; x) be the index, by R1–R4, of the problem with these branes:
- the plus-leg branes a ∈ S, at p_a, emitting λ̃_a;
- one more brane at x, absorbing m_S = Σ_{a∈S} λ̃_a.

Its phase-0 condition is x ∈ ℓ_S. GLMS's index is I_n = I(L; p_n).

**Theorem.** Let the kinematics be generic, with primitive integer charges λ̃_a, and let the plus-leg branes be star-like: on each line ℓ_a, every crossing with a line ℓ_W (W ⊆ L) lies downstream of p_a. Then for every S ⊆ L and every generic x ∈ ℓ_S,

  I(S; x) = Ω(S; x) = F(S; θ(x)),   θ_a(x) = det(λ̃_a, p_a − x).

Here Ω(S; x) is T7's tropical function: weighted class-S curves whose root ray contains x. In particular, at the star configuration, I_n = N^trop = M_n, in every chamber and for any signs of ω.

*Proof.* Induction on |S|. For |S| = 1 both sides are 1 when x is downstream of p_a (R4), which holds at every point used below. Let |S| ≥ 2, and compute I(S; x) along this path: move only the absorbing brane, along ℓ_S, from far upstream to x.

1. **Start.** Far upstream, no web of either orientation exists.
   - A web with edges along their charges would need its root ray to reach a point upstream of every junction.
   - A web with edges against their charges would need a junction upstream of some plus-leg brane. In a star-like configuration every crossing of lines is downstream of the branes on those lines.
   - So I = 0 there (R3), and Ω = 0 there by definition.
2. **Walls on the path.** Only the absorbing brane moves, along its own line, so all moments are fixed. The only decompositions that can become aligned are those sharing the absorbing brane: S = B₁ ⊔ B₂, with γ = γ_{B₁} + γ_{B₂}, the two webs ending at the absorbing brane.
   - Im Z_{γ_{B₁}} = det(m_{B₁}, x) − μ_{B₁} vanishes exactly at the point x* where ℓ_{B₁} and ℓ_{B₂} cross ℓ_S. These are T7's points x*.
   - Each constituent contains plus-leg branes with primitive charges, so it is a primitive vector of ⊕_b ℤ², whether or not m_{B_i} is primitive. So R2 applies as stated.
   - The primitive rule is also exact here. A charge aγ_{B₁} + bγ_{B₂} with a or b negative would need strings at plus-leg branes pointing against their charges, that is upstream. Such strings can reach no junction and no other brane in a star-like configuration.
3. **Jumps.** ⟨γ_{B₁}, γ_{B₂}⟩ = det(m_{B₁}, m_{B₂}), since only the absorbing brane is shared.
   - Write x = x* + s m_S. Then Im Z_{γ_{B₁}} = s·det(m_{B₁}, m_{B₂}), and Z_γ > 0, so Denef's condition reads s · det(m_{B₁}, m_{B₂})² > 0, that is s > 0.
   - So, moving downstream across x*, I gains |det(m_{B₁}, m_{B₂})| · I(B₁; x*) · I(B₂; x*). This is exactly the side on which the web whose root junction is x* exists.
4. **Same recursion as T7.** T7's proof shows that Ω(S; ·) also vanishes far upstream and jumps at the same points by |[m_{B₁} m_{B₂}]| Ω(B₁; x*) Ω(B₂; x*).
   - The smaller problems (B_i; x*) are again star-like, since their lines are among the ℓ_W.
   - By induction, I(B_i; x*) = Ω(B_i; x*). So I(S; x) = Ω(S; x) for all generic x, and T7 gives Ω(S; x) = F(S; θ(x)).
5. **The star.** At the star, p_n is downstream of every junction. So I_n = Ω(L; p_n) = N^trop(L) = M_n (T7). ∎

## 5. Remarks
1. **The flow decomposition is the index (T9).** F(L; θ), the Coulomb-branch-type form of B11, is GLMS's index as a function of where the minus-leg D3-brane sits.
   - The attractor stability θ₋ corresponds to that brane upstream of every junction: no web, index 0. This is why B11's nested retarded vertices vanish there.
   - The anti-attractor stability θ₊ (B11 itself) corresponds to the brane downstream, which includes the star.
   - Every generic θ arises as θ(x) for suitable brane positions.
2. **GLMS's §5.3 side comment, made explicit.** Take Γ₁ = (1,0), Γ₂ = (1,1), Γ₃ = (1,5), in their decay chamber (slopes 0 < 1 < 2 = slope of P < 5). Start from the star and move brane 2 sideways.
   - One way, there is one web ((23)1), weight 4 · 6 = 24.
   - The other way there are two: ((12)3), weight 1 · 9 = 9, and ((13)2), weight 5 · 3 = 15. Total 24.
   - The second web is the additional connected network GLMS allude to there. Multiplying vertex factors along the first web alone (9) would be wrong, as they say. The sum over webs is right. This is `test_T16_glms_side_comment`.
3. **Non-primitive edges are not a problem at the star.** For ≥ 3 plus legs some subset sum of the charges is always even: two primitive vectors that agree mod 2 have an even sum, and if all three nonzero classes mod 2 occur, they sum to 0 mod 2.
   - So GLMS's footnote-6 assumption (composites primitive) cannot hold for all composites.
   - At the star, webs with an edge of non-primitive charge occur at most sampled points for n ≥ 5.
   - The path in step 2 never needs a string of composite charge. GLMS's own decay-chamber path moves plus-leg branes, which can need one: in their 4-point computation, the (Γ₂+Γ₃)-string.
4. **Signs.** Sen's primitive jump carries (−1)^{⟨γ₁,γ₂⟩+1}. Over a web this gives (−1)^{Σ_v (m_v − 1)}, where m_v is the weight of junction v. Every pair of plus legs meets at exactly one junction of a tree, so Σ_v m_v ≡ Σ_{a<b} [ab] (mod 2) for every web, and there are n − 2 junctions. So the sign is the same for all webs: (−1)^{Σ_{a<b}[ab] − (n−2)}, which in one-incoming kinematics is (−1)^{dim M_Q^θ} (cf. T-03). GLMS's eqs. (5.2) and (5.12) use the convention without it.
5. **Arbitrary D3 positions (conjecture O6, checked).** Away from star-like positions, plus-leg branes can sit downstream of some junctions. Computing the index then means moving plus-leg branes too. That can produce constituents with two composite branes, including strings of non-primitive charge, where the primitive rule does not apply as stated.
   - With rule R4 extended to strings of any charge, the web count with finite branes (`smwc.webs.web_count`) satisfies the rules at every generic configuration. An all-branes-moving implementation agrees with it everywhere tested.
   - Sen's examples (arXiv:1203.4889 §5: the Stern–Yi network with (0, s) strings, and his Example 2 with a (2, 0) string) show that strings of non-primitive charge contribute exactly their tropical multiplicities at leading order, through the semi-primitive formula. This supports the conjecture that the leading coefficient of the index is the web count at every generic configuration.
6. **Refined version (claim T17).** For his refined index B₁(y, z), Sen gives the motivic primitive rule, with jump (−1)^{m+1}[m]_y. With that rule the same proof goes through.
   - Replace the weights m by [m]_t; the refined tropical vertex is position-independent (Filippini–Stoppa; Bousseau).
   - So the refined index at the star is the Block–Göttsche refined count. That equals T15's refined double copy (C3) and T10's refined amplitude (C1).
7. **Both sides of the star.** GLMS's §7 uses D3-branes on both sides (incoming and outgoing hard legs). The theorem covers any signs of ω: legs with ω_a < 0 are branes whose strings point the other way. Whether GLMS's identification of amplitude and index extends to those frames is their claim, not ours.

## 6. Evidence (exact arithmetic)
All with `tools/check_glms_index.py`: seed 11 (`--plan 2:40,3:40,4:40,5:40 --refined-max 5`), seed 12 (`--plan 6:12`) and seed 13 (`--plan 5:6 --refined-max 6`). Plus-leg charges are primitive, in the one-incoming, mixed and surrounding regions: 40 points per region for n = 3–6 and 12 for n = 7. Every check passed.

| Check | Points | Result |
|---|---|---|
| Star (star-like, verified exactly): web count, for every choice of root = GLMS's rules, minus-leg brane moving = B11 | 476, n = 3–7 | 476/476 |
| A second, independent perturbation of the star: web count = rules = B11 | 476 | 476/476 |
| Some web at the star has an edge of non-primitive charge (a statistic) | n = 4: 94/120; n = 5: 117/120; n = 6, 7: all | — |
| O(1) moves of the star (web count ≠ M_n at 186 of 476): rules with the minus-leg brane moving = web count | 439 (where its empty start exists) | 439/439 |
| O(1) moves: rules with every brane moving, strings of composite charge counted 1 = web count (conjecture O6) | 476 | 476/476; a non-primitive string was needed at 82 |
| Index vs position x of the minus-leg brane = F(L; θ(x)) (T9); 0 far upstream, M_n far downstream | 2,856 positions, n = 3–7 | 2,856/2,856 |
| Refined rule [m]_t at the star = T10's refined amplitude, t = 2, 5/3 | 338 points, n = 3–6 | 676/676 |
| GLMS §5.3 example | 1 | 24 = 24 = 9 + 15 |
| CI: `test_T16_*` (five tests) | small | pass, about 2 s |

## 7. Prior art and credit
- **GLMS** (arXiv:2608.25239): the amplitude–index relation, the star configuration, the primitive rule and the decay-chamber evaluation. They expected the match in all chambers.
- **Sen** (arXiv:1203.4889): the indices, their wall-crossing formulae, and the method of computing them everywhere by crossing walls from configurations with no quarter-BPS webs. Explicit examples (Stern–Yi networks) are products of junction factors. He writes that there is no closed form, because the answer depends on the region of moduli space.
- **String webs as tropical curves** is known as geometry: Ray, arXiv:0804.1870 (as spines of amoebas), with earlier remarks by Bergman–Kol and in the 5-brane web literature (Aharony–Hanany–Kol). Ray suggests counting webs through subdivisions of Newton polygons; he does not use multiplicities or wall-crossing.
- **Zenkevich** (arXiv:2512.24988) relates line operators and wall-crossing of string networks to quantum toroidal algebras.
- **Not found** (searched 30 Nov 2026; see PRIOR_ART.md): the index computed by Sen's rules as the Mikhalkin-weighted count of webs with ends on the D3-branes; its equality with GLMS's amplitude outside the decay chamber; the reading of T9's flow function as the index; and the parity obstruction to GLMS's footnote 6 together with the path that avoids it.

## 8. Open
- Derive R1–R4 for GLMS's 1+1-dimensional problem (their open question).
- Prove the conjecture of Remark 5 (all generic D3 positions).
- An independent review of this proof (pending).
