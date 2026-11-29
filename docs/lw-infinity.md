# The Lw₁₊∞ connection: GLSSW's Ward identity holds in all kinematics (29 Nov 2026)

**Status.**
- Theorem 3 has a proof sketch, built on Theorem 1 of [several-incoming.md](several-incoming.md), and exact numerical checks for n = 4–7.
- Section 1 is an interpretation, based on standard twistor facts.
- Section 4 is a numerical observation.
- No human expert has reviewed any of it. An independent AI re-check is recorded at the end.

## Summary
GLSSW (arXiv:2603.04330, §II and App. C) rebuild the amplitude in the decay region from an Lw₁₊∞ Ward identity. They had to **assume** that identity for single-minus amplitudes, and they could use it only in the decay region (footnote 1: "We do not know if this is possible outside of the decay region").
1. **Same algebra.** In half-collinear kinematics, the part of Lw₁₊∞ that acts on the gravitons is the Lie algebra of the Kontsevich–Soibelman / tropical vertex group. That is the algebra in which Theorem 1 computes the amplitude (§1).
2. **The Ward identity is true everywhere (T11).** For the actual amplitude (B11), their identity holds in every generic configuration, whenever the inserted leg is soft enough not to cross a wall. More strongly, it splits into **two halves, each separately true**; their eq. (22) is the average of the two (§2–3).
3. **Their bootstrap does not extend by itself (O5).** Soft recursion plus analyticity inside chambers fails to reach many chambers from n = 6 on, especially surrounding ones. What determines the amplitude there is the full consistency of the same algebra, i.e. Theorem 1 (§4).

## 1. The algebra (claim T12; an interpretation)
- **Lw₁₊∞ on twistor space.** w₁₊∞ is the Lie algebra of Poisson (area-preserving) diffeomorphisms of the twistor fibre ℂ² ∋ μ, with {f, g} = ε^{α̇β̇} ∂_α̇ f ∂_β̇ g. Lw₁₊∞ is its loop algebra over the twistor line (Adamo–Mason–Sharma, arXiv:2110.06066, §2).
- **Gravitons as Hamiltonians.** A positive-helicity momentum eigenstate at the point λ = z of the twistor line has Čech representative ∝ e^{iω[μ z̃]}/⟨λ z⟩ (their eq. 4.7). Its soft (ω → 0) Taylor coefficients are the generators w^p_m (their eq. 4.10).
- **Half-collinear kinematics** means ⟨ij⟩ = 0 for all legs, so every graviton sits at the **same** point λ = z. The Hamiltonians are then plane waves e_a := e^{i[μ λ̃_a]} on a single fibre, and
  {e_a, e_b} = −[λ̃_a λ̃_b] e_{a+b}.
- **Identification.** Up to normalization of the generators (e_a ↦ −e_a), this is [e_a, e_b] = [ab] e_{a+b}. It is the Lie algebra of the tropical vertex group: symplectomorphisms of the 2-torus, with z^m ↔ e_m, as in Gross–Pandharipande–Siebert and in `smwc.ks` and `smwc.scattering` (where the bracket is det(a, b) = −[ab]; a reflection of the plane maps one to the other).
- **Theorem 1 restated.** The amplitude is the coefficient of e_P in the consistent factorization of the product of the gravitons' own plane-wave group elements.
- **Consistency check.** GLSSW describe their Ward identity as the tower of operators "generating the shift λ̃_i → λ̃_i + λ̃_s". In this algebra that is the action of e_{λ̃_s}, which shifts a charge by λ̃_s and multiplies by the bracket.
- **Speculation (not checked).**
  - Penrose's nonlinear graviton glues twistor space with fibrewise canonical transformations, and a scattering diagram is fibrewise gluing data whose consistency is a cocycle condition. Theorem 1 may be a half-collinear shadow of that construction.
  - The refined (q-) version (claim T10) would correspond to the Moyal-deformed algebra (cf. Bu–Heuveline–Skinner, arXiv:2208.13750).

## 2. Statement (claim T11)
Notation:
- Plus legs l_a = λ̃_a (a ∈ L, any signs of ω) and P = Σ l_a. The minus leg n has λ̃_n = −P.
- Pick a plus leg s and let L' = L ∖ {s}.
- For i ∈ L', M_ŝ^{(i)} is the amplitude of L' with l_i replaced by l_i + l_s. For i = n, M_ŝ^{(n)} is the amplitude of L' itself.
- [s n] = [l_s, −P]. Note that Σ_{i ∈ L' ∪ {n}} [s i] = [l_s, −l_s] = 0.

**Theorem 3 (soft Ward identity, all kinematics).** Suppose the configuration is generic, and scaling l_s to t·l_s with t from 1 down to 0⁺ changes the sign of no bracket of disjoint subset sums (`smwc.ward.soft_adjacent`). Then
M(L) = Σ_{i ∈ L'∪{n}, [s i] > 0} [s i] · M_ŝ^{(i)} = Σ_{i ∈ L'∪{n}, [s i] < 0} |[s i]| · M_ŝ^{(i)}.
In particular, GLSSW's eq. (22) holds: M(L) = ½ Σ_{i ≠ s} |[s i]| M_ŝ^{(i)}.

For a hard leg (a wall is crossed) the identities generally fail, as GLSSW anticipated.

## 3. Proof sketch (via Theorem 1: M = tropical count, for any generic offsets)
Write l_s = ε u with u fixed. Choose the offset of leg s to be c_s = ε γ. Then its line ℓ_s = {[u x] + γ = 0} does not depend on ε.
- **Setup.** Fix generic offsets c_a for a ∈ L'. Let R be a disk containing every vertex of every tropical curve of every class T ⊆ L' (finitely many curves). Choose |γ| so large that ℓ_s misses R and all intersection points of the finitely many relevant lines and rays. Then take ε small, depending on γ.
- **Where leg s can attach.** In a curve of class L, every vertex of a sub-curve not containing s lies in R. So the vertex v_s where leg s joins lies on ℓ_s, outside R.
  - If v_s joins s to a sub-curve of class T with |T| ≥ 2, the merged edge (charge m_T + εu) continues outward, away from R. It can then only be the outgoing root (T = L').
  - Otherwise T = {i} is a single leg. Then v_s = ℓ_i ∩ ℓ_s, and the merged edge runs back toward R along ℓ'_i = {[l_i + l_s, x] + c_i + c_s = 0}, which is within εγ of ℓ_i.
  - Two outward rays from R cannot meet far away (generic directions), which rules out every other pattern.
- **Which outer ends ℓ_s meets.** The incoming end of leg i runs from its vertex in direction −l_i, and it meets ℓ_s iff sign([s i]) = sign(γ). The root ray of a class-L' curve runs in direction P − l_s, and it meets ℓ_s iff sign([s n]) = sign(γ).
- **Bijections.**
  - *Leg i, [s i]γ > 0.* Class-L curves in which s joins leg i correspond to class-L' curves of the shifted configuration (offset c_i + εγ for the merged leg). Split, or merge, its incoming end at the point ℓ_i ∩ ℓ_s, which lies on ℓ'_i upstream of the vertex. The extra vertex contributes multiplicity |[l_i, l_s]|.
  - *The root, [s n]γ > 0.* Class-L curves whose root vertex joins s correspond to class-L' curves of L' whose root ray meets ℓ_s. The extra vertex contributes |[P − l_s, l_s]| = |[s n]|.
- **Counting.** Tropical counts do not depend on generic offsets (GPS Prop. 2.7; also Theorem 1 of the companion note). So, for γ > 0,
  M(L) = Σ_{[s i] > 0} [s i] M_ŝ^{(i)},
  and for γ < 0 the same with [s i] < 0. This holds for all small ε.
- **From small ε to the whole soft region.** Along the path t·l_s, no bracket of disjoint subset sums of L changes sign (hypothesis). These signs fix the chamber of M(L) and of every shifted configuration, so both sides are single polynomials in t on (0, 1] and agree for small t. ∎
- **Gaps to close in a full write-up:** explicit bounds for "γ large, then ε small"; that the shifted configurations stay generic; the general-position statements.

## 4. How far the soft bootstrap reaches (open problem O5; numerical)
- **Their method.** The Ward identity fixes M on a soft region; analyticity extends it through the surrounding chamber.
- **Test.** At a point and a leg s, check that M stays a single polynomial along the straight path t·l_s, t: 1 → 0⁺ (`smwc.ward.soft_reachable`; `tools/soft_reachability.py`). Points where this holds for some leg are reachable by their method along such paths.

| n | decay | one-incoming interior | half-plane, mixed ω | surrounding |
|---|---|---|---|---|
| 4 | 35/35 | — | 34/34 | 11/11 |
| 5 | 11/11 | 27/27 | 18/18 | 16/21 |
| 6 | 1/1 | 20/28 | 7/9 | 2/16 |
| 7 | — | 8/11 | 3/6 | 1/8 |

- **Reading.** From n = 6 on, most surrounding points, and a fair share of one-incoming ones, are not reachable this way.
- The amplitude is nevertheless determined there, by the full consistency (wall-crossing) of the same algebra (Theorem 1).
- So Lw₁₊∞ does fix the amplitude in general kinematics, but at the level of the group's consistency, not by soft recursion plus analyticity alone.
- **Caveat.** Only straight single-leg paths were tested; cleverer paths might reach more.

## Evidence (exact arithmetic)
| Check | Points | Result |
|---|---|---|
| GLSSW eq. (22), very soft leg, all region types, n = 4–7 | 264 | all hold |
| Both halves separately, `soft_adjacent` points, n = 5–7 | 185 | all hold |
| Both halves against B11 itself (resummed), n = 4–6 | 75 | all hold |
| Looser softness (some walls crossed), n = 4–7 | 200 | 3 failures, all with a wall crossed |
| Hard leg: eq. (22) holds at | 52 decay / 58 interior / 51 half-plane / 39 surrounding | 46 / 1 / 24 / 9 |

## Not yet done
- A careful write-up of §3, and human review.
- Lean.
- Whether some non-straight soft path reaches every chamber (O5).
- The twistor-gluing interpretation and the Moyal connection.

## Independent re-check
Pending.
