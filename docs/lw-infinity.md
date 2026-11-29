# The Lw₁₊∞ connection: GLSSW's Ward identity holds in all kinematics (29 Nov 2026)

**Status.**
- Theorem 3 has a proof sketch, built on Theorem 1 of [several-incoming.md](several-incoming.md), and exact numerical checks for n = 4–7.
- Section 1 is an interpretation, based on standard twistor facts.
- Section 4 is a numerical observation.
- No human expert has reviewed any of it. An independent AI agent re-checked everything with its own code and reviewed the proof (end of document). It found no counterexample, and its gaps are fixed.

## Summary
GLSSW (arXiv:2603.04330, §II and App. C) rebuild the amplitude in the decay region from an Lw₁₊∞ Ward identity. They had to **assume** that identity for single-minus amplitudes, and they could use it only in the decay region (footnote 1: "We do not know if this is possible outside of the decay region").
1. **Same algebra.** In half-collinear kinematics, the part of Lw₁₊∞ that acts on the gravitons is the Lie algebra of the Kontsevich–Soibelman / tropical vertex group. That is the algebra in which Theorem 1 computes the amplitude (§1).
2. **The Ward identity is true everywhere (T11).** For the actual amplitude (B11), their identity holds in every generic configuration, whenever the inserted leg is soft enough not to cross a wall. More strongly, it splits into **two halves, each separately true**; their eq. (22) is the average of the two (§2–3).
   - **Credit (added 29 Nov, late).** The two-halves form is **not new**. GLSSW's own decay-region proof shows that each sign sector equals M (their App. C, eqs. C12 and C18–C19). GLMS (arXiv:2608.25239, §7, eqs. 7.4–7.8) derive both halves for their matrix-theory index in any chamber, by sweeping the soft string across the string web, and note in their footnote 8 that it is implicit in GLSSW.
   - What T11 adds is a proof for the **amplitude itself** in every chamber, through Theorem 1. GLMS's argument is for the index, which is matched to the amplitude only in the decay chamber.
   - Our proof (§3) is the tropical counterpart of GLMS's string-web sweep: string webs are tropical curves.
3. **Their bootstrap does not extend by itself (O5).** Soft recursion plus analyticity inside chambers fails to reach many chambers from n = 6 on, especially surrounding ones. What determines the amplitude there is the full consistency of the same algebra, i.e. Theorem 1 (§4).

## 1. The algebra (claim T12; an interpretation)
- **Lw₁₊∞ on twistor space.** w₁₊∞ is the Lie algebra of Poisson (area-preserving) diffeomorphisms of the twistor fibre ℂ² ∋ μ, with {f, g} = ε^{α̇β̇} ∂_α̇ f ∂_β̇ g. Lw₁₊∞ is its loop algebra over the twistor line (Adamo–Mason–Sharma, arXiv:2110.06066, §2).
- **Gravitons as Hamiltonians.** A positive-helicity momentum eigenstate at the point λ = z of the twistor line has Čech representative ∝ e^{iω[μ z̃]}/⟨λ z⟩ (their eq. 4.7). Its soft (ω → 0) Taylor coefficients are the generators w^p_m (their eq. 4.10).
- **Half-collinear kinematics** means ⟨ij⟩ = 0 for all legs, so every graviton sits at the **same** point λ = z. The Hamiltonians are then plane waves e_a := e^{i[μ λ̃_a]} on a single fibre. With the ε of the Poisson bracket matching the ε of [ , ],
  {e_a, e_b} = −[λ̃_a λ̃_b] e_{a+b} = det(λ̃_a, λ̃_b) e_{a+b}.
- **Identification.** This is exactly the bracket used in `smwc.ks` and `smwc.scattering`, i.e. the Lie algebra of the tropical vertex group: symplectomorphisms of the 2-torus, with z^m ↔ e_m (Gross–Pandharipande–Siebert). With the opposite ε convention the sign flips, which is a reflection of the plane.
- **Two qualifications.**
  - Plane waves are not polynomials, so they live in a completion of w₁₊∞: their Taylor coefficients are the polynomial generators.
  - For integer λ̃ the charges lie in ℤ², which is the tropical vertex group proper. For generic real λ̃ they generate a lattice of rank up to n−1 with the pulled-back form, which is the setting of Gross–Hacking–Keel–Kontsevich scattering diagrams. Theorem 1 is the same in both settings.
- **Theorem 1 restated (interpretation).** The amplitude is the coefficient of e_P in the consistent factorization of the product of the gravitons' own plane-wave group elements.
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
- **Order of choices.** Fix generic offsets c_a for a ∈ L'. Let R be a disk containing every vertex of every tropical curve of every class T ⊆ L', including those of the shifted configurations for small ε (finitely many curves, moving continuously). Choose γ generic, with |γ| so large that ℓ_s misses R. Then take ε small, depending on γ.
  - γ must be generic, not merely large: some coincidence conditions involve classes C = B ∪ {s} and shrink like ε.
- **Where leg s can attach.** In a curve of class L, every vertex of a sub-curve not containing s lies in R. So the vertex v_s where leg s joins lies on ℓ_s, outside R.
  - **Monotonicity, which is where softness enters.** For every class C disjoint from T ∪ {s}, the function θ_C(x) = [m_C, x] + c(C) changes along an edge of charge m_T + εu at rate [m_C, m_T + εu]. By the no-wall hypothesis this rate has the same sign as [m_C, m_T].
  - If v_s joins s to a sub-curve of class T with |T| ≥ 2, that sub-curve's root ray left R in direction m_T. So every such θ_C is already large at v_s and keeps moving away from 0 along the merged edge. The merged edge therefore meets no line ℓ_C and no further edge, so it can only be the outgoing root (T = L').
  - Otherwise T = {i} is a single leg, and v_s = ℓ_i ∩ ℓ_s. By the same monotonicity, run in reverse, the merged edge runs back toward R along ℓ'_i = {[l_i + l_s, x] + c_i + c_s = 0}. Note that ℓ'_i ∩ ℓ_s = ℓ_i ∩ ℓ_s exactly, and ℓ'_i is within εγ of ℓ_i.
  - **The case |L| = 2.** Here the root case and the leg case coincide, and the identity is immediate: M = |[s i]| with M(one leg) = 1, and exactly one of the two terms is positive.
- **Which outer ends ℓ_s meets.** The incoming end of leg i runs from its vertex in direction −l_i, and it meets ℓ_s iff sign([s i]) = sign(γ). The root ray of a class-L' curve runs in direction P − l_s, and it meets ℓ_s iff sign([s n]) = sign(γ).
- **Bijections.**
  - *Leg i, [s i]γ > 0.* Class-L curves in which s joins leg i correspond to class-L' curves of the shifted configuration (offset c_i + εγ for the merged leg). Split, or merge, its incoming end at the point ℓ_i ∩ ℓ_s, which lies on ℓ'_i upstream of the vertex. The extra vertex contributes multiplicity |[l_i, l_s]|.
  - *The root, [s n]γ > 0.* Class-L curves whose root vertex joins s correspond to class-L' curves of L' whose root ray meets ℓ_s. The extra vertex contributes |[P − l_s, l_s]| = |[s n]|.
- **Counting.** Tropical counts do not depend on generic offsets (GPS Prop. 2.7; also Theorem 1 of the companion note). So, for γ > 0,
  M(L) = Σ_{[s i] > 0} [s i] M_ŝ^{(i)},
  and for γ < 0 the same with [s i] < 0. This holds for all small ε.
- **From small ε to the whole soft region.**
  - **Lemma.** B11 is a single polynomial on any region where the signs of all brackets of disjoint subset sums are fixed: its step functions depend only on those signs, and its absolute values are linear there. Along t·l_s it has degree ≤ |L| − 1 in t.
  - By hypothesis no such sign changes along the path, for M(L) or for any shifted configuration (whose subset sums are subset sums of L). So both sides are single polynomials in t on (0, 1], and they agree for small t. ∎
- **A possible sharpening (not pursued).** Replace the no-wall hypothesis by "every term is a single polynomial on (0, 1]".
- **Still to write out in full:** explicit bounds for "γ large and generic, then ε small", and the general-position statements. The shifted configurations are automatically generic, since their subset sums are distinct subset sums of L.

## 4. How far the soft bootstrap reaches (open problem O5; numerical)
- **Their method.** The Ward identity fixes M on a soft region; analyticity extends it through the surrounding chamber.
- **Test.** At a point and a leg s, check that M is **one** polynomial on the whole straight path t·l_s, t: 1 → 0⁺. Every interval between walls is checked, not just the two ends (`smwc.ward.soft_reachable`; `tools/soft_reachability.py`). Points where this holds for some leg are reachable by their method along such paths.
- A weaker check, comparing only the intervals next to t = 1 and t = 0, overcounts. At n = 5 the independent agent found legs whose polynomial agrees at both ends but differs in between. An earlier draft of this table used that weaker check.

| n | decay | one-incoming interior | half-plane, mixed ω | surrounding |
|---|---|---|---|---|
| 4 | 35/35 | — | 34/34 | 11/11 |
| 5 | 13/13 | 27/27 | 18/18 | 13/22 |
| 6 | 1/1 | 22/30 | 7/9 | 3/17 |
| 7 | — | 8/11 | 3/6 | 0/7 |

(`python tools/soft_reachability.py --seed 5 --points 80 80 60 25`; whole-path criterion.)

- **Reading.** Many surrounding points are not reachable this way already at n = 5, and from n = 6 on most are not; a fair share of one-incoming points also fail.
- The amplitude is nevertheless determined there, by the full consistency (wall-crossing) of the same algebra (Theorem 1).
- So, in the reading of §1, Lw₁₊∞ does fix the amplitude in general kinematics, but at the level of the group's consistency, not by soft recursion plus analyticity alone. This sentence is an interpretation, not a theorem.
- **Caveat.** Only straight single-leg paths were tested; cleverer paths might reach more.

## Evidence (exact arithmetic)
| Check | Points | Result |
|---|---|---|
| GLSSW eq. (22), very soft leg, all region types, n = 4–7 | 264 | all hold |
| Both halves separately, `soft_adjacent` points, n = 5–7 | 185 | all hold |
| Both halves against B11 itself (resummed), n = 4–6 | 75 | all hold |
| Looser softness (some walls crossed), n = 4–7 | 200 | 3 failures, all with a wall crossed |
| Hard leg: eq. (22) holds at | 52 decay / 58 interior / 51 half-plane / 39 surrounding | 46 / 1 / 24 / 9 (n = 4 included, where eq. 22 always holds) |
| Independent agent: both halves, soft-adjacent points, \|L\| = 3–6 | 1,910 | all hold |

## Not yet done
- A careful write-up of §3, and human review.
- Lean.
- Whether some non-straight soft path reaches every chamber (O5).
- The twistor-gluing interpretation and the Moyal connection.

## Independent re-check (29 Nov 2026)
A separate Claude agent ran the checks without reading this repository's `src/`, `tests/` or `tools/` or the author's scratch code. It reused, after checking it, the literal B11 / tropical / KS code written earlier by another independent agent. Everything was exact.
- **Theorem 3: 1,910/1,910 soft-adjacent points pass; no counterexample.**
  - Seeds 1101, 2202, 3303 and 7707 cover |L| = 3–6, with all ω > 0, half-plane mixed ω, and surrounding configurations.
  - Soft-adjacency was checked explicitly at every point.
  - M was computed by resummed B11 and checked against the KS coefficient everywhere, and against literal B11 for |L| ≤ 5.
- **Controls.**
  - At hard points both halves held at only 3 of 240. Eq. (22) failed at 177 of 180 points with |L| ≥ 4.
  - At |L| = 3 (n = 4), eq. (22) holds identically, even for hard legs: 4,266/4,266 pairs. This is GLSSW's closed four-point formula, eq. 37.
- **Proof mechanism.** Curves were enumerated at ε = 10⁻¹² and |γ| ≈ 10⁷, both signs of γ, and classified by what leg s joins. Term-by-term, the leg and root bijections held in 346/346 checks, and no other pattern occurred.
- **O5.** The agent's own runs confirmed that most surrounding points are unreachable. It also pointed out that the earlier end-interval check overcounts, which is fixed above.
- **Review verdict.** Theorem 3 is proved given Theorem 1, apart from fixable gaps, all now addressed above:
  - the monotonicity argument replaces "two outward rays cannot meet";
  - the |L| = 2 case;
  - γ must be generic;
  - the polynomiality lemma.

  It confirmed that the sign conditions, bijections, multiplicities and shifted offsets are right. It flagged three overclaims in §1–§4, now qualified: plane waves need a completion of w₁₊∞; real λ̃ give a higher-rank lattice; "Lw₁₊∞ fixes the amplitude" is interpretation.

It is an AI check, not a human one.
