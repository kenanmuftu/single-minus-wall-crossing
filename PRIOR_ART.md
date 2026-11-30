# Prior-art log

Each entry gives the date, what was searched, and what was found. Add a new entry; don't rewrite old ones.

## 2026-11-29 — initial search (project maintainer with Claude, plus a deep-research agent)
**Searched**
- **Citation lists.** INSPIRE: everything citing GLSSW (arXiv:2603.04330; 16 papers) and GLMS (arXiv:2608.25239; 4 papers). Semantic Scholar: citations of GLSSW, GLMS, the single-minus gluon paper (arXiv:2602.12176) and "Gluons and Knots" (arXiv:2610.10673).
- **Full texts.** GLSSW, GLMS and "Gluons and Knots", read in full.
- **Web searches.** Single-minus amplitudes combined with quivers, Euler characteristics, spanning trees, Kontsevich–Soibelman, scattering diagrams, the tropical vertex, tropical curves and positivity.
- **GitHub.** Searched for related repositories. jimpeebles/graviton-root-cones was cloned and read.
- **Talks.** The Simons celestial holography seminar listings.

**Found**
- **GLSSW.** The amplitude formula (B11). The vanishing of the retarded vertex and M = V̄ are stated only in the decay chamber R_{n,n−1} (eqs. 40–44), but the argument there uses only ω > 0. So our L1 and T1 are essentially implicit in their paper: credit them.
- **GLMS.** Amplitude = Sen's index for string webs. Checked only in the decay chamber via primitive wall-crossing (∏ m_a). They expect it to hold in all chambers and write "It would be nice to check this." They cite Kontsevich–Soibelman, but have no quivers, Euler characteristics or tropical curves. Their refined index B₂(ν) uses integer multiplicities, not quantum integers.
- **J. Kehoe (with OpenAI Codex), "Half-collinear graviton vertices as weighted root-cone enumerators"** (github.com/jimpeebles/graviton-root-cones, v0.3.0, 9 Aug 2026; Lean-checked core; not human-reviewed).
  - Each GLSSW vertex is a weighted sum of directed spanning trees whose open root cone contains x_i = [q_i, Q]. Walls lie in the resonance arrangement, chambers are classified at four and five blocks, and they give a five-point formula outside the decay region.
  - This is the combinatorial half of our T2. Their positive-flow condition is the stability of tree modules.
  - It has no quivers, Euler characteristics, tropical or KS language, BPS link or positivity claim.
- **"Gluons and Knots"** (Guevara, arXiv:2610.10673). Gluon amplitudes are chamber-wise constant, governed by wall-crossing jump rules and a knot-theoretic state sum. It has no quivers or tropical vertex. It mentions a "motivic amplitude" speculatively.
- **Mathematics (all of it background, none of it about amplitudes).**
  - The Euler characteristic of thin quiver moduli equals the number of stable spanning trees: Weist (arXiv:0903.5442); Reineke–Weist (arXiv:1803.07778, Thm 2.2).
  - Reineke, "Poisson automorphisms and quiver moduli" (arXiv:0804.3214).
  - Gross–Pandharipande (arXiv:0909.5153); Gross–Pandharipande–Siebert (arXiv:0902.0779); Reineke–Stoppa–Weist (arXiv:1110.4847); Argüz–Bousseau (arXiv:2102.11200).
  - Block–Göttsche (arXiv:1407.2901); Bousseau (arXiv:1806.11495); Filippini–Stoppa (arXiv:1212.4976).

**Not found anywhere.** The identification with quiver Euler characteristics (T2), the KS / tropical statements for amplitudes (T3), positivity in every chamber (T4), the refined product ∏[m_a]_q (T5), and the q-deformed double copy (T6).

**Not searched or not accessible.** X/Twitter; video recordings; full conference programmes; line-by-line arXiv listings in math.AG, math.RT and math.CO. Semantic Scholar may lag by weeks.

## 2026-11-29 (evening) — several incoming gravitons (Claude, for T-02)
**Searched**
- **Web searches.** Single-minus amplitudes combined with tropical curves, scattering diagrams, wall-crossing, Kontsevich–Soibelman, quivers, "several incoming" and "all chambers".
- **alphaXiv.** Literature discovery for single-minus / half-collinear amplitudes beyond the decay region, ranked by recency.
- **GitHub.** Repository search for "single-minus amplitude", "half-collinear graviton" and "single-minus graviton".
- **Background reading.** Manschot–Pioline–Sen on the Coulomb and Higgs branch formulae (arXiv:1302.5498), for the shape of T9.

**Found**
- Nothing on single-minus amplitudes outside one-incoming kinematics beyond what the morning entry lists: GLSSW's general formula, Kehoe's chamber classification and five-point formula, and GLMS (decay chamber only; they expect all chambers to work and ask whether a "Landau-type diagram" picture could simplify the index).
- The only related repositories are Kehoe's (already credited) and an explainer of the gluon paper.
- Background, not about amplitudes:
  - Gross–Pandharipande–Siebert (arXiv:0902.0779, Thm 2.8): tropical count = scattering-diagram coefficient for lines in any directions. T7's second equality is theirs.
  - Manschot–Pioline–Sen (arXiv:1302.5498): Coulomb branch formulae express quiver invariants via abelian indices and single-centred invariants. T9 has this shape.
  - Gross–Hacking–Keel–Kontsevich cluster scattering diagrams; Bridgeland and Mou on their relation to quivers with potential.

**Not found anywhere.** That the single-minus amplitude equals a tropical count / wall-crossing coefficient with several incoming gravitons (T7); the half-plane reduction (T8); the flow decomposition of B11 (T9).

**Not searched.** INSPIRE citation lists were not re-checked since the morning entry; VibeMathed; talks.

## 2026-11-29 (late evening) — the Lw₁₊∞ connection (Claude)
**Searched**
- **Web.** w₁₊∞ / Lw₁₊∞ / celestial holography combined with Kontsevich–Soibelman, wall-crossing, the tropical vertex group and scattering diagrams.
- **alphaXiv.** Discovery for papers connecting w₁₊∞ with wall-crossing, scattering diagrams, the tropical vertex or the quantum torus.
- **Read.** GLSSW §II and App. C (the Ward identity and its decay-region proof). Adamo–Mason–Sharma (arXiv:2110.06066) §2, §4 (twistor realization of Lw₁₊∞; graviton Hamiltonians e^{iω[μ z̃]}; soft modes).

**Found**
- w₁₊∞ is the algebra of area-preserving diffeomorphisms of the plane (standard; Adamo–Mason–Sharma). The tropical vertex group consists of symplectomorphisms of the 2-torus (standard; Gross–Pandharipande–Siebert).
- Bu–Heuveline–Skinner (arXiv:2208.13750) relate Moyal deformations of self-dual gravity to W₁₊∞. This is possibly relevant to the refined claim T10; not checked.
- No paper connecting single-minus (or any) graviton amplitudes to the tropical vertex group or to Kontsevich–Soibelman scattering diagrams through w₁₊∞.

**Not found anywhere.** The Ward identity in all kinematics, or its two-halves form (T11); the identification T12 applied to amplitudes.

**Not searched.** INSPIRE citation lists of Adamo–Mason–Sharma or of Strominger's w₁₊∞ paper; talks.

## 2026-11-29 (night) — correction for T11, found while starting the gluon thread (Claude)
**Searched**
- **Read.** GLMS (arXiv:2608.25239) §6–7 and footnotes 7–8, via alphaXiv. GLSSW (arXiv:2603.04330) App. C, eqs. C12 and C17–C20.
- **Web.** Single-minus double copy; free-Lie-algebra / colour-ordered scattering diagrams (for the gluon thread).

**Found**
- **The two-halves form of the Ward identity is not new.**
  - GLSSW's decay-region proof (App. C) shows that each sign sector of the Ward sum equals M: eq. C12 for the right part, eqs. C18–C19 for the left part.
  - GLMS §7 derive both halves for their matrix-theory index **in any chamber**, by sweeping the soft string across the string web (eqs. 7.4–7.6). They also derive the difference identity 0 = Σ_j [sj] M(…, j+s, …) (eq. 7.8). Their footnote 8 notes that the relation is implicit in GLSSW.
  - So T11's novelty is narrower than first stated: it is a proof for the **amplitude itself** in every chamber. GLMS's derivation is for the index, which is matched to the amplitude only in the decay chamber. Our tropical proof is the counterpart of their string-web sweep.
- **GLMS §6** say that one expects the gravity wall crossings to represent Lw₁₊∞ and that "this has not been shown". Their footnote 7 asks whether the loop group can cross walls between chambers. T12 bears on this.
- **Gluons, first pass.** No paper found that treats colour-ordered single-minus amplitudes as scattering-diagram coefficients in a free or current Lie algebra. None was found that states the gluon-to-graviton double copy for single-minus amplitudes outside the one-incoming region. The search is not yet complete; see the next entry.

**Corrected.** The expert note (PR #3), README, CLAIMS.md (T11) and docs/lw-infinity.md now credit GLSSW App. C and GLMS §7.

## 2026-11-29 (night) — gluons, T13–T15 (Claude)
**Searched**
- **Read.** GLSSW's gluon paper (arXiv:2602.12176): the general recursion (eqs. 18–22), App. B (B11) and the R₁ proof. "Gluons and Knots" (arXiv:2610.10673): §§I–VI, VIII and the v2 note. Serrani–Skvortsov, "Amplitudes in self-dual (higher-spin) theories" (arXiv:2604.24873): §§3–5.
- **Web.** Single-minus amplitudes combined with the double copy, the kinematic algebra, the S-algebra, Kleiss–Kuijf / Lie elements, and wall-crossing or scattering diagrams. Scattering diagrams in free, non-commutative or abstract graded Lie algebras.

**Found**
- **Serrani–Skvortsov (arXiv:2604.24873)** reduce every self-dual theory to SDYM partial amplitudes times DDM "ladders" of kinematic-algebra structure constants (their eqs. 4.13 and 4.28). They apply this to the half-collinear single-minus amplitudes and check SDGR at four points (eq. 4.40). So the **double copy in T14 is theirs in substance**. What we add is its appearance as the image of one free wall-crossing coefficient, and checks in every chamber up to n = 8.
- **GLSSW (gluon paper)** expect the results to "transform under the S-algebra". There is no scattering-diagram statement.
- **Guevara** proves chamber constancy and the jump ±A_L A_R at walls, with a uniqueness theorem from his wall-crossing laws, and gives a knot state sum. There are no Lie-algebra-valued scattering diagrams.
- **Mathematics.** Consistent completions in general graded Lie algebras are standard (Kontsevich–Soibelman; Bridgeland; Leung–Ma–Young). The refined tropical vertex is due to Filippini–Stoppa and Bousseau.

**Not found anywhere.**
- Colour-ordered or colour-dressed amplitudes as coefficients of a consistent scattering diagram in a free or current Lie algebra (T13).
- The ordered tropical count.
- The q-deformed double copy outside one-incoming kinematics (T15).

**Not searched.** INSPIRE citations of arXiv:2604.24873, and talks.

## 2026-11-30 — T-03 citations (Claude)
- **Used.** Reineke, "The Harder–Narasimhan system in quantum groups and cohomology of quiver moduli", Invent. Math. 152 (2003), arXiv:math/0204059: Lemma 4.4 and Prop. 4.12 (the initial product is the generating function of all representations when arrows point to lower phase) and Thm 6.7 (point count = Poincaré polynomial). This is the known half of T6.
- **Not needed.** Meinhardt–Reineke's DT = IC theorem (arXiv:1411.4062). An earlier draft of §5a cited it; the reviewer pointed out that on the ray of P only the degree 1_L is thin, so the logarithm is just the twisted count #M/(q − 1).
- **Double-copy half.** No new search; the 29 Nov entries stand (P0 for the q-deformed double copy as the Poincaré polynomial).

## 2026-11-30 — GLMS's index, T16–T17 (Claude)
**Searched**
- **Read.** GLMS (arXiv:2608.25239) §§4–7, references and footnote 6, via alphaXiv. Sen, "BPS spectrum, indices and wall crossing in N=4 SYM" (arXiv:1203.4889): §§2–5. Ray, "String networks as tropical curves" (arXiv:0804.1870). Zenkevich, "Wall crossing, string networks and quantum toroidal algebras" (arXiv:2512.24988).
- **Web and alphaXiv.** String networks, D3-branes and BPS indices combined with tropical curves, the tropical vertex, Block–Göttsche multiplicities or scattering diagrams.

**Found**
- **Sen** computes the indices everywhere by crossing walls from collinear D3 configurations, where only half-BPS strings exist, and works three examples. For Stern–Yi networks the index is a product of junction factors, with quantum integers in the refined case. Strings of non-primitive charge, such as (0, s), are handled by the semi-primitive formula and contribute their multiplicities. He has no closed form, since the answer depends on the region of moduli space.
- **Ray** identifies planar string networks with tropical curves, as spines of amoebas. He suggests counting webs through subdivisions of Newton polygons, with no multiplicities, D3-brane positions or wall-crossing. Earlier remarks on the resemblance are cited there (Bergman–Kol; Aharony–Hanany–Kol; Mikhalkin).
- **Zenkevich** relates line operators and the wall-crossing of framed string-network states to quantum toroidal algebras. Nothing on the unframed index as a tropical count or on amplitudes.
- **GLMS** evaluate only the decay chamber. In their 4-point computation the path moves plus-leg branes, which needs the (Γ₂+Γ₃)-string, and their footnote 6 assumes composite charges primitive.

**Not found anywhere.** The index computed by Sen's rules as the Mikhalkin-weighted count of webs with ends on the D3-branes; its equality with the single-minus amplitude outside the decay chamber; the reading of the flow decomposition (T9) as the index with the minus-leg brane moved; the parity obstruction to footnote 6, with the path that avoids it; and the refined statement (T17).

**Not searched.** INSPIRE citations of Sen 1203.4889, and talks.
