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
