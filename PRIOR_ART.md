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
