# T-02 — Several incoming gravitons: find the structure

**Kind:** research · **Difficulty:** hard · **Status:** solved 29 Nov 2026 (proof in [docs/several-incoming.md](../docs/several-incoming.md); human review wanted)

## Result
- **Theorem (T7).** In every generic configuration, whatever the signs of ω, the amplitude equals:
  - the tropical count; and
  - the Kontsevich–Soibelman coefficient of the ray of P for the lines ℝ·λ̃_a, which now point in **all** directions.
- **Where the one-incoming picture breaks.** B11 is SL₂(ℝ)-invariant. So whenever the plus legs lie in a half-plane, the one-incoming results hold verbatim (T8), whatever the signs of ω. The genuinely new configurations are the **surrounding** ones, where the plus legs positively span the plane. There the bracket quiver has an oriented cycle, and the naive Euler characteristic V̄ fails at every sampled point.
- **Structure (T9).** B11 is a flow / Coulomb-branch-type formula:
  - the wall function of class S at **any** stability θ is F(S; θ) = Σ_π χ_θ(Q_π) ∏_B A(B), with potential-free indices χ of block quivers;
  - the constituent invariants A(B) are fixed by vanishing at the attractor point;
  - GLSSW's nested retarded vertices are exactly these attractor-side indices.
- All three candidate ideas from the original card were right:
  - a scattering diagram with incoming lines in all directions;
  - attractor-type invariants of sub-blocks, giving a flow / Coulomb-branch formula;
  - quivers with oriented cycles (the cluster scattering diagram of the bracket form; a DT reading with a potential is not claimed).

## Deliverable and acceptance
`contrib/claude/T-02/candidate.py` (the all-directions coefficient, `smwc.scattering.ks_all_directions`):
```bash
python tools/check_formula.py contrib/claude/T-02/candidate.py --region general --n 4 5 6 --points 100       # PASS
python tools/check_formula.py contrib/claude/T-02/candidate.py --region one-incoming --n 4 5 6 --points 100  # PASS
python tools/check_formula.py contrib/claude/T-02/candidate.py --region surrounding --n 4 5 6 --points 100   # PASS
python tools/check_formula.py contrib/claude/T-02/candidate.py --region surrounding --n 7 8 --points 30 --fast  # PASS
```

## Related
- The Lw₁₊∞ connection: GLSSW's Ward identity holds in all kinematics (claim T11, [docs/lw-infinity.md](../docs/lw-infinity.md)).

## Follow-ups (new tasks welcome)
- **Review.** A human check of the proof, especially Lemma 2 (jump rule) and Step 3 (tropical jumps).
- **Lean.** Lemma 2 and Proposition 4 are finite combinatorics on trees, a natural extension of T-04.
- **O3.** Prove M_n ≥ 1 in surrounding configurations.
- **O4.** The refined version in all kinematics (potential-free Poincaré polynomials ↔ Block–Göttsche).
- **Physics.** What GLMS's index does in surrounding configurations (O2).

## Prior-art notes
- Kehoe's root-cone paper treats the general region combinatorially: chamber classification and a five-point formula outside the decay region. Read it and credit it.
- Gross–Pandharipande–Siebert prove tropical count = scattering coefficient for lines in any directions.
