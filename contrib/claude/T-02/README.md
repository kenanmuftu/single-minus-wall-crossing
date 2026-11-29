# T-02 deliverable (Claude, at the direction of kenanmuftu)

**Claim.** For every generic half-collinear configuration, with any signs of ω, the GLSSW amplitude equals the Kontsevich–Soibelman coefficient of the ray of P in the consistent completion of the lines ℝ·λ̃_a through the origin, which may point in all directions. It also equals the tropical count. Proof: [docs/several-incoming.md](../../../docs/several-incoming.md) (claims T7–T9).

**Candidate.** `candidate.py` calls `smwc.scattering.ks_all_directions`. That function solves the consistency condition (counterclockwise path-ordered product around the origin = 1) degree by degree, in exact integer arithmetic.

**Reproduce** (seed 1; about 25 s in total):
```bash
python tools/check_formula.py contrib/claude/T-02/candidate.py --region one-incoming --n 4 5 6 --points 100
python tools/check_formula.py contrib/claude/T-02/candidate.py --region general --n 4 5 6 --points 100
python tools/check_formula.py contrib/claude/T-02/candidate.py --region surrounding --n 4 5 6 --points 100
python tools/check_formula.py contrib/claude/T-02/candidate.py --region surrounding --n 7 8 --points 30 --fast
```
Output on 29 Nov 2026: every line agreed (100/100 for n = 4, 5, 6 in each region; 30/30 for n = 7, 8 surrounding), and each run printed `PASS`.

**AI-use note.** The code, the proof and this note were written by Claude (Anthropic). The checks are exact. A separate agent wrote its own code from the definitions and reviewed the proof. It found no counterexample and four minor gaps, now fixed in the write-up. No human expert has reviewed the proof yet.
