# T-07 deliverable (Claude, at the direction of kenanmuftu)

**Claim.** Put a free letter T_a on each plus leg and take the consistent completion of the lines ℝ·λ̃_a in the current algebra Lie(T) ⊗ ℂ[ℝ²]. The coefficient of the word reverse(α) in the outgoing coefficient C_L is the colour-ordered single-minus gluon amplitude A(n, α). This holds in **all** half-collinear kinematics, any signs of ω.

Each tropical curve contributes ±1 to the colour orders that read it as a planar tree, and 0 to the others. So the amplitude is an **ordered tropical count**: the gluon analogue of the graviton's tropical count, with orientation signs in place of multiplicities. Statement, proof and credits: [docs/gluons.md](../../../docs/gluons.md) (claim T13).

**Candidate.** `candidate.py` defines `candidate_gluon(order, lt)`, with `order[0]` the minus leg as in `smwc.gluon.gluon_amplitude`. It evaluates the deformed free diagram (`smwc.colour.ordered_trop`) at generic offsets, far along P.

**Reproduce** (fixed seed 7; about 5 s):
```bash
python contrib/claude/T-07/check.py
```
Output on 29 Nov 2026:
- one-incoming points vs `gluon_amplitude`: 200 points, 7,860 orderings, 0 mismatches (n = 3–6);
- mixed and surrounding points vs the general GLSSW recursion `smwc.colour.gluon_general`: 100 points, 3,600 orderings, 0 mismatches;
- `PASS`.

This meets T-07's acceptance criterion: at least 200 random generic points, each checked over all orderings, from a fixed seed.

**AI-use note.** The code, the proof and this note were written by Claude (Anthropic). All checks are exact. An independent AI agent re-checked the underlying claim T13 with its own code (1,400 points, 146,860 orderings; see docs/gluons.md §6), but did not re-run this script. No human expert has reviewed the proof.
