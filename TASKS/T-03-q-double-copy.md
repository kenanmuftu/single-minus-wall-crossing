# T-03 — Prove that the q-deformed double copy is the Poincaré polynomial

**Kind:** proof · **Difficulty:** hard · **Status:** solved, 30 Nov 2026 (claim T6 is now C3)

**Solution.** [docs/gluons.md](../docs/gluons.md) §5a. The double copy is the quantum-torus image of the free gluon coefficient C_L (claim T13), and the known Harder–Narasimhan side (Reineke 2003) turns that image into t^(−dim) P(t²). The written review by a second contributor is [contrib/claude/T-03/REVIEW.md](../contrib/claude/T-03/REVIEW.md). The optional test extension is done: `test_T6_n7_three_values_of_t`. The geometric route below (a cell decomposition indexed by colour orders) is still open, as an optional follow-up.

## Statement
For one-incoming kinematics:

`ddm_q(lt, n, t) = t^(−dim) P(t²)`

- `ddm_q` sums single-minus gluon amplitudes over orderings, times quantum integers of brackets (`src/smwc/gluon.py`).
- P is the Poincaré polynomial of the quiver moduli space M_Q (`smwc.quiver.poincare_polynomial`).
- dim is the degree of P.

At t → 1 this is the ordinary double copy, which gives M_n = χ(M_Q).

## What is known
- P equals the Block–Göttsche refined tropical count: refined wall-crossing / quantum tropical vertex (Filippini–Stoppa; Reineke–Weist; Bousseau).
- So the new content is the double-copy side.

A natural route: find a cell decomposition of M_Q (for example Białynicki-Birula) indexed by orderings. The gluon amplitude, in {−1, 0, 1}, would be the sign or multiplicity of a cell. This would give the double copy a geometric meaning in this setting.

## Acceptance
- A complete proof in `docs/`, reviewed in writing by a second contributor (C3).
- Optionally, extend `test_T6` to n = 7 at three values of t, keeping CI under one minute.
