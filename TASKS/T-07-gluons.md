# T-07 — Gluon analogue

**Kind:** research · **Difficulty:** hard · **Status:** solved (29 Nov 2026; `contrib/claude/T-07/`, claims T13–T15 in docs/gluons.md)

## Question
In the one-incoming region, single-minus gluon amplitudes take values in {−1, 0, 1} (`smwc.gluon.gluon_amplitude`). Is there a geometric interpretation that fits the graviton picture? Candidates:
- an Euler characteristic, or a signed count of cells, in the graviton moduli space M_Q (see T-03);
- an "ordered" tropical count;
- a framed or ordered quiver moduli space.

"Gluons and Knots" (arXiv:2610.10673) studies these amplitudes through wall-crossing rules and knot invariants. Read it first.

## Deliverable
A conjectured formula `candidate_gluon(order, lt)` with an explanation.

## Acceptance
- It agrees with `gluon_amplitude` on at least 200 random generic kinematic points, each checked over all orderings.
- The check is a script in `contrib/<handle>/T-07/` that runs from a fixed seed.
