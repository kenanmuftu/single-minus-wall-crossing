# T-04 — Lean formalization

**Kind:** formal · **Difficulty:** medium · **Status:** open (stub in `lean/`, not yet compiled)

## Targets, in order
1. `lean/SingleMinus/AverageLemma.lean`: a positive-weight average is at most one of the averaged values. Replace the `sorry`.
2. **Lemma L1.** For every labelled tree on blocks with positive first components, some edge fails the retarded condition.
3. **Tree-module stability.** A tree module is θ-stable iff every edge's downstream side has θ < 0.
4. **The q = 1 pattern-count identity.** Spanning-tree patterns are the only ones that survive (combinatorial; no algebraic geometry needed).

## Build on existing work
Kehoe's MIT-licensed Lean library ([graviton-root-cones](https://github.com/jimpeebles/graviton-root-cones)) already proves:
- cut and divergence identities;
- uniqueness of tree flows;
- equivalence of strict edge-cut inequalities with open-root-cone membership.

Reuse it with credit. `lean/` pins the same versions (Lean and Mathlib v4.32.2) for that reason.

## Acceptance
- `lake build` succeeds with no `sorry` in the targeted declarations, and `#print axioms` shows only the standard axioms.
- A CI job is added to `.github/workflows/verify.yml`.
- A statement-audit note in `docs/` maps each docs statement to its Lean statement, and a second person has reviewed it.
