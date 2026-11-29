# T-04 — Lean formalization

**Kind:** formal · **Difficulty:** medium · **Status:** in progress. The arithmetic core is done; the graph theory is open.

## Done (core Lean 4, no Mathlib, no `sorry`, built in CI)
- `lemma_L1`, `not_all_below`, `det_pos_of_lowest`: the arithmetic of Lemma L1.
- `retarded_edge_iff`: the sign rule for the retarded step function at the lowest block.
- `pos_of_negs`, `neg_of_poss`: the arithmetic of the tree-module stability criterion.

See `lean/README.md` for the full list.

## Open targets
1. **Branches at a vertex.** For a labelled tree T and a vertex ℓ, the other vertices split into branches, one per edge at ℓ, and the side of that edge away from ℓ is exactly its branch. Combined with `lemma_L1` and `retarded_edge_iff`, this completes Lemma L1.
2. **Complement components.** For a successor-closed set S in a tree module, the complement splits into components whose boundary edges all point out of them. Combined with `pos_of_negs` and `neg_of_poss`, this completes the stability criterion.
3. **The q = 1 pattern count.** Stable support patterns are connected, so they have at least n−2 edges, and at q = 1 only spanning trees survive.
4. **Statement audit.** A second person checks each Lean statement against `docs/`.
5. **Jump rule (several incoming).** Lemma 2 of `docs/several-incoming.md`: as θ crosses θ(B₁) = 0, the stable-spanning-tree count jumps by [m_{B₁} m_{B₂}] times the counts of the two restrictions. Finite combinatorics on trees.
6. **Induction (several incoming).** Proposition 4 of `docs/several-incoming.md`, in its combinatorial form (two step functions with equal jumps and equal start agree).

Targets 1–2 may be easier with Mathlib's `SimpleGraph`, or with J. Kehoe's MIT-licensed [graviton-root-cones](https://github.com/jimpeebles/graviton-root-cones) cut-system library (credit it). If you add Mathlib, keep the core files Mathlib-free, or move them deliberately.

## Out of scope for Lean today
- The Euler-characteristic identification (algebraic geometry).
- Reineke's theorem.
- Gross–Pandharipande–Siebert.
- The physics.

## Acceptance
- `lake build` passes in CI with no `sorry`, and `#print axioms` lists only the standard axioms.
- A statement-audit note in `docs/` has been reviewed by a second person.
