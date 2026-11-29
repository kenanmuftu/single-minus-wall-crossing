# Lean formalization

Core Lean 4 (v4.32.2) only: no Mathlib and no `sorry`. CI builds it on every push (job `lean` in `.github/workflows/verify.yml`) and fails on any `sorry`.

```bash
cd lean && lake build     # needs elan; downloads the pinned Lean toolchain on first use
```

## What is machine-checked
| Lean theorem | File | What it is |
|---|---|---|
| `not_all_below` | `SingleMinus/Lemma1.lean` | In a nonempty family of vectors summing to P, not every member has det(v, P) > 0 |
| `det_pos_of_lowest` | `SingleMinus/Lemma1.lean` | The lowest-slope block is strictly below the sum of the others |
| `lemma_L1` | `SingleMinus/Lemma1.lean` | **Lemma L1, arithmetic form.** For any grouping of the other blocks into branches at the lowest block, some branch D has det(D, P) ≤ 0 |
| `retarded_edge_iff` | `SingleMinus/Stability.lean` | At an edge joining the lowest block to u, the retarded step function on side D is nonzero iff det(D, P) > 0 (the sign step L1 needs) |
| `pos_of_negs`, `neg_of_poss` | `SingleMinus/Stability.lean` | The two arithmetic steps of "a tree module is stable iff every edge's downstream side has θ < 0" |

The `#print axioms` output in the CI log shows only Lean's standard axioms (`propext`, `Classical.choice`, `Quot.sound`).

## What is not machine-checked
- **Graph theory (formalizable; task T-04).** Removing a vertex from a spanning tree splits the other vertices into branches, one per edge at that vertex. The complement of a successor-closed set in a tree splits into components whose boundary edges point outward. These are the facts the lemmas above are applied to.
- **Deep mathematics (far beyond current Mathlib).**
  - That the stable-tree count is the Euler characteristic of the quiver moduli space (algebraic geometry).
  - Reineke's theorem (wall-crossing ↔ quiver moduli).
  - Gross–Pandharipande–Siebert (tropical vertex).

  These are published, refereed theorems, and we cite them.
- **Physics.** That GLSSW's formula is the amplitude, and that GLMS's index equals the quiver invariant.

Statement audit still needed: a second person should check that each Lean statement says what `docs/quiver-euler-characteristic.md` claims (CONTRIBUTING, level C4).
