import Mathlib

/-!
# Key averaging step of Lemma L1  (STUB — not yet compiled; see task T-04)

In the proof that the retarded GLSSW vertex vanishes on outgoing blocks, the contradiction is:
a positive-weight average cannot be strictly larger than every value it averages.
-/

open Finset

/-- A positive-weight average is at most one of the averaged values. -/
theorem exists_weighted_mean_le {ι : Type*} (s : Finset ι) (hs : s.Nonempty)
    (w z : ι → ℚ) (hw : ∀ i ∈ s, 0 < w i) :
    ∃ i ∈ s, (∑ j ∈ s, w j * z j) / (∑ j ∈ s, w j) ≤ z i := by
  sorry

-- TODO (T-04): state Lemma L1 for labelled trees on blocks with positive first components,
-- the tree-module stability criterion, and the q = 1 pattern-count identity.
