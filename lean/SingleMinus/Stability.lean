import SingleMinus.Lemma1

/-!
# Sign rule for edge step functions, and the arithmetic of the tree-stability criterion

Core Lean 4 only. Uses `det`, `vsum`, `isum` from `SingleMinus.Lemma1`.

* `ratio_pos_iff`: a ratio `num / den` with `0 < den` is positive iff `0 < num`, stated without division
  as "same strict sign".
* `det_sub_self_right`: `det D (P - D) = det D P`, so `[A_e, B_e] = [A_e, P]` for the two sides of an edge.
* `retarded_edge_iff`: at an edge joining the lowest block `l` to a block `u` (`0 < det l u`), the retarded
  step function on side `D` is nonzero iff `0 < det D P`. This is the sign step used by `lemma_L1`.
* `pos_of_negs` / `neg_of_poss`: if `t + Σ ds = 0` with every `d` negative (positive) and `ds` nonempty,
  then `t > 0` (`t < 0`). These are the two arithmetic steps in "a tree module is stable iff every edge's
  downstream side has θ < 0": each component of the complement of a subrepresentation has θ > 0, hence the
  subrepresentation has θ < 0.

Not formalized: the graph-theoretic decompositions (branches at a vertex of a tree; components of the
complement of a successor-closed set), which these lemmas are applied to.
-/

namespace SingleMinus

/-- "`num / den > 0`" written without division: numerator and denominator have the same strict sign. -/
def ratioPos (num den : Int) : Prop := (0 < num ∧ 0 < den) ∨ (num < 0 ∧ den < 0)

theorem ratio_pos_iff (num den : Int) (hden : 0 < den) : ratioPos num den ↔ 0 < num := by
  unfold ratioPos
  constructor
  · intro h
    rcases h with ⟨h1, _⟩ | ⟨_, h2⟩
    · exact h1
    · omega
  · intro h
    exact Or.inl ⟨h, hden⟩

/-- The GLSSW bracket `[u v] = u.2 * v.1 - u.1 * v.2 = -det u v`. -/
def br (u v : Int × Int) : Int := u.2 * v.1 - u.1 * v.2

theorem br_eq_neg_det (u v : Int × Int) : br u v = - det u v := by
  unfold br det
  rw [Int.mul_comm u.2 v.1, Int.mul_comm u.1 v.2]
  omega

theorem det_sub_self_right (D P : Int × Int) : det D (P.1 - D.1, P.2 - D.2) = det D P := by
  unfold det
  simp only [Int.mul_sub]
  rw [Int.mul_comm D.2 D.1]
  omega

/-- At an edge joining the lowest block `l` to a block `u` with `0 < det l u`, cut the tree into the side `D`
(containing `u`) and the rest `P - D`. The retarded step function `Θ(-[D, P-D] / [u l])` is nonzero
iff `0 < det D P`. -/
theorem retarded_edge_iff (l u D P : Int × Int) (hlu : 0 < det l u) :
    ratioPos (- br D (P.1 - D.1, P.2 - D.2)) (br u l) ↔ 0 < det D P := by
  have hden : 0 < br u l := by
    rw [br_eq_neg_det]
    have : det u l = - det l u := by
      unfold det
      rw [Int.mul_comm u.1 l.2, Int.mul_comm u.2 l.1]
      omega
    omega
  rw [ratio_pos_iff _ _ hden, br_eq_neg_det, det_sub_self_right]
  omega

theorem isum_neg (L : List Int) (h : L ≠ []) (hneg : ∀ x ∈ L, x < 0) : isum L < 0 := by
  induction L with
  | nil => exact absurd rfl h
  | cons x xs ih =>
    have hx : x < 0 := hneg x (List.mem_cons.mpr (Or.inl rfl))
    cases xs with
    | nil =>
      simp only [isum]
      omega
    | cons y ys =>
      have hrest : isum (y :: ys) < 0 :=
        ih (by simp) (fun z hz => hneg z (List.mem_cons.mpr (Or.inr hz)))
      simp only [isum] at hrest ⊢
      omega

/-- If `t + Σ ds = 0`, `ds` is nonempty and every `d` is negative, then `t > 0`. -/
theorem pos_of_negs (t : Int) (ds : List Int) (h : t + isum ds = 0) (hne : ds ≠ [])
    (hneg : ∀ d ∈ ds, d < 0) : 0 < t := by
  have := isum_neg ds hne hneg
  omega

/-- If `t + Σ ds = 0`, `ds` is nonempty and every `d` is positive, then `t < 0`. -/
theorem neg_of_poss (t : Int) (ds : List Int) (h : t + isum ds = 0) (hne : ds ≠ [])
    (hpos : ∀ d ∈ ds, 0 < d) : t < 0 := by
  have := isum_pos ds hne hpos
  omega

end SingleMinus

#print axioms SingleMinus.retarded_edge_iff
#print axioms SingleMinus.pos_of_negs
#print axioms SingleMinus.neg_of_poss
