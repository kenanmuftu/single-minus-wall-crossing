/-!
# Lemma L1, arithmetic core (core Lean 4 only: no Mathlib, no `sorry`)

Kinematic 2-vectors are integer pairs `v = (N, m)`. `det u v = u.1 * v.2 - u.2 * v.1`, so for vectors with
positive first components `0 < det u v` iff slope(u) < slope(v). The GLSSW bracket is `[u v] = -det u v`.

Proved here:
* `not_all_below`: in a nonempty family summing to P, not every member has `0 < det v P`.
* `det_pos_of_lowest`: a block weakly below every other block and strictly below one is strictly below their sum.
* `retarded_fails_at_lowest`: if the lowest block ℓ and branch sums D_j add up to P, not every branch satisfies
  `0 < det D_j P`.
* `lemma_L1`: the combination: some branch at the lowest block has `det D P ≤ 0`.

Not formalized here (see docs/quiver-euler-characteristic.md, Lemma): the graph-theoretic step that removing
the lowest block from a spanning tree splits the other blocks into branches, one per edge at ℓ, and that the
retarded step function on the edge joining ℓ to branch D is nonzero exactly when `0 < det (sum of D) P`.
-/

namespace SingleMinus

/-- `det u v = u.1 * v.2 - u.2 * v.1`. -/
def det (u v : Int × Int) : Int := u.1 * v.2 - u.2 * v.1

/-- Componentwise sum of a list of vectors. -/
def vsum : List (Int × Int) → Int × Int
  | [] => (0, 0)
  | v :: vs => (v.1 + (vsum vs).1, v.2 + (vsum vs).2)

/-- Sum of a list of integers. -/
def isum : List Int → Int
  | [] => 0
  | x :: xs => x + isum xs

theorem det_add_left (a b P : Int × Int) :
    det (a.1 + b.1, a.2 + b.2) P = det a P + det b P := by
  unfold det
  simp only [Int.add_mul]
  omega

theorem det_add_right (l a b : Int × Int) :
    det l (a.1 + b.1, a.2 + b.2) = det l a + det l b := by
  unfold det
  simp only [Int.mul_add]
  omega

theorem det_self (P : Int × Int) : det P P = 0 := by
  unfold det
  rw [Int.mul_comm P.2 P.1]
  omega

theorem det_vsum_left (L : List (Int × Int)) (P : Int × Int) :
    det (vsum L) P = isum (L.map (fun v => det v P)) := by
  induction L with
  | nil => simp [vsum, isum, det]
  | cons v vs ih =>
    simp only [vsum, List.map, isum]
    rw [det_add_left, ih]

theorem det_vsum_right (l : Int × Int) (L : List (Int × Int)) :
    det l (vsum L) = isum (L.map (fun v => det l v)) := by
  induction L with
  | nil => simp [vsum, isum, det]
  | cons v vs ih =>
    simp only [vsum, List.map, isum]
    rw [det_add_right, ih]

theorem isum_pos (L : List Int) (h : L ≠ []) (hpos : ∀ x ∈ L, 0 < x) : 0 < isum L := by
  induction L with
  | nil => exact absurd rfl h
  | cons x xs ih =>
    have hx : 0 < x := hpos x (List.mem_cons.mpr (Or.inl rfl))
    cases xs with
    | nil =>
      simp only [isum]
      omega
    | cons y ys =>
      have hrest : 0 < isum (y :: ys) :=
        ih (by simp) (fun z hz => hpos z (List.mem_cons.mpr (Or.inr hz)))
      simp only [isum] at hrest ⊢
      omega

theorem isum_nonneg (L : List Int) (h : ∀ x ∈ L, 0 ≤ x) : 0 ≤ isum L := by
  induction L with
  | nil => simp [isum]
  | cons x xs ih =>
    have hx : 0 ≤ x := h x (List.mem_cons.mpr (Or.inl rfl))
    have hr : 0 ≤ isum xs := ih (fun z hz => h z (List.mem_cons.mpr (Or.inr hz)))
    simp only [isum]
    omega

theorem isum_pos_of_exists (L : List Int) (h : ∀ x ∈ L, 0 ≤ x) (hex : ∃ x ∈ L, 0 < x) :
    0 < isum L := by
  induction L with
  | nil =>
    obtain ⟨x, hx, _⟩ := hex
    simp at hx
  | cons y ys ih =>
    have hy : 0 ≤ y := h y (List.mem_cons.mpr (Or.inl rfl))
    have hall : ∀ z ∈ ys, 0 ≤ z := fun z hz => h z (List.mem_cons.mpr (Or.inr hz))
    simp only [isum]
    obtain ⟨x, hx, hxpos⟩ := hex
    rcases List.mem_cons.mp hx with rfl | hx'
    · have := isum_nonneg ys hall
      omega
    · have := ih hall ⟨x, hx', hxpos⟩
      omega

/-- In a nonempty family of vectors summing to `P`, not every member satisfies `0 < det v P`. -/
theorem not_all_below (L : List (Int × Int)) (h : L ≠ []) :
    ¬ (∀ v ∈ L, 0 < det v (vsum L)) := by
  intro hall
  have h1 := det_vsum_left L (vsum L)
  rw [det_self] at h1
  have h2 : 0 < isum (L.map (fun v => det v (vsum L))) := by
    apply isum_pos
    · intro hnil
      apply h
      cases L with
      | nil => rfl
      | cons a as => simp at hnil
    · intro x hx
      rw [List.mem_map] at hx
      obtain ⟨v, hv, rfl⟩ := hx
      exact hall v hv
  omega

/-- A block weakly below every block of `L` and strictly below one is strictly below their sum. -/
theorem det_pos_of_lowest (l : Int × Int) (L : List (Int × Int))
    (hle : ∀ b ∈ L, 0 ≤ det l b) (hlt : ∃ b ∈ L, 0 < det l b) : 0 < det l (vsum L) := by
  rw [det_vsum_right]
  apply isum_pos_of_exists
  · intro x hx
    rw [List.mem_map] at hx
    obtain ⟨b, hb, rfl⟩ := hx
    exact hle b hb
  · obtain ⟨b, hb, hbpos⟩ := hlt
    exact ⟨det l b, List.mem_map.mpr ⟨b, hb, rfl⟩, hbpos⟩

/-- If the lowest block `l` and the branch sums add up to `P`, and `0 < det l P`, then not every branch
satisfies `0 < det D P`. -/
theorem retarded_fails_at_lowest (l : Int × Int) (branches : List (Int × Int)) (P : Int × Int)
    (hP : vsum (l :: branches) = P) (hl : 0 < det l P) :
    ¬ (∀ D ∈ branches, 0 < det D P) := by
  intro hall
  apply not_all_below (l :: branches) (by simp)
  intro v hv
  rw [hP]
  rcases List.mem_cons.mp hv with rfl | hv'
  · exact hl
  · exact hall v hv'

/-- **Lemma L1, arithmetic form.** Let `l` be the block of lowest slope among `l :: others`: weakly below
every other block and strictly below at least one. Group the other blocks into branches with sums
`branchSums` (so the branch sums add up to the sum of `others`). Then some branch `D` has
`det D P ≤ 0`, where `P` is the total: the retarded step function on the edge joining `l` to that branch
vanishes, so every Cayley tree contributes zero to the retarded vertex. -/
theorem lemma_L1 (l : Int × Int) (others branchSums : List (Int × Int))
    (hsum : vsum branchSums = vsum others)
    (hle : ∀ b ∈ others, 0 ≤ det l b) (hlt : ∃ b ∈ others, 0 < det l b) :
    ∃ D ∈ branchSums, det D (vsum (l :: others)) ≤ 0 := by
  have hl : 0 < det l (vsum (l :: others)) := by
    have h1 : det l (vsum (l :: others)) = det l l + det l (vsum others) := by
      simp only [vsum]
      exact det_add_right l l (vsum others)
    have h2 := det_pos_of_lowest l others hle hlt
    rw [h1, det_self]
    omega
  have hP : vsum (l :: branchSums) = vsum (l :: others) := by
    simp only [vsum, hsum]
  have key := retarded_fails_at_lowest l branchSums (vsum (l :: others)) hP hl
  apply Classical.byContradiction
  intro hno
  apply key
  intro D hD
  if h : 0 < det D (vsum (l :: others)) then exact h
  else exact (hno ⟨D, hD, by omega⟩).elim

end SingleMinus

#print axioms SingleMinus.lemma_L1
#print axioms SingleMinus.not_all_below
