# T-03 — written review of the proof in docs/gluons.md §5a

**Reviewer:** an independent Claude agent, given the proof text, the repository and the task card. It wrote its own check scripts (in `review-checks/`) and edited no repository files. Date: 30 Nov 2026.

**Verdict.** The proof is complete modulo citation, after a few small repairs. Steps 1 and 2 are correct, though step 2 needs the right lattice. Step 3 is a fair citation, but it cited a stronger theorem than needed and asserted the normalization instead of deriving it. The corollary inherits T13's status: only an AI agent has reviewed that proof.

## What the reviewer checked (exact arithmetic)
- At 17 one-incoming points, n = 4–7, all 756 comb words satisfy C_L[(x, ρα)] = `gluon_amplitude((n,) + α + (x,))`, and `ddm_q` = φ_t(C_L) = t^(−dim) P(t²) at t = 2 and 3/2 (`check1.py`).
- `ddm_q(1/t) = ddm_q(t)` and `ddm_q(−t) = (−1)^dim ddm_q(t)` at every point.
- At n = 7 with t = 2, 3, 5/3, 9 of 9 checks pass in 0.4 s (`check5.py`), so extending `test_T6` to n = 7 in CI is cheap.
- Outside one-incoming kinematics, `ddm_q` built from the one-incoming formula fails at 21 of 36 general and surrounding points, and built from `gluon_general` it fails at 0 of 36 (`check2.py`).
- A collision of charges in the ℤ² grading at a generic point (`check3.py`, `check4.py`).

## Issues found, and how each was fixed
1. **Step 1.**
   - Oddness of [·]_t is never used: [P_j λ̃_{α_j}] = det(R_j, λ̃_{α_j}) already holds as integers. *Fixed.*
   - The "cyclicity" step really relies on the gluon paper's eq. 39 agreeing with its general recursion (B11) in one-incoming kinematics. *Fixed: cited, with `test_gluon_general_matches_one_incoming_formula`.*
   - The proof should state that λ̃_a ∈ ℤ², since `qnum` truncates non-integer brackets with `int()`. *Fixed.*
   - "30/30 points" did not match the test (12 points × 2 values of t). *Fixed: the test now has 16 points, n = 4–7, and the text says so.*
2. **Step 2.** "Multilinear order" is undefined in a ℤ²-graded quantum torus, because charges collide there. For example, at the generic point (2,3), (5,−4), (12,14), (5,−23), the degree d = (2,4,0,0) has Z(d) = P exactly. *Fixed:* work in the ℤ^L torus with ⟨e_a, e_b⟩ = det(λ̃_a, λ̃_b), the bracket quiver's antisymmetrized Euler form, modulo non-thin degrees. There E(x^{e_a}) ≡ exp(ê_{e_a}) and functoriality holds.
3. **Step 3.**
   - "Generic" was used in two senses. The theorem needs ⟨,⟩ = 0 on each slope ray. That holds here because ⟨d, e⟩ = det(Z(d), Z(e)); the "0 if M^st = ∅" clause should be kept. *Fixed.*
   - Meinhardt–Reineke is not needed. No proper subset sum is parallel to P, so the logarithm at 1_L is just the twisted #R^ss/#G = #M/(q − 1). Cite Reineke 2003 (math/0204059) instead: Lemma 4.4 and Prop. 4.12 show that the initial product is the generating function of all representations, because arrows point to lower phase; Thm 6.7 shows that the point count equals the Poincaré polynomial. *Fixed.*
   - Normalization. Both sides are invariant under t → 1/t, and both pick up (−1)^dim under t → −t, since Σ_j d_j ≡ #arrows (mod 2) for every comb. So the possible conventions differ at most by t → −t and a sign that depends only on n. Setting t = 1 fixes that sign, since both sides equal χ there (T1, T14). *Fixed: this argument is now in the proof.*
4. **Remark.** The remark that steps 1–2 hold unchanged outside one-incoming kinematics was false for `smwc.gluon.ddm_q` (21 of 36 failures). With `gluon_general` in place of `gluon_amplitude` it fails at 0 of 36. *Fixed: the remark now says this.*
