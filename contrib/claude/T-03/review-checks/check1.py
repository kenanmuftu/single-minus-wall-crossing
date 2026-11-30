# Step 1 term-by-term check and final T6 identity, exact arithmetic.
import random
from fractions import Fraction as F
from itertools import permutations
import smwc
from smwc.kinematics import sample_one_incoming, momenta, br, det, add
from smwc.colour import free_ks, dc_image
from smwc.gluon import ddm_q, gluon_amplitude
from smwc.tropical import qnum
from smwc.quiver import poincare_polynomial

rng = random.Random(2026)
tot_terms = 0; pts = 0; t6 = 0
for k, reps in ((3, 6), (4, 5), (5, 4), (6, 2)):
    for _ in range(reps):
        v = sample_one_incoming(k, rng, 1, 7)
        lt, n = momenta(v)
        C = free_ks(v)
        x = n - 1; x0 = x - 1
        others = [a for a in range(1, n) if a != x]
        for t in (F(2), F(3, 2)):
            S = F(0)
            for al in permutations(others):
                A = gluon_amplitude((n,) + al + (x,), lt)
                w = (x0,) + tuple(a - 1 for a in reversed(al))        # (x, rho alpha), 0-based
                assert C.get(w, 0) == A, (v, al)
                # factor by factor: [[P_j l_aj]]_t == [det(R_j, l_aj)]_t, and the integers themselves agree
                m = len(al)
                for j in range(m):
                    Pj = add([lt[n]] + [lt[al[i]] for i in range(j)])
                    Rj = add([lt[x]] + [lt[al[i]] for i in range(j + 1, m)])
                    assert br(Pj, lt[al[j]]) == det(Rj, lt[al[j]])
                tot_terms += 1
            q = ddm_q(lt, n, t)
            assert q == dc_image(C, v, lambda d: qnum(d, t))
            P = poincare_polynomial(v); dim = len(P) - 1
            assert q == smwc.symmetrized(P, t), (v, t, q, smwc.symmetrized(P, t))
            # symmetries used in the normalization argument
            assert ddm_q(lt, n, 1 / t) == q
            assert ddm_q(lt, n, -t) == (-1) ** dim * q
            assert dc_image(C, v) == sum(P)            # t -> 1 anchor: Poisson image = chi = P(1)
            t6 += 1
        pts += 1
print("points", pts, "word checks", tot_terms, "T6 identity checks", t6, "all OK")
