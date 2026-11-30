import random
from fractions import Fraction as F
from itertools import permutations
from smwc.kinematics import sample_general, sample_surrounding, momenta, generic, br, add
from smwc.colour import free_ks, dc_image, gluon_general
from smwc.gluon import ddm_q
from smwc.tropical import qnum

def ddm_q_general(lt, n, t):
    """ddm_q with GLSSW's general amplitude (B11, minus last) in place of eq. 39."""
    x = n - 1; S = F(0)
    for al in permutations([a for a in range(1, n) if a != x]):
        A = gluon_general(al + (x,), lt)
        if A == 0: continue
        val = F(1); P = lt[n]
        for a in al:
            val *= qnum(br(P, lt[a]), t); P = add([P, lt[a]])
        S += A * val
    return S

rng = random.Random(7)
bad = tot = 0
for k in (3, 4, 5):
    for sampler in (sample_general, sample_surrounding):
        for _ in range(6):
            v = sampler(k, rng); lt, n = momenta(v); t = F(2)
            ref = dc_image(free_ks(v), v, lambda d: qnum(d, t))
            assert ddm_q_general(lt, n, t) == ref
            tot += 1; bad += ddm_q(lt, n, t) != ref
print(f"outside R1: smwc.gluon.ddm_q != phi_t(C_L) at {bad}/{tot} points; with gluon_general: 0/{tot}")

# Z^2 vs Z^L: a generic one-incoming point where a NON-thin d has Z(d) = P exactly
v = [(1, 0), (1, 2), (1, -5), (2, 7)]          # l3 + l4 = 2 l1 + l2, det(l1, l2) = 2 (Kronecker K_2 on {1,2})
P = add(v); d = (3, 2, 0, 0)
print("generic:", generic(v), " P =", P, " Z(3,2,0,0) =", add([(c * a, c * b) for c, (a, b) in zip(d, v)]))
