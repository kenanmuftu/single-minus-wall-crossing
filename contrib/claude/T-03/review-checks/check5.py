import random, time
from fractions import Fraction as F
import smwc
from smwc.kinematics import sample_one_incoming, momenta
from smwc.gluon import ddm_q
from smwc.quiver import poincare_polynomial
rng = random.Random(70); t0 = time.time(); n_ok = 0
for _ in range(3):
    v = sample_one_incoming(6, rng, 1, 9); lt, n = momenta(v); P = poincare_polynomial(v)
    for t in (F(2), F(3), F(5, 3)):
        assert ddm_q(lt, n, t) == smwc.symmetrized(P, t), (v, t); n_ok += 1
print(f"n = 7: {n_ok}/9 (point, t) checks OK in {time.time() - t0:.1f}s")
