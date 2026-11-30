"""Negative controls: the comparisons must be able to fail.
 (1) flip Denef's side (gain upstream instead of downstream);
 (2) drop the alignment requirement and apply jumps at anti-aligned points with the Denef sign;
 (3) use m^2 instead of |m| as jump."""
import random
from fractions import Fraction as Fr
from rules import RulesEngine
from samplers import sample_kin, near_star
from smwc.glssw import amplitude
from smwc.kinematics import momenta

class Flipped(RulesEngine):
    pass

import rules
src = open('rules.py').read()
ns = {}
exec(compile(src.replace("if side > 0:\n                I += mag", "if side < 0:\n                I += mag"), 'flipped', 'exec'), ns)
FlipEngine = ns['RulesEngine']
ns2 = {}
exec(compile(src.replace("mag = (qint(abs(k), self.t) if self.t is not None else abs(k)) * I1 * I2",
                         "mag = (k * k) * I1 * I2"), 'sq', 'exec'), ns2)
SqEngine = ns2['RulesEngine']
rng = random.Random(3)
bad_flip = bad_sq = tot = 0
for k in (3, 4, 5):
    for region in ("one", "general", "surrounding"):
        for _ in range(5):
            v = sample_kin(region, k, rng)
            lt, n = momenta(v); M = amplitude(lt, n)
            l, pos, pn, lines = near_star(v, rng)
            L = frozenset(l)
            tot += 1
            bad_flip += FlipEngine(l, pos).index(L, pn) != M
            bad_sq += SqEngine(l, pos).index(L, pn) != M
print(f"negative controls: flipped Denef side disagrees with M at {bad_flip}/{tot}; m^2 jump disagrees at {bad_sq}/{tot}")
