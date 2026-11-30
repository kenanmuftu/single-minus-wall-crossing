"""Step 3 of the proof asserts Z_gamma > 0 at the wall.  Count walls on the minus-only path where Re Z_gamma(x*) <= 0,
and check that the jump vanishes there (both constituents then cannot both have webs).  O(1) star-like and near-star."""
import random, sys
from fractions import Fraction as Fr
from collections import defaultdict
from geom import det, dot, sub, add, scal, vsum, Zc, Lines
from rules import RulesEngine
from samplers import sample_kin, near_star, general_starlike, points_on_line

class Instr(RulesEngine):
    def __init__(self, *a, **kw):
        super().__init__(*a, **kw)
        self.zstats = defaultdict(int)
    def _index(self, S, x):
        val = super()._index(S, x)
        return val

rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 7)
tot = defaultdict(int)
for k in (3, 4, 5):
    for region in ("one", "general", "surrounding"):
        for it in range(20):
            v = sample_kin(region, k, rng)
            if it % 2:
                l, pos, pn, lines = near_star(v, rng)
            else:
                l, pos, lines = general_starlike(v, rng, mu_scale=50)
            L = frozenset(l)
            eng = RulesEngine(l, pos)
            for x in points_on_line(lines, L):
                eng.index(L, x)
            # walk every sub-problem solved and inspect every candidate wall with the absorbing brane shared
            for (S, xx) in list(eng.memo):
                if len(S) < 2:
                    continue
                mS = lines.m(S)
                for B1 in [frozenset(c) for r in range(1, len(S)) for c in __import__('itertools').combinations(sorted(S), r)]:
                    if min(B1) != min(S):
                        continue
                    B2 = S - B1
                    xst = lines.cross(S, B1)
                    s = dot(sub(xst, xx), mS)
                    if s >= 0:
                        continue          # not crossed on the path to xx
                    g = {a: l[a] for a in S}; g["X"] = (-mS[0], -mS[1])
                    p = {a: pos[a] for a in S}; p["X"] = xst
                    ReZ = Zc(g, p)[0]
                    m1 = lines.m(B1); m2 = lines.m(B2)
                    g1 = {a: l[a] for a in B1}; g1["X"] = (-m1[0], -m1[1])
                    g2 = {a: l[a] for a in B2}; g2["X"] = (-m2[0], -m2[1])
                    Z1, Z2 = Zc(g1, p)[0], Zc(g2, p)[0]
                    I1, I2 = eng.index(B1, xst), eng.index(B2, xst)
                    tot["walls"] += 1
                    if ReZ <= 0:
                        tot["ReZ<=0"] += 1
                        if I1 * I2 != 0:
                            tot["ReZ<=0_with_nonzero_jump"] += 1
                    if Z1 < 0 and Z2 < 0:
                        tot["both_negative"] += 1
                    if (Z1 > 0) != (Z2 > 0):
                        tot["antialigned"] += 1
                        if I1 * I2 != 0:
                            tot["antialigned_with_nonzero_product"] += 1
                    if I1 * I2 != 0 and not (Z1 > 0 and Z2 > 0):
                        tot["nonzero_jump_but_not_both_positive"] += 1
            tot["losses"] += eng.stats["losses"]
            tot["r4_upstream"] += eng.stats["r4_upstream"]
print(dict(tot))
