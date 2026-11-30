"""Theorem for proper subsets S of L: I(S; x) = web count = F(S; theta(x)) at every chamber of ell_S."""
import random
from itertools import combinations
from collections import defaultdict
from geom import det, sub, vsum
from webs_enum import web_count
from rules import RulesEngine
from samplers import sample_kin, near_star, general_starlike, points_on_line
from smwc.flow import flow_function, corrections
rng = random.Random(1234)
tot = defaultdict(int)
for k in (4, 5):
    for region in ("one", "general", "surrounding"):
        for it in range(6):
            v = sample_kin(region, k, rng)
            A = corrections(v)
            if it % 2:
                l, pos, pn, lines = near_star(v, rng)
            else:
                l, pos, lines = general_starlike(v, rng)
            eng = RulesEngine(l, pos)
            legs = sorted(l)
            for r in range(2, k):
                S = frozenset(rng.sample(legs, r))
                for x in points_on_line(lines, S):
                    I = eng.index(S, x)
                    m = vsum(l[a] for a in S)
                    ch = {a: l[a] for a in S}; ch["X"] = (-m[0], -m[1])
                    p = {a: pos[a] for a in S}; p["X"] = x
                    W, _ = web_count(ch, p, "X", "along")
                    Wr, _ = web_count(ch, p, "X", "reversed")
                    theta = [det(l[a + 1], sub(pos[a + 1], x)) for a in range(k)]
                    Fv = flow_function(v, [a - 1 for a in S], theta, A)
                    tot["positions"] += 1
                    if I == W == Fv and Wr == 0:
                        tot["agree"] += 1
                    else:
                        print("FAIL", region, k, v, sorted(S), I, W, Wr, Fv)
print(dict(tot))
