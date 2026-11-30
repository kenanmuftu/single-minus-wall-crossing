"""R3 at the start of EVERY sub-problem (S; .) solved by the rules engine: far upstream on ell_S there is no web of
either orientation (brute force).  Also: per-configuration rate of webs with a non-primitive internal edge."""
import random, sys
from fractions import Fraction as Fr
from collections import defaultdict
from geom import det, dot, sub, add, scal, vsum, Zc, crossing_params, is_primitive
from webs_enum import web_count
from rules import RulesEngine
from samplers import sample_kin, near_star, general_starlike, points_on_line

rng = random.Random(int(sys.argv[1]))
tot = defaultdict(int)
for k in (3, 4, 5):
    for region in ("one", "general", "surrounding"):
        for it in range(8):
            v = sample_kin(region, k, rng)
            if it % 2:
                l, pos, pn, lines = near_star(v, rng)
                xs = [pn]
            else:
                l, pos, lines = general_starlike(v, rng)
                xs = points_on_line(lines, frozenset(l))
            L = frozenset(l)
            eng = RulesEngine(l, pos)
            for x in xs:
                eng.index(L, x)
            seen = set()
            for (S, x) in list(eng.memo):
                if len(S) < 2 or S in seen:
                    continue
                seen.add(S)
                mS = lines.m(S)
                x0 = lines.base_point(S)
                ps = crossing_params(lines, S, x0)
                ch = {a: l[a] for a in S}; ch["X"] = (-mS[0], -mS[1])
                p = {a: pos[a] for a in S}; p["X"] = x0
                sZ0 = -Zc(ch, p)[0] / dot(mS, mS)
                p["X"] = add(x0, scal(min(ps + [sZ0]) - 1, mS))
                a1, _ = web_count(ch, p, "X", "along")
                a2, _ = web_count(ch, p, "X", "reversed")
                tot["subproblem_starts"] += 1
                if a1 == 0 and a2 == 0:
                    tot["no_webs_at_start"] += 1
                else:
                    print("WEBS AT START", region, k, v, sorted(S), a1, a2)
print(dict(tot))

# per-configuration non-primitive internal edges at the star, n = 4
cnt = defaultdict(int)
for region in ("one", "general", "surrounding"):
    for _ in range(100):
        v = sample_kin(region, 3, rng)
        l, pos, pn, lines = near_star(v, rng)
        L = frozenset(l)
        ch = {a: l[a] for a in L}; P = vsum(l.values()); ch["X"] = (-P[0], -P[1])
        p = dict(pos); p["X"] = pn
        _, ws = web_count(ch, p, "X", "along")
        cnt["configs"] += 1
        cnt["internal_nonprim"] += any(w["nonprim_internal"] for w in ws)
        cnt["any_nonprim_incl_root"] += any(w["nonprimitive"] for w in ws)
print("n=4 per configuration:", dict(cnt))
