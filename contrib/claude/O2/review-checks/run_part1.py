"""Part 1 driver: rules index (no webs) == brute-force web count == B11, plus T9, refined, exactness checks.

usage: python run_part1.py SECTION [args]
  star N_PER_REGION KMIN KMAX SEED      near-star configurations, two independent perturbations
  t9 N_PER_REGION KMIN KMAX SEED        minus brane at every chamber of its line, near-star + O(1) star-like
  refined N_PER_REGION KMIN KMAX SEED   refined rule [m]_t vs refined_amplitude, t = 2, 5/3
  exact N_PER_REGION KMIN KMAX SEED     no webs for charges a g1 + b g2 with a, b of opposite signs at walls
  ostar N_PER_REGION KMIN KMAX SEED     O(1) star-like configurations, minus brane downstream
"""
import sys
import time
import random
from fractions import Fraction as Fr
from collections import defaultdict
from geom import (det, dot, sub, add, scal, vsum, Zc, Lines, subsets, star_like_plus, minus_downstream,
                  crossing_params, is_primitive)
from webs_enum import web_count, webs, Degenerate
from rules import RulesEngine, RuleError
from samplers import sample_kin, near_star, general_starlike, points_on_line
from smwc.glssw import amplitude
from smwc.kinematics import momenta
from smwc.flow import flow_function, corrections, refined_amplitude

REGIONS = ["one", "general", "surrounding"]


def problem_charges(l, S):
    ch = {a: l[a] for a in S}
    m = vsum(l[a] for a in S)
    ch["X"] = (-m[0], -m[1])
    return ch


def problem_pos(pos, S, x):
    p = {a: pos[a] for a in S}
    p["X"] = x
    return p


def star_section(N, kmin, kmax, seed):
    rng = random.Random(seed)
    tot = defaultdict(int)
    fails = []
    for k in range(kmin, kmax + 1):
        for region in REGIONS:
            if region == "surrounding" and k < 3:
                continue
            cnt = dict(points=0, agree=0, nonprim_pts=0, nonprim_internal_pts=0, P_nonprim_pts=0, websets_differ=0,
                       sen_ok=0, parity_ok=0, start_ok=0)
            t0 = time.time()
            for _ in range(N):
                v = sample_kin(region, k, rng)
                lt, n = momenta(v)
                M = amplitude(lt, n)
                cnt["points"] += 1
                good = True
                trees = []
                nonprim = False
                nonprim_int = False
                for rep in range(2):
                    l, pos, pn, lines = near_star(v, rng)
                    L = frozenset(l)
                    eng = RulesEngine(l, pos)
                    try:
                        I = eng.index(L, pn)
                    except RuleError as e:
                        fails.append(("rules-error", region, k, v, str(e)))
                        good = False
                        continue
                    st = eng.stats
                    if st["losses"] or st["r4_upstream"] or st["plus_shared_walls"]:
                        fails.append(("rules-stats", region, k, v, dict(st)))
                        good = False
                    ch, ps = problem_charges(l, L), problem_pos(pos, L, pn)
                    W, ws = web_count(ch, ps, "X", "along")
                    Wr, wsr = web_count(ch, ps, "X", "reversed")
                    trees.append(frozenset(w["tree"] for w in ws))
                    nonprim |= any(w["nonprimitive"] for w in ws)
                    nonprim_int |= any(w["nonprim_internal"] for w in ws)
                    # Remark 4: parity of sum of junction weights is web independent
                    par = sum(det(l[a], l[b]) for a in l for b in l if a < b) % 2
                    if all(sum(abs(det(cu, cv)) for cu, cv, _ in w["juncs"]) % 2 == par for w in ws):
                        cnt["parity_ok"] += 1
                    # Sen's sign (-1)^(<g1,g2>+1): predicted global sign (-1)^(sum_{a<b}[ab] - (n-2))
                    Isen = RulesEngine(l, pos, sen_sign=True).index(L, pn)
                    sgn = (-1) ** ((par - (n - 2)) % 2)
                    if Isen == sgn * M:
                        cnt["sen_ok"] += 1
                    else:
                        fails.append(("sen-sign", region, k, v, Isen, sgn * M))
                    # start configuration of the top-level path: no web of either orientation
                    x0 = lines.base_point(L)
                    P = lines.m(L)
                    ps0 = crossing_params(lines, L, x0)
                    Z0 = Zc(ch, problem_pos(pos, L, x0))[0]
                    sZ0 = -Z0 / dot(P, P)
                    xs = add(x0, scal(min(ps0 + [sZ0]) - 1, P))
                    a1, _ = web_count(ch, problem_pos(pos, L, xs), "X", "along")
                    a2, _ = web_count(ch, problem_pos(pos, L, xs), "X", "reversed")
                    if a1 == 0 and a2 == 0:
                        cnt["start_ok"] += 1
                    else:
                        fails.append(("start-has-webs", region, k, v, a1, a2))
                    if not (I == W == M and Wr == 0):
                        fails.append(("mismatch", region, k, v, dict(I=I, W=W, Wr=Wr, M=M)))
                        good = False
                if len(trees) == 2 and trees[0] != trees[1]:
                    cnt["websets_differ"] += 1
                if nonprim:
                    cnt["nonprim_pts"] += 1
                if nonprim_int:
                    cnt["nonprim_internal_pts"] += 1
                if not is_primitive(vsum(v)):
                    cnt["P_nonprim_pts"] += 1
                if good:
                    cnt["agree"] += 1
            print(f"star n={k + 1} {region:12s} {cnt}  ({time.time() - t0:.1f}s)", flush=True)
            for key, val in cnt.items():
                tot[key] += val
    print("TOTAL", dict(tot))
    print("FAILURES", len(fails))
    for f in fails[:50]:
        print("  ", f)


def t9_section(N, kmin, kmax, seed):
    rng = random.Random(seed)
    tot = defaultdict(int)
    fails = []
    for k in range(kmin, kmax + 1):
        for region in REGIONS:
            cnt = dict(configs=0, positions=0, agree=0, zero_far_up=0, M_far_down=0)
            t0 = time.time()
            for it in range(N):
                v = sample_kin(region, k, rng)
                lt, n = momenta(v)
                M = amplitude(lt, n)
                A = corrections(v)
                if it % 2 == 0:
                    l, pos, pn, lines = near_star(v, rng)
                else:
                    l, pos, lines = general_starlike(v, rng)
                L = frozenset(l)
                cnt["configs"] += 1
                eng = RulesEngine(l, pos)
                xs = points_on_line(lines, L)
                for j, x in enumerate(xs):
                    cnt["positions"] += 1
                    I = eng.index(L, x)
                    ch, ps = problem_charges(l, L), problem_pos(pos, L, x)
                    W, _ = web_count(ch, ps, "X", "along")
                    Wr, _ = web_count(ch, ps, "X", "reversed")
                    theta = [det(l[a + 1], sub(pos[a + 1], x)) for a in range(k)]
                    Fv = flow_function(v, range(k), theta, A)
                    if I == W == Fv and Wr == 0:
                        cnt["agree"] += 1
                    else:
                        fails.append(("t9", region, k, v, j, dict(I=I, W=W, Wr=Wr, F=Fv)))
                    if j == 0 and I == 0:
                        cnt["zero_far_up"] += 1
                    if j == len(xs) - 1 and I == M:
                        cnt["M_far_down"] += 1
                if eng.stats["losses"] or eng.stats["r4_upstream"]:
                    fails.append(("t9-stats", region, k, v, dict(eng.stats)))
            print(f"t9 n={k + 1} {region:12s} {cnt}  ({time.time() - t0:.1f}s)", flush=True)
            for key, val in cnt.items():
                tot[key] += val
    print("TOTAL", dict(tot))
    print("FAILURES", len(fails))
    for f in fails[:50]:
        print("  ", f)


def refined_section(N, kmin, kmax, seed):
    rng = random.Random(seed)
    tot = defaultdict(int)
    fails = []
    for k in range(kmin, kmax + 1):
        for region in REGIONS:
            cnt = dict(points=0, agree=0)
            t0 = time.time()
            for _ in range(N):
                v = sample_kin(region, k, rng)
                l, pos, pn, lines = near_star(v, rng)
                L = frozenset(l)
                for t in (Fr(2), Fr(5, 3)):
                    cnt["points"] += 1
                    I = RulesEngine(l, pos, t=t).index(L, pn)
                    W, _ = web_count(problem_charges(l, L), problem_pos(pos, L, pn), "X", "along", t=t)
                    R = refined_amplitude(v, t)
                    if I == W == R:
                        cnt["agree"] += 1
                    else:
                        fails.append(("refined", region, k, v, t, dict(I=I, W=W, R=R)))
            print(f"refined n={k + 1} {region:12s} {cnt}  ({time.time() - t0:.1f}s)", flush=True)
            for key, val in cnt.items():
                tot[key] += val
    print("TOTAL", dict(tot))
    print("FAILURES", len(fails))
    for f in fails[:50]:
        print("  ", f)


def exact_section(N, kmin, kmax, seed):
    """At every wall with nonzero jump on the minus-only path (all levels of the recursion), enumerate tree webs of
    charge a*g1 + b*g2 for a, b of opposite signs, just before and after the wall (general phase)."""
    rng = random.Random(seed)
    AB = [(-1, 1), (1, -1), (-1, 2), (2, -1), (-1, 3), (3, -1), (-2, 3), (3, -2), (-2, 1), (1, -2)]
    tot = defaultdict(int)
    fails = []
    for k in range(kmin, kmax + 1):
        for region in REGIONS:
            cnt = dict(points=0, walls=0, charges_tested=0, webs_found_ray=0, webs_found_opposite=0,
                       pos_cone_with_webs=0)
            for _ in range(N):
                v = sample_kin(region, k, rng)
                l, pos, pn, lines = near_star(v, rng)
                L = frozenset(l)
                eng = RulesEngine(l, pos)
                eng.index(L, pn)
                cnt["points"] += 1
                for (S, B1, B2, xst, gain) in eng.wall_log:
                    cnt["walls"] += 1
                    mS = lines.m(S)
                    for h in (Fr(1, 10 ** 9), Fr(-1, 10 ** 9)):
                        x = add(xst, scal(h, mS))
                        for (a, b) in AB + [(2, 1), (1, 2)]:
                            ch = {i: scal(a, l[i]) for i in B1}
                            ch.update({j: scal(b, l[j]) for j in B2})
                            m = add(scal(a, lines.m(B1)), scal(b, lines.m(B2)))
                            ch["X"] = (-m[0], -m[1])
                            ps = problem_pos(pos, S, x)
                            Z = Zc(ch, ps)
                            try:
                                ws = webs(ch, ps, "X", "phase")
                            except Degenerate:
                                continue
                            if (a, b) in AB:
                                cnt["charges_tested"] += 1
                                if ws:
                                    key = "webs_found_ray" if Z[0] > 0 else "webs_found_opposite"
                                    cnt[key] += 1
                                    fails.append(("mixed-sign charge has webs", region, k, v, sorted(S), sorted(B1),
                                                  (a, b), len(ws)))
                            elif ws:
                                cnt["pos_cone_with_webs"] += 1
            print(f"exact n={k + 1} {region:12s} {cnt}", flush=True)
            for key, val in cnt.items():
                tot[key] += val
    print("TOTAL", dict(tot))
    print("FAILURES", len(fails))
    for f in fails[:30]:
        print("  ", f)


def ostar_section(N, kmin, kmax, seed):
    rng = random.Random(seed)
    tot = defaultdict(int)
    fails = []
    for k in range(kmin, kmax + 1):
        for region in REGIONS:
            cnt = dict(points=0, agree=0)
            for _ in range(N):
                v = sample_kin(region, k, rng)
                lt, n = momenta(v)
                M = amplitude(lt, n)
                l, pos, lines = general_starlike(v, rng)
                L = frozenset(l)
                xs = points_on_line(lines, L)
                pn = xs[-1]
                assert minus_downstream(lines, pn, L)
                I = RulesEngine(l, pos).index(L, pn)
                W, _ = web_count(problem_charges(l, L), problem_pos(pos, L, pn), "X", "along")
                cnt["points"] += 1
                if I == W == M:
                    cnt["agree"] += 1
                else:
                    fails.append(("ostar", region, k, v, dict(I=I, W=W, M=M)))
            print(f"ostar n={k + 1} {region:12s} {cnt}", flush=True)
            for key, val in cnt.items():
                tot[key] += val
    print("TOTAL", dict(tot))
    print("FAILURES", len(fails))
    for f in fails[:30]:
        print("  ", f)


if __name__ == "__main__":
    sec = sys.argv[1]
    N, kmin, kmax, seed = (int(a) for a in sys.argv[2:6])
    dict(star=star_section, t9=t9_section, refined=refined_section, exact=exact_section,
         ostar=ostar_section)[sec](N, kmin, kmax, seed)
