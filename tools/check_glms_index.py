"""Scaled checks of claim T16 (docs/glms-index.md): GLMS's matrix-theory index by their own wall-crossing rules.

For each sampled point (plus legs with primitive integer charges, in one-incoming, mixed and surrounding regions):
  star    star-like configuration: web_count (every root) == GLMS rules, minus-leg brane moving == B11
  star2   a second, independent perturbation of the star: web_count == GLMS rules == B11
  npedge  does some web at the star have an edge of non-primitive charge?  (not a check: a statistic)
  O(1)    the star moved by O(1): GLMS rules (minus brane moving, when its start is empty) == web count,
          and GLMS rules with every brane moving (strings of any charge counted 1) == web count
  flow    the index with the minus-leg brane at x == T9's F(L; theta(x)); 0 far upstream, M_n far downstream
  refined motivic rule [m]_t at the star == T10's refined amplitude (t = 2, 5/3), for n <= --refined-max

Usage: python tools/check_glms_index.py --seed 11 --plan 2:40,3:40,4:40,5:40,6:12 --refined-max 5
(k:reps = number of plus legs : points per region; n = k + 1.)
"""
import argparse, os, sys, time, random
from fractions import Fraction as F
from math import gcd
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from smwc.kinematics import sample_one_incoming, sample_general, sample_surrounding, momenta, in_decay_chamber
from smwc.glssw import amplitude
from smwc.flow import flow_function, corrections, refined_amplitude
from smwc.glms import glms_index as decay_product
from smwc import webs
from smwc.webs import web_count, glms_index, perturbed_star, star_like


def primitive_sample(region, k, rng):
    while True:
        v = (sample_one_incoming(k, rng, 1, 9) if region == "one-incoming" else
             sample_general(k, rng) if region == "mixed" else sample_surrounding(k, rng))
        if all(gcd(abs(x), abs(y)) == 1 for x, y in v):
            return v


def primitive_only_count(c, p):
    """Web count restricted to webs all of whose edges have primitive charge."""
    m = len(c); z = m - 1; k = m - 1
    cs, mu = {}, {}
    for mask in range(1, 1 << k):
        idx = [i for i in range(k) if mask >> i & 1]
        cs[mask] = webs.vsum(c[i] for i in idx); mu[mask] = sum(webs.det(c[i], p[i]) for i in idx)
    sub = {}
    for mask in sorted(range(1, 1 << k), key=lambda x: bin(x).count("1")):
        if mask & (mask - 1) == 0:
            sub[mask] = {p[mask.bit_length() - 1]: 1}; continue
        if gcd(int(cs[mask][0]), int(cs[mask][1])) != 1:
            sub[mask] = {}; continue
        low = mask & -mask; rest = mask ^ low; d = {}; s = rest
        while True:
            m1 = low | s; m2 = mask ^ m1
            if m2:
                c1, c2 = cs[m1], cs[m2]; x = webs.meet(c1, mu[m1], c2, mu[m2])
                a1 = sum(w for s1, w in sub[m1].items() if webs.along(webs.vsub(x, s1), c1) > 0)
                a2 = sum(w for s2, w in sub[m2].items() if webs.along(webs.vsub(x, s2), c2) > 0)
                if a1 and a2:
                    d[x] = d.get(x, 0) + abs(webs.det(c1, c2)) * a1 * a2
            if s == 0:
                break
            s = (s - 1) & rest
        sub[mask] = d
    full = (1 << k) - 1
    return sum(w for s0, w in sub[full].items() if webs.along(webs.vsub(p[z], s0), cs[full]) > 0)


def one_point(v, rng, refined, one_incoming):
    lt, n = momenta(v)
    c = [lt[a] for a in range(1, n + 1)]
    M = amplitude(lt, n)
    r = dict(star=0, star2=0, npedge=0, o1_sink=0, o1_sink_n=0, o1_all=0, o1_all_np=0, o1_neq=0, flow=0, flow_n=0,
             refined=0, refined_n=0, fails=[])
    cc, p = perturbed_star(c, rng)
    assert star_like(cc, p)
    wc = {web_count(cc, p, z) for z in range(n)}
    g = glms_index(cc, p, mode="sink")
    r["star"] = int(wc == {M} and g == M)
    if not r["star"]:
        r["fails"].append(("star", v, M, wc, g))
    r["npedge"] = int(primitive_only_count(cc, p) != M)
    c3, p3 = perturbed_star(c, rng)
    r["star2"] = int(web_count(c3, p3) == M == glms_index(c3, p3, mode="sink"))
    c4, p4 = perturbed_star(c, rng, F(rng.randint(1, 12), 4))
    w4 = {web_count(c4, p4, z) for z in range(n)}
    assert len(w4) == 1
    w4 = w4.pop()
    r["o1_neq"] = int(w4 != M)
    try:
        g4 = glms_index(c4, p4, mode="sink")
        r["o1_sink_n"] = 1; r["o1_sink"] = int(g4 == w4)
        if g4 != w4:
            r["fails"].append(("O(1) sink", v, w4, g4))
    except AssertionError:
        pass                    # the minus brane's empty start is not available here (reversed webs)
    before = webs.STATS["nonprimitive_strings"]
    g4 = glms_index(c4, p4, mode="all", any_charge=True)
    r["o1_all"] = int(g4 == w4); r["o1_all_np"] = int(webs.STATS["nonprimitive_strings"] > before)
    if g4 != w4:
        r["fails"].append(("O(1) all", v, w4, g4))
    A = corrections(v)
    P = (-cc[-1][0], -cc[-1][1])
    u = (p[-1][0] * P[0] + p[-1][1] * P[1]) / (P[0] ** 2 + P[1] ** 2)
    for s in [F(rng.randint(-4000, 4000), 10 ** 6) for _ in range(4)] + [F(-1, 2), F(1, 2)]:
        x = (p[-1][0] + (s - u) * P[0], p[-1][1] + (s - u) * P[1])
        q = list(p); q[-1] = x
        theta = [webs.det(cc[a], webs.vsub(p[a], x)) for a in range(n - 1)]
        try:
            f = flow_function(v, range(n - 1), theta, A)
            gq = glms_index(cc, q, mode="sink")
        except (ZeroDivisionError, ValueError):
            continue
        ok = gq == f and (s != F(-1, 2) or f == 0) and (s != F(1, 2) or f == M)
        r["flow_n"] += 1; r["flow"] += ok
        if not ok:
            r["fails"].append(("flow", v, s, gq, f))
    if refined:
        for t in (F(2), F(5, 3)):
            gr = glms_index(cc, p, mode="sink", t=t)
            r["refined_n"] += 1; ok = gr == refined_amplitude(v, t); r["refined"] += ok
            if not ok:
                r["fails"].append(("refined", v, t))
    if one_incoming and in_decay_chamber(v):
        assert M == decay_product(v)            # GLMS (5.12)
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--plan", default="2:10,3:10,4:10")
    ap.add_argument("--refined-max", type=int, default=5)
    a = ap.parse_args()
    rng = random.Random(a.seed)
    t0 = time.time()
    rows = []
    for k, reps in (tuple(map(int, x.split(":"))) for x in a.plan.split(",")):
        for region in ("one-incoming", "mixed", "surrounding"):
            if region == "surrounding" and k < 3:
                continue
            tot = dict(pts=0, star=0, star2=0, npedge=0, o1_sink=0, o1_sink_n=0, o1_all=0, o1_all_np=0, o1_neq=0,
                       flow=0, flow_n=0, refined=0, refined_n=0)
            skipped = 0
            while tot["pts"] < reps:
                v = primitive_sample(region, k, rng)
                try:
                    r = one_point(v, rng, k + 1 <= a.refined_max, region == "one-incoming")
                except ValueError as e:
                    if "degenerate" in str(e):
                        skipped += 1; continue
                    raise
                for f in r.pop("fails"):
                    print("FAIL", f, flush=True)
                tot["pts"] += 1
                for key in r:
                    tot[key] += r[key]
            P = tot["pts"]
            line = (f"n={k + 1} {region:12s} {P:3d} pts | star {tot['star']}/{P}, 2nd perturbation {tot['star2']}/{P}, "
                    f"non-primitive edge in some web {tot['npedge']}/{P} | O(1) moves (count != M at {tot['o1_neq']}): "
                    f"minus brane moving {tot['o1_sink']}/{tot['o1_sink_n']}, all branes moving {tot['o1_all']}/{P} "
                    f"(needed a non-primitive string at {tot['o1_all_np']}) | flow {tot['flow']}/{tot['flow_n']}"
                    + (f" | refined {tot['refined']}/{tot['refined_n']}" if tot["refined_n"] else "")
                    + (f" | degenerate samples skipped {skipped}" if skipped else ""))
            print(line, flush=True)
            rows.append(line)
    print(f"total {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
