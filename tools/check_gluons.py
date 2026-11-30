"""Scaled checks of the gluon claims T13-T15 (docs/gluons.md), exact arithmetic, fixed seed.

  T13  free_ks(v)[w] == gluon_general(reverse(w), lt) for every ordering w
  T14  dc_image(free_ks(v), v) == amplitude_resummed(v)                      (graviton B11)
  T15  dc_image(free_ks(v), v, [.]_t) == refined_amplitude(v, t), t = 2, 5/3, 3/2   (k <= --refined-max)

Usage: python tools/check_gluons.py --seed 11 --plan 3:40,4:40,5:30,6:12,7:3 --refined-max 6
"""
import argparse, itertools, os, sys, time
from fractions import Fraction as F
import random
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from smwc.kinematics import sample_one_incoming, sample_general, sample_surrounding, momenta
from smwc.flow import amplitude_resummed, refined_amplitude
from smwc.tropical import qnum
from smwc.colour import free_ks, gluon_general, dc_image

ap = argparse.ArgumentParser()
ap.add_argument("--seed", type=int, default=11)
ap.add_argument("--plan", default="3:40,4:40,5:30")
ap.add_argument("--refined-max", type=int, default=5)
a = ap.parse_args()
rng = random.Random(a.seed)
tot = dict(points=0, orderings=0, t13_fail=0, t14_fail=0, t15_points=0, t15_fail=0)
t0 = time.time()
for k, reps in (tuple(map(int, x.split(":"))) for x in a.plan.split(",")):
    hi = 9 if k <= 5 else 40
    for name, sampler in (("one-incoming", sample_one_incoming), ("mixed", sample_general), ("surrounding", sample_surrounding)):
        for _ in range(reps):
            v = sampler(k, rng, hi=max(hi, 13)) if name == "one-incoming" else sampler(k, rng, hi=hi)
            lt, n = momenta(v)
            C = free_ks(v)
            for w in itertools.permutations(range(k)):
                tot["orderings"] += 1
                if C.get(w, 0) != gluon_general(tuple(x + 1 for x in reversed(w)), lt):
                    tot["t13_fail"] += 1; print("T13 FAIL", v, w)
            if dc_image(C, v) != amplitude_resummed(v):
                tot["t14_fail"] += 1; print("T14 FAIL", v)
            if k <= a.refined_max:
                tot["t15_points"] += 1
                for t in (F(2), F(5, 3), F(3, 2)):
                    if dc_image(C, v, lambda d: qnum(d, t)) != refined_amplitude(v, t):
                        tot["t15_fail"] += 1; print("T15 FAIL", v, t); break
            tot["points"] += 1
        print(f"n={k + 1} {name}: done  {tot}  [{time.time() - t0:.0f}s]", flush=True)
ok = tot["t13_fail"] == tot["t14_fail"] == tot["t15_fail"] == 0
print("PASS" if ok else "FAIL", tot)
