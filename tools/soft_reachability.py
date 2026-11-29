"""How far does GLSSW's soft bootstrap reach?  (open problem O5; docs/lw-infinity.md, section 4)

  python tools/soft_reachability.py [--seed 5] [--points 80 80 60 25]      # counts for n = 4, 5, 6, 7

A point is 'reachable' if for some plus leg s the amplitude stays one polynomial along the straight path that scales
lt_s to 0 (smwc.ward.soft_reachable).  Exact arithmetic.  n = 7 takes a few minutes.
"""
import argparse, os, random, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from smwc.kinematics import sample_general, sample_one_incoming, chamber_label
from smwc.scattering import half_plane
from smwc.ward import soft_reachable


def region(v):
    if not half_plane(v):
        return "surrounding"
    if all(x[0] > 0 for x in v):
        return "decay" if chamber_label(v) in (len(v) - 1, 1) else "one-incoming interior"
    return "half-plane, mixed omega"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=5)
    ap.add_argument("--points", type=int, nargs=4, default=[80, 80, 60, 25])
    a = ap.parse_args()
    rng = random.Random(a.seed)
    stats = {}
    for k, reps in zip((3, 4, 5, 6), a.points):
        hi = {3: 12, 4: 15, 5: 25, 6: 40}[k]
        for _ in range(reps):
            v = sample_general(k, rng, hi) if rng.random() < 0.5 else sample_one_incoming(k, rng, 1, hi)
            try:
                ok = any(soft_reachable(v, s) for s in range(k))
            except (ZeroDivisionError, ArithmeticError):
                continue
            st = stats.setdefault((k + 1, region(v)), [0, 0]); st[0] += 1; st[1] += ok
    for key in sorted(stats):
        print(f"n={key[0]} {key[1]:<26} reachable along some straight soft path: {stats[key][1]}/{stats[key][0]}")


if __name__ == "__main__":
    main()
