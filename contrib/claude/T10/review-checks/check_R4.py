"""Part 1(b): Proposition R4, Omega_t(S; x) == F_t(S; theta(x)), at random (S, offsets, x).
For each (configuration, offsets, S) every chamber along l_S is visited (one point between each pair
of consecutive jump points, plus one beyond each end)."""
import sys, random, time
sys.path.insert(0, '/tmp/t10check')
from core import *
from smwc.kinematics import sample_one_incoming, sample_general, sample_surrounding

TS = [Fr(2), Fr(5, 3), Fr(-3, 2)]


def rand_offsets(k, rng):
    return [Fr(rng.randint(-10 ** 5, 10 ** 5), rng.randint(1, 997)) for _ in range(k)]


def points_on_line(tr, S, rng):
    mS = tr.m(S)
    cS = tr.cS(S)
    # base point x0 on l_S: [mS x] = -c(S)
    w = (1, 0) if br(mS, (1, 0)) != 0 else (0, 1)
    lam = -cS / br(mS, w)
    x0 = (lam * w[0], lam * w[1])
    assert br(mS, x0) + cS == 0

    def param(x):
        d = (x[0] - x0[0], x[1] - x0[1])
        return d[0] / mS[0] if mS[0] != 0 else d[1] / mS[1]
    stars = []
    low = S & -S
    rest = S ^ low
    sub = rest
    while sub:
        B2 = sub; B1 = S ^ B2
        stars.append(param(tr.meet(B1, B2)))
        sub = (sub - 1) & rest
    stars = sorted(set(stars))
    pts = []
    pts.append(stars[0] - 1 - Fr(rng.randint(0, 1000), 7))
    for a, b in zip(stars, stars[1:]):
        r = Fr(rng.randint(1, 999), 1000)
        pts.append(a + r * (b - a))
    pts.append(stars[-1] + 1 + Fr(rng.randint(0, 1000), 7))
    return [(x0[0] + s * mS[0], x0[1] + s * mS[1]) for s in pts], len(stars)


def run(rng, plan):
    stats = dict(points=0, fail=0, fail_eval=0, nonzero=0, classes=0, chambers_with_jumps=0,
                 far_minus_zero=0, far_plus_is_N=0)
    fails = []
    per = {}
    for (k, sampler, nconf) in plan:
        key = (k, sampler.__name__)
        per.setdefault(key, [0, 0, 0])
        for _ in range(nconf):
            v = sampler(k, rng)
            fl = Flow(v)
            for rep in range(2):          # two offset sets per configuration
                tr = Trop(v, rand_offsets(k, rng))
                L = (1 << k) - 1
                Ss = [S for S in range(1, L + 1) if popcount(S) >= 2]
                for S in rng.sample(Ss, min(len(Ss), 4)) + [L]:
                    stats['classes'] += 1
                    xs, nst = points_on_line(tr, S, rng)
                    for idx, x in enumerate(xs):
                        th = tr.theta(x, S)
                        Om = tr.Omega(S, x)
                        Fv = fl.F(S, th)
                        stats['points'] += 1
                        stats['nonzero'] += not Om.is_zero()
                        per[key][0] += 1
                        per[key][1] += (Om == Fv)
                        per[key][2] += not Om.is_zero()
                        if not (Om == Fv):
                            stats['fail'] += 1
                            fails.append((v, tr.c, S, x, Om, Fv))
                        for t in TS[:1]:
                            if Om.ev(t) != Fv.ev(t):
                                stats['fail_eval'] += 1
                        if idx == 0 and Om.is_zero():
                            stats['far_minus_zero'] += 1
                        if idx == len(xs) - 1 and Om == tr.N(S) and Fv == fl.F(S, fl.theta_plus(S)):
                            stats['far_plus_is_N'] += 1
    stats['per_type(points,agree,nonzero)'] = per
    return stats, fails


if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 7)
    plan = [(3, sample_surrounding, 30), (4, sample_surrounding, 30), (5, sample_surrounding, 10),
            (4, sample_one_incoming, 8), (4, sample_general, 8), (5, sample_general, 6)]
    t0 = time.time()
    st, fl = run(rng, plan)
    print('Prop R4:', st, 'fails:', len(fl), '%.1fs' % (time.time() - t0))
    for f in fl[:5]:
        print('  FAIL', f)
