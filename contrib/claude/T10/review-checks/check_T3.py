"""Part 1(c): Theorem 3, M_n(t) = F_t(L; theta_+^L) == N^trop_t (Block-Goettsche), as Laurent
polynomials and at t in {2, 5/3, -3/2}; two offset sets per point; M_n(1) == GLSSW B11."""
import sys, random, time
sys.path.insert(0, '/tmp/t10check')
from core import *
from smwc.kinematics import momenta, sample_one_incoming, sample_general, sample_surrounding
from smwc.glssw import amplitude

TS = [Fr(2), Fr(5, 3), Fr(-3, 2)]


def rand_offsets(k, rng):
    return [Fr(rng.randint(-10 ** 5, 10 ** 5), rng.randint(1, 997)) for _ in range(k)]


if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 11)
    plan = {3: 60, 4: 50, 5: 30}
    samplers = [sample_one_incoming, sample_general, sample_surrounding]
    t0 = time.time()
    tot = dict()
    fails = []
    extra = dict(palindromic=0, nonneg=0, half=0, surround=0, A_nonzero_points=0, M_ne_Vbar_t=0, n=0,
                 pal_chi_fail_points=0, pal_A_fail_points=0)
    for k, npts in plan.items():
        for samp in samplers:
            key = (k + 1, samp.__name__)
            r = dict(points=0, lp_ok=0, eval_ok=0, b11_ok=0, offsets_ok=0)
            for _ in range(npts):
                v = samp(k, rng)
                fl = Flow(v)
                M = fl.M()
                L = (1 << k) - 1
                N1 = Trop(v, rand_offsets(k, rng)).N(L)
                N2 = Trop(v, rand_offsets(k, rng)).N(L)
                lt, n = momenta(v)
                amp = amplitude(lt, n)
                r['points'] += 1
                r['lp_ok'] += (M == N1)
                r['eval_ok'] += all(M.ev(t) == N1.ev(t) for t in TS)
                r['b11_ok'] += (M.ev(1) == amp)
                r['offsets_ok'] += (N1 == N2)
                if not (M == N1 and M.ev(1) == amp and N1 == N2):
                    fails.append((v, M, N1, N2, amp))
                extra['n'] += 1
                extra['palindromic'] += M.palindromic()
                extra['nonneg'] += M.nonneg()
                hp = half_plane(v)
                extra['half'] += hp
                extra['surround'] += (not hp)
                # does A_t vanish on all blocks?  is M different from the finest-partition term?
                anz = any(not fl.A(S).is_zero() for S in range(1, L + 1) if popcount(S) >= 2)
                extra['A_nonzero_points'] += anz
                finest = [1 << a for a in range(k)]
                vbar = fl.chi_partition(finest, fl.theta_plus(L))
                extra['M_ne_Vbar_t'] += not (M == vbar)
                # palindromicity of the ingredients
                if not all(c.palindromic() for c in [fl.chi_partition(pi, fl.theta_plus(L)) for pi in fl.parts(L)]):
                    extra['pal_chi_fail_points'] += 1
                if not all(fl.A(S).palindromic() for S in range(1, L + 1)):
                    extra['pal_A_fail_points'] += 1
            tot[key] = r
            print(key, r, '%.1fs' % (time.time() - t0), flush=True)
    print('extra:', extra)
    print('fails:', len(fails))
    for f in fails[:5]:
        print('  FAIL', f)
