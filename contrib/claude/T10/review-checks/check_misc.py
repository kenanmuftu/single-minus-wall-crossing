"""Supporting checks for the review:
  1. t = 1 reduction: chi_1 == spanning-tree index (independent tree enumeration), any theta,
     acyclic and cyclic block quivers;
  2. every stable pattern is connected (and spanning); #_q is a polynomial (asserted in count_q);
  3. chi_t of cyclic block quivers: palindromic?  #_q with negative coefficients?  (i.e. is it a
     Poincare polynomial?);
  4. A_t(S) != 0  <=>  S surrounding?  (observation)
  5. a few n = 7 (k = 6) surrounding points for Theorem 3."""
import sys, random, time
sys.path.insert(0, '/tmp/t10check')
from core import *
from smwc.kinematics import generic, sample_surrounding, sample_general, sample_one_incoming
from check_R2 import rand_blocks


def connected(m, edges):
    parent = list(range(m))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for i, j in edges:
        parent[find(i)] = find(j)
    return len({find(x) for x in range(m)}) == 1


def rand_theta(m, rng):
    full = (1 << m) - 1
    while True:
        tp = [Fr(rng.randint(-50, 50)) for _ in range(m)]
        mu = sum(tp) / m
        th = [x - mu for x in tp]
        if all(theta_of(th, U) != 0 for U in range(1, full)):
            return th


if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
    t0 = time.time()
    s = dict(quivers=0, cyclic=0, t1_ok=0, stable_E=0, stable_disconnected=0, nonpal_chi=0, nonpal_cyclic=0,
             nonpal_acyclic=0, negcoef=0, nonzero=0)
    example = None
    for it in range(1500):
        m = [2, 3, 4, 5][it % 4]
        b = rand_blocks(m, rng, want_surround=(it % 2 == 0) and m >= 3)
        th = rand_theta(m, rng)
        s['quivers'] += 1
        pairs, st = stable_patterns(b, th)
        cyc = not half_plane(b)
        s['cyclic'] += cyc
        c = chi_t(b, th)
        s['nonzero'] += not c.is_zero()
        if c.ev(1) == tree_index(b, th):
            s['t1_ok'] += 1
        for E in st:
            s['stable_E'] += 1
            if not connected(m, [(pairs[p][0], pairs[p][1]) for p in bits(E)]):
                s['stable_disconnected'] += 1
        if not c.palindromic():
            s['nonpal_chi'] += 1
            if cyc:
                s['nonpal_cyclic'] += 1
            else:
                s['nonpal_acyclic'] += 1
        Q = count_q(b, th)
        if any(int(x) < 0 for x in Q.coeffs()):
            s['negcoef'] += 1
            if example is None or (m, sum(a for (_, _, a) in pairs)) < example[0]:
                example = ((m, sum(a for (_, _, a) in pairs)), b, th, Q)
    print('1-3:', s, '%.1fs' % (time.time() - t0))
    if example:
        print('   smallest example with negative coefficients: blocks', example[1], 'theta', [str(x) for x in example[2]], '#_q =', example[3])
    # tiny hand example: 3-cycle-type blocks
    b = [(1, 0), (0, 1), (-1, -1)]   # [b0 b1] = 1*1-... compute
    print('   tiny blocks', b, 'pairs', quiver_pairs(b))
    for th in ([Fr(1), Fr(1), Fr(-2)], [Fr(-1), Fr(-1), Fr(2)], [Fr(2), Fr(-1), Fr(-1)]):
        print('     theta', [str(x) for x in th], '#_q =', count_q(b, th), ' chi_t =', chi_t(b, th).coeffs())
    # 4. A_t(S) != 0 iff S surrounding?
    s4 = dict(blocks=0, surround=0, surround_A0=0, half_Anz=0)
    for it in range(120):
        k = [3, 4, 5][it % 3]
        v = sample_surrounding(k, rng) if it % 2 else sample_general(k, rng)
        fl = Flow(v)
        for S in range(1, 1 << k):
            if popcount(S) < 2:
                continue
            s4['blocks'] += 1
            sur = not half_plane([v[a] for a in bits(S)])
            Az = fl.A(S).is_zero()
            s4['surround'] += sur
            s4['surround_A0'] += sur and Az
            s4['half_Anz'] += (not sur) and (not Az)
    print('4:', s4, '%.1fs' % (time.time() - t0))
    # 5. n = 7
    s5 = dict(points=0, ok=0)
    for it in range(int(sys.argv[2]) if len(sys.argv) > 2 else 0):
        v = sample_surrounding(6, rng, hi=9)
        fl = Flow(v)
        M = fl.M()
        offs = [Fr(rng.randint(-10 ** 5, 10 ** 5), rng.randint(1, 997)) for _ in range(6)]
        N = Trop(v, offs).N((1 << 6) - 1)
        s5['points'] += 1
        s5['ok'] += (M == N)
        print('   n=7', v, M == N, M.ev(1), '%.1fs' % (time.time() - t0), flush=True)
    print('5:', s5)
