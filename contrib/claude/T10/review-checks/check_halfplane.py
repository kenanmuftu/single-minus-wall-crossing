"""Part 1(d): half-plane remark.  In half-plane configurations
  - A_t(B) = 0 for every block |B| >= 2,
  - stronger: for every S and every sigma |- S with >= 2 blocks there is NO theta_-^S-stable pattern
    at all (#_q == 0 identically), and the reason is combinatorial: the extreme block is a sink with
    theta_-({sink}) > 0;
  - M_n(t) = chi_t(Q_finest; theta_+) = t^{-d} P(t^2) with P palindromic of degree d, nonneg coeffs.
Also contrasts with surrounding configurations."""
import sys, random, time
sys.path.insert(0, '/tmp/t10check')
from core import *
from smwc.kinematics import generic, sample_one_incoming, sample_general, sample_surrounding


def rand_halfplane_mixed(k, rng, hi=9):
    """half-plane configurations with mixed signs of the first coordinate"""
    while True:
        v = [(rng.randint(-hi, hi), rng.randint(-hi, hi)) for _ in range(k)]
        if any(x == (0, 0) for x in v) or not generic(v):
            continue
        if not half_plane(v):
            continue
        if all(x[0] > 0 for x in v) or all(x[0] < 0 for x in v):
            continue
        return v


if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
    st = dict(configs=0, blocks_checked=0, A_nonzero=0, quivers_checked=0, stable_pattern_found=0,
              sink_argument_ok=0, M_eq_finest=0, P_palindromic_deg_d=0, P_nonneg=0)
    sur = dict(configs=0, A_nonzero_blocks=0, blocks=0, configs_with_A_nonzero=0, sizes_with_A_nonzero=set())
    t0 = time.time()
    for it in range(150):
        k = [3, 4, 5][it % 3]
        g = it % 3
        v = sample_one_incoming(k, rng) if g == 0 else rand_halfplane_mixed(k, rng)
        if g == 2:
            # also half-plane points drawn by sample_general
            while True:
                v = sample_general(k, rng)
                if half_plane(v):
                    break
        assert half_plane(v)
        st['configs'] += 1
        fl = Flow(v)
        L = (1 << k) - 1
        for S in range(1, L + 1):
            if popcount(S) < 2:
                continue
            st['blocks_checked'] += 1
            if not fl.A(S).is_zero():
                st['A_nonzero'] += 1
            thm = fl.theta_minus(S)
            for sigma in fl.parts(S):
                if len(sigma) < 2:
                    continue
                st['quivers_checked'] += 1
                blocks = [fl.m(B) for B in sigma]
                th = [sum((Fr(thm[a]) for a in bits(B)), Fr(0)) for B in sigma]
                pairs, sp = stable_patterns(blocks, th)
                if sp:
                    st['stable_pattern_found'] += 1
                # sink argument: some block with no outgoing arrows and theta_- > 0
                outdeg = [sum(1 for (i, j, a) in pairs if i == x) for x in range(len(blocks))]
                if any(outdeg[x] == 0 and th[x] > 0 for x in range(len(blocks))):
                    st['sink_argument_ok'] += 1
        M = fl.M()
        finest = [1 << a for a in range(k)]
        blocks = [fl.m(B) for B in finest]
        thp = fl.theta_plus(L)
        P = count_q(blocks, [Fr(thp[a]) for a in range(k)])
        d = sum(a for (_, _, a) in quiver_pairs(blocks)) - (k - 1)
        st['M_eq_finest'] += (M == fl.chi_partition(finest, thp))
        c = [int(x) for x in P.coeffs()]
        st['P_palindromic_deg_d'] += (P.degree() == d and c == c[::-1])
        st['P_nonneg'] += all(x >= 0 for x in c)
    print('half-plane:', st, '%.1fs' % (time.time() - t0))
    for it in range(90):
        k = [3, 4, 5][it % 3]
        v = sample_surrounding(k, rng)
        fl = Flow(v)
        L = (1 << k) - 1
        sur['configs'] += 1
        anyA = False
        for S in range(1, L + 1):
            if popcount(S) < 2:
                continue
            sur['blocks'] += 1
            if not fl.A(S).is_zero():
                sur['A_nonzero_blocks'] += 1
                anyA = True
                sur['sizes_with_A_nonzero'].add(popcount(S))
                assert not half_plane([v[a] for a in bits(S)]), "A_t != 0 on a half-plane block"
        sur['configs_with_A_nonzero'] += anyA
    print('surrounding (contrast):', sur, '%.1fs' % (time.time() - t0))
