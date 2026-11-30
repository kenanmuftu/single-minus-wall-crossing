"""Part 1(a): Lemma R2 (refined jump rule) checked directly, plus the near-wall stability
equivalence pattern by pattern, plus the summed (F_t-level) jump across leg walls."""
import sys, random, time
sys.path.insert(0, '/tmp/t10check')
from core import *
from smwc.kinematics import generic, sample_one_incoming, sample_general, sample_surrounding

TS = [Fr(2), Fr(5, 3), Fr(-3, 2)]


def rand_blocks(m, rng, want_surround, hi=9):
    while True:
        v = []
        while len(v) < m:
            x = (rng.randint(-hi, hi), rng.randint(-hi, hi))
            if x != (0, 0):
                v.append(x)
        if not generic(v):
            continue
        if half_plane(v) == (not want_surround):
            return v


def is_stable(V, edges, theta):
    """V: list of vertices, edges: list of (i,j) inside V, theta: dict.  King convention."""
    V = list(V)
    n = len(V)
    for r in range(1, 1 << n):
        if r == (1 << n) - 1:
            continue
        U = {V[i] for i in range(n) if r >> i & 1}
        closed = all((j in U) for (i, j) in edges if i in U)
        if closed:
            th = sum((theta[u] for u in U), Fr(0))
            if th == 0:
                raise ValueError("non-generic")
            if not th < 0:
                return False
    return True


def wall_point(m, B1, rng):
    full = (1 << m) - 1
    B2 = full ^ B1
    i1, i2 = bits(B1), bits(B2)
    while True:
        tp = [Fr(rng.randint(-30, 30)) for _ in range(m)]
        s1 = sum(tp[i] for i in i1); s2 = sum(tp[i] for i in i2)
        th = [None] * m
        for i in i1:
            th[i] = tp[i] - s1 / len(i1)
        for i in i2:
            th[i] = tp[i] - s2 / len(i2)
        ok = all(theta_of(th, U) != 0 for U in range(1, full) if U not in (B1, B2))
        if ok:
            break
    while True:
        dp = [Fr(rng.randint(-30, 30)) for _ in range(m)]
        mu = sum(dp) / m
        d = [x - mu for x in dp]
        dB1 = sum(d[i] for i in i1)
        if dB1 == 0:
            continue
        if dB1 < 0:
            d = [-x for x in d]
        break
    eps = Fr(1)
    for U in range(1, full):
        if U in (B1, B2):
            continue
        dU = theta_of(d, U)
        if dU != 0:
            eps = min(eps, abs(theta_of(th, U)) / abs(dU) / 2)
    plus = [th[i] + eps * d[i] for i in range(m)]
    minus = [th[i] - eps * d[i] for i in range(m)]
    assert theta_of(plus, B1) > 0 and theta_of(minus, B1) < 0
    return th, plus, minus


def block_level(rng, nsets):
    stats = dict(crossings=0, nonzero=0, fail_lp=0, fail_eval=0, fail_q=0, patterns=0, fail_pattern=0,
                 surround_sets=0, cyclic_sets=0, cases={1: 0, 2: 0, 3: 0, 4: 0})
    fails = []
    for it in range(nsets):
        m = [3, 4, 5][it % 3]
        surround = (it % 2 == 0)
        b = rand_blocks(m, rng, surround)
        stats['surround_sets'] += surround
        pairs = quiver_pairs(b)
        # oriented cycle?
        adj = {i: [j for (i2, j, a) in pairs if i2 == i] for i in range(m)}
        def has_cycle():
            color = [0] * m
            def dfs(u):
                color[u] = 1
                for w in adj[u]:
                    if color[w] == 1 or (color[w] == 0 and dfs(w)):
                        return True
                color[u] = 2
                return False
            return any(color[u] == 0 and dfs(u) for u in range(m))
        stats['cyclic_sets'] += has_cycle()
        full = (1 << m) - 1
        for B1 in range(1, full):
            B2 = full ^ B1
            th, plus, minus = wall_point(m, B1, rng)
            stats['crossings'] += 1
            jump = chi_t(b, plus) - chi_t(b, minus)
            i1, i2 = bits(B1), bits(B2)
            b1 = [b[i] for i in i1]; b2 = [b[i] for i in i2]
            c1 = chi_t(b1, [th[i] for i in i1])
            c2 = chi_t(b2, [th[i] for i in i2])
            mb = br(vsum(b1), vsum(b2))
            pred = qint(mb) * c1 * c2
            if not jump.is_zero():
                stats['nonzero'] += 1
            if not (jump == pred):
                stats['fail_lp'] += 1
                fails.append(('R2', b, B1, th, jump, pred))
            for t in TS:
                if jump.ev(t) != pred.ev(t):
                    stats['fail_eval'] += 1
            # #_q level: jump = #(B1) #(B2) (q^a12 - q^a21)/(q-1)
            a12 = sum(a for (i, j, a) in pairs if (B1 >> i) & 1 and (B2 >> j) & 1)
            a21 = sum(a for (i, j, a) in pairs if (B2 >> i) & 1 and (B1 >> j) & 1)
            qj = count_q(b, plus) - count_q(b, minus)
            num = flint.fmpz_poly([0] * a12 + [1]) - flint.fmpz_poly([0] * a21 + [1])
            Q, R = divmod(num * count_q(b1, [th[i] for i in i1]) * count_q(b2, [th[i] for i in i2]), flint.fmpz_poly([-1, 1]))
            assert R.is_zero()
            if not (qj == Q):
                stats['fail_q'] += 1
            assert a12 - a21 == mb
            # pattern-by-pattern near-wall equivalence
            thd_plus = {i: plus[i] for i in range(m)}
            thd_minus = {i: minus[i] for i in range(m)}
            thd_star = {i: th[i] for i in range(m)}
            for E in range(1 << len(pairs)):
                stats['patterns'] += 1
                edges = [(pairs[p][0], pairs[p][1]) for p in bits(E)]
                E1 = [(i, j) for (i, j) in edges if (B1 >> i) & 1 and (B1 >> j) & 1]
                E2 = [(i, j) for (i, j) in edges if (B2 >> i) & 1 and (B2 >> j) & 1]
                E12 = [(i, j) for (i, j) in edges if (B1 >> i) & 1 and (B2 >> j) & 1]
                E21 = [(i, j) for (i, j) in edges if (B2 >> i) & 1 and (B1 >> j) & 1]
                sp = is_stable(range(m), edges, thd_plus)
                sm = is_stable(range(m), edges, thd_minus)
                ok = True
                if not E12 and not E21:
                    stats['cases'][1] += 1
                    ok = (not sp) and (not sm)
                elif E12 and E21:
                    stats['cases'][2] += 1
                    ok = (sp == sm)
                else:
                    split = is_stable(i1, E1, thd_star) and is_stable(i2, E2, thd_star)
                    if E21:
                        stats['cases'][3] += 1
                        ok = (not sp) and (sm == split)
                    else:
                        stats['cases'][4] += 1
                        ok = (not sm) and (sp == split)
                if not ok:
                    stats['fail_pattern'] += 1
                    if len(fails) < 20:
                        fails.append(('pattern', b, B1, th, E))
    return stats, fails


def leg_level(rng, npts):
    """F_t(S; .) jump across theta(B1) = 0 at random leg-level wall points, S = all legs."""
    stats = dict(crossings=0, nonzero=0, fail=0, fail_partition=0, nonrefining_checked=0)
    fails = []
    samplers = [sample_one_incoming, sample_general, sample_surrounding]
    for it in range(npts):
        k = [3, 4, 5][it % 3]
        v = samplers[(it // 3) % 3](k, rng)
        fl = Flow(v)
        L = (1 << k) - 1
        B1 = rng.randint(1, L - 1)
        B2 = L ^ B1
        th, plus, minus = wall_point(k, B1, rng)
        thd = {a: th[a] for a in range(k)}
        pd = {a: plus[a] for a in range(k)}
        md = {a: minus[a] for a in range(k)}
        jump = fl.F(L, pd) - fl.F(L, md)
        pred = qint(br(fl.m(B1), fl.m(B2))) * fl.F(B1, thd) * fl.F(B2, thd)
        stats['crossings'] += 1
        stats['nonzero'] += not jump.is_zero()
        if not jump == pred:
            stats['fail'] += 1
            fails.append(('Flevel', v, B1, th, jump, pred))
        for pi in fl.parts(L):
            refines = all((B & B1) == B or (B & B2) == B for B in pi)
            if not refines:
                stats['nonrefining_checked'] += 1
                if not (fl.chi_partition(pi, pd) == fl.chi_partition(pi, md)):
                    stats['fail_partition'] += 1
    return stats, fails


if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 2026)
    t0 = time.time()
    st, fl = block_level(rng, 180)
    print('block level:', st, 'fails:', len(fl), '%.1fs' % (time.time() - t0))
    for f in fl[:5]:
        print('  FAIL', f)
    t0 = time.time()
    st2, fl2 = leg_level(rng, 180)
    print('leg level (F_t jump):', st2, 'fails:', len(fl2), '%.1fs' % (time.time() - t0))
    for f in fl2[:5]:
        print('  FAIL', f)
