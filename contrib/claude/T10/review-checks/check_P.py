"""Corollary P (claim T18): M_n >= max_T prod_v |[m_left m_right]|, via tree-adapted offsets.
Own tropical counter (core.Trop); M_n from GLSSW B11 (smwc.glssw.amplitude); M_n(t) from core.Flow."""
import sys, random, time
sys.path.insert(0, '/tmp/t10check')
from core import *
from smwc.kinematics import momenta, sample_one_incoming, sample_general, sample_surrounding
from smwc.glssw import amplitude


def internal_nodes(tree, out):
    if isinstance(tree, int):
        return
    out.append(tree)
    internal_nodes(tree[0], out); internal_nodes(tree[1], out)


def mult(tree, legs):
    nodes = []
    internal_nodes(tree, nodes)
    m = 1; mt = ONE
    for (a, b) in nodes:
        x = abs(br(msum(legs, Trop.mask(a)), msum(legs, Trop.mask(b))))
        m *= x; mt = mt * qint(x)
    return m, mt


def adapted_offsets(tree, legs, rng):
    """root at 0; each internal child at parent - s*charge (s > 0); l_a through leaf a's parent."""
    k = len(legs)
    c = [None] * k

    def place(node, p):
        for child in node:
            if isinstance(child, int) and popcount(child) == 1 and not isinstance(child, tuple):
                a = bits(child)[0]
                c[a] = -br(legs[a], p)
            else:
                mX = msum(legs, Trop.mask(child))
                s = Fr(rng.randint(1, 50), rng.randint(1, 7))
                place(child, (p[0] - s * mX[0], p[1] - s * mX[1]))
    place(tree, (Fr(0), Fr(0)))
    return c


def det(M):
    M = [row[:] for row in M]
    n = len(M); d = Fr(1)
    for i in range(n):
        piv = next((r for r in range(i, n) if M[r][i] != 0), None)
        if piv is None:
            return Fr(0)
        if piv != i:
            M[i], M[piv] = M[piv], M[i]; d = -d
        d *= M[i][i]
        for r in range(i + 1, n):
            f = M[r][i] / M[i][i]
            for j in range(i, n):
                M[r][j] -= f * M[i][j]
    return d


def system_det(tree, legs):
    """vertex-position system: for each internal v and child X: [m_X, p_v] = -c(X)."""
    nodes = []
    internal_nodes(tree, nodes)
    idx = {id(v): i for i, v in enumerate(nodes)}
    rows = []
    for v in nodes:
        for X in v:
            mX = msum(legs, Trop.mask(X))
            row = [Fr(0)] * (2 * len(nodes))
            row[2 * idx[id(v)]] = Fr(mX[1]); row[2 * idx[id(v)] + 1] = Fr(-mX[0])
            rows.append(row)
    return det(rows)


if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 31)
    samplers = [sample_one_incoming, sample_general, sample_surrounding]
    st = dict(points=0, trees_tested=0, curve_persists=0, N_eq_M=0, bound_ok=0, refined_eq=0, refined_bound_ok=0,
              pal_nonneg_nonzero=0, det_ok=0, strict=0, n4_points=0, n4_equal_max=0, n4_jacobi=0, n4_only_largest=0)
    per_n = {}
    t0 = time.time()
    for k, npts in ((3, 90), (4, 60), (5, 45), (6, 6)):
        for it in range(npts):
            v = samplers[it % 3](k, rng)
            lt, n = momenta(v)
            M = amplitude(lt, n)
            Mt = Flow(v).M()
            L = (1 << k) - 1
            trees = Trop(v, [0] * k).trees(L)
            mults = [mult(T, v) for T in trees]
            mx = max(m for m, _ in mults)
            st['points'] += 1
            st['bound_ok'] += (M >= mx and mx > 0)
            st['strict'] += (M > mx)
            per_n.setdefault(n, [0, 0]); per_n[n][0] += 1; per_n[n][1] += (M > mx)
            st['refined_bound_ok'] += all((Mt - mt).nonneg() for _, mt in mults)
            st['pal_nonneg_nonzero'] += (Mt.palindromic() and Mt.nonneg() and not Mt.is_zero())
            # tree-adapted offsets: all trees for k <= 4, 6 random trees otherwise
            test = trees if k <= 4 else rng.sample(trees, min(len(trees), 6 if k == 5 else 2))
            for T in test:
                st['trees_tested'] += 1
                c0 = adapted_offsets(T, v, rng)
                c = [x + Fr(rng.randint(-10 ** 6, 10 ** 6), 10 ** 12) for x in c0]   # small generic perturbation
                tr = Trop(v, c)
                p, w = tr.realize(T)
                st['curve_persists'] += (w is not None)
                N = tr.N(L)
                st['N_eq_M'] += (N.ev(1) == M)
                st['refined_eq'] += (N == Mt)
                d = system_det(T, v)
                st['det_ok'] += (abs(d) == mult(T, v)[0])
                if k == 3 and T is trees[[m for m, _ in mults].index(mx)]:
                    curves = tr.curves(L)
                    st['n4_only_largest'] += (len(curves) == 1)
            if k == 3:
                st['n4_points'] += 1
                st['n4_equal_max'] += (M == mx)
                ms = sorted(m for m, _ in mults)
                st['n4_jacobi'] += (ms[2] == ms[0] + ms[1])
        print(k + 1, '%.1fs' % (time.time() - t0), flush=True)
    print(st)
    print('strict (M > max) by n:', per_n)
