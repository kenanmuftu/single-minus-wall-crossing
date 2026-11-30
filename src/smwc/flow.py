"""The flow / Coulomb-branch-type structure of GLSSW's formula B11 (docs/several-incoming.md).

For plus legs l_a (any signs of omega) and S a set of leg indices:
  * stable_tree_index(blocks, theta): the potential-free index chi_theta(Q) of the block quiver
        (a_{BB'} = max([m_B m_B'], 0) arrows B -> B'; cycles allowed): spanning trees whose every edge has
        theta < 0 on the side its arrow points into, weighted by the product of |brackets|;
  * vertex_dp(blocks, advanced): GLSSW's Vbar / V by a subset dynamic programme (same values as glssw.vertex);
  * corrections(vecs): A(S) for every nonempty S, from A({a}) = 1 and
        A(S) = - sum_{sigma |- S, |sigma| >= 2} V(sigma) prod_C A(C);
  * flow_function(vecs, S, theta, A): F(S; theta) = sum_{pi |- S} chi_theta(Q_pi) prod_B A(B);
  * amplitude_resummed(vecs): B11 as F(L; theta_+) = sum_pi Vbar(pi) prod_B A(B) (Lemma 1.2).  Much faster
        than glssw.amplitude (n = 9 in about a minute).
  * potential_free_poincare(blocks, theta): point count over F_q of the potential-free thin moduli of the block
        quiver (any quiver, cycles allowed), as (coefficients in q, dimension), by connected support patterns;
  * refined_index(blocks, theta, t): chi_t, the symmetrized point count of the potential-free thin moduli;
  * refined_corrections, refined_flow_function: A_t and F_t(S; theta), the same recursion with chi_t;
  * refined_amplitude(vecs, t): F_t(L; theta_+), the same resummation with Vbar, V replaced by symmetrized
        potential-free point counts at theta_+ / theta_- (E-polynomials; Poincare polynomials only for acyclic block
        quivers) (claim T10: equals the Block-Goettsche refined tropical count; proof in docs/several-incoming.md).
Exact arithmetic (int / Fraction).  Leg indices are 0-based positions in vecs.
"""
from fractions import Fraction as F
from .glssw import cayley_trees

__all__ = ["set_partitions", "stable_tree_index", "vertex_dp", "corrections", "flow_function",
           "amplitude_resummed", "potential_free_poincare", "refined_index", "refined_corrections",
           "refined_flow_function", "refined_amplitude"]


def _br(a, b):
    return a[1] * b[0] - a[0] * b[1]


def _num(x):
    return int(x) if x == int(x) else F(x)


def set_partitions(items):
    items = list(items)
    if not items:
        yield []
        return
    first = items[0]
    for p in set_partitions(items[1:]):
        for i in range(len(p)):
            yield p[:i] + [[first] + p[i]] + p[i + 1:]
        yield [[first]] + p


def stable_tree_index(blocks, theta):
    """chi_theta of the block quiver.  blocks: 2-vectors; theta: one real per block, summing to 0."""
    k = len(blocks)
    if k == 1:
        return 1
    tot = 0
    for edges in cayley_trees(k):
        w = 1
        for (u, v) in edges:
            b = _br(blocks[u], blocks[v])
            if b == 0:
                raise ZeroDivisionError("non-generic kinematics")
            head = v if b > 0 else u                      # b > 0: arrows u -> v
            adj = {i: [] for i in range(k)}
            for f in edges:
                if f != (u, v):
                    adj[f[0]].append(f[1]); adj[f[1]].append(f[0])
            seen = {head}; st = [head]
            while st:
                z = st.pop()
                for y in adj[z]:
                    if y not in seen:
                        seen.add(y); st.append(y)
            t = sum(theta[i] for i in seen)
            if t == 0:
                raise ZeroDivisionError("stability on a wall")
            if t > 0:
                w = 0
                break
            w *= abs(b)
        tot += w
    return tot


def vertex_dp(blocks, advanced):
    """GLSSW Cayley-tree vertex (advanced = Vbar, else V), O(3^k k^2).  For an edge from u to v whose v-side is C:
    [p_A, p_B] = [P - p_C, p_C] = [P, p_C], so the step function needs only sign([P, p_C]) * sign([b_u b_v])."""
    k = len(blocks)
    if k == 1:
        return 1
    bl = [(_num(b[0]), _num(b[1])) for b in blocks]
    full = (1 << k) - 1
    sums = [(0, 0)] * (full + 1)
    for S in range(1, full + 1):
        i = (S & -S).bit_length() - 1
        p = sums[S & (S - 1)]
        sums[S] = (p[0] + bl[i][0], p[1] + bl[i][1])
    P = sums[full]
    PB = [_br(P, s) for s in sums]
    BB = [[_br(bl[u], bl[v]) for v in range(k)] for u in range(k)]
    want = 1 if advanced else -1
    memo = {}

    def h(R, u):                                          # forests on R whose roots all attach to u
        if R == 0:
            return 1
        key = (R, u)
        if key in memo:
            return memo[key]
        low = R & -R
        tot = 0
        sub = R
        while sub:
            if sub & low:                                 # the tree containing the lowest element of R
                inner = 0
                s2 = sub
                while s2:
                    v = (s2 & -s2).bit_length() - 1
                    s2 &= s2 - 1
                    b = BB[u][v]; pb = PB[sub]
                    if b == 0 or pb == 0:
                        raise ZeroDivisionError("non-generic kinematics (on a wall)")
                    if (1 if pb > 0 else -1) * (1 if b > 0 else -1) == want:
                        inner += abs(b) * h(sub & ~(1 << v), v)
                if inner:
                    tot += inner * h(R & ~sub, u)
            sub = (sub - 1) & R
        memo[key] = tot
        return tot

    return h(full & ~1, 0)


def _canon(p):
    return tuple(sorted((frozenset(b) for b in p), key=lambda b: sorted(b)))


def corrections(vecs):
    """Return A as a function of a frozenset of leg indices (memoized)."""
    vecs = [(_num(a), _num(b)) for a, b in vecs]
    cacheA, cacheV = {}, {}

    def bvec(B):
        return (sum(vecs[i][0] for i in B), sum(vecs[i][1] for i in B))

    def V(bl):
        if bl not in cacheV:
            cacheV[bl] = vertex_dp([bvec(B) for B in bl], False)
        return cacheV[bl]

    def A(S):
        S = frozenset(S)
        if len(S) == 1:
            return 1
        if S in cacheA:
            return cacheA[S]
        tot = 0
        for p in set_partitions(sorted(S)):
            if len(p) < 2:
                continue
            bl = _canon(p)
            v = V(bl)
            if v == 0:
                continue
            prod = -v
            for B in bl:
                prod *= A(B)
                if prod == 0:
                    break
            tot += prod
        cacheA[S] = tot
        return tot

    return A


def flow_function(vecs, S, theta, A=None):
    """F(S; theta) = sum over set partitions pi of S of chi_theta(Q_pi) * prod_B A(B).  theta: one value per leg."""
    if A is None:
        A = corrections(vecs)
    tot = 0
    for p in set_partitions(sorted(S)):
        bl = [(sum(vecs[a][0] for a in B), sum(vecs[a][1] for a in B)) for B in p]
        g = stable_tree_index(bl, [sum(theta[a] for a in B) for B in p])
        if g == 0:
            continue
        prod = g
        for B in p:
            prod *= A(frozenset(B))
            if prod == 0:
                break
        tot += prod
    return tot


def amplitude_resummed(vecs):
    """GLSSW B11 for plus legs vecs (any signs of omega): sum_pi Vbar(pi) prod_B A(B), including pi = {L}."""
    vecs = [(_num(a), _num(b)) for a, b in vecs]
    A = corrections(vecs)
    L = list(range(len(vecs)))
    tot = 0
    for p in set_partitions(L):
        bl = _canon(p)
        if len(bl) == 1:
            tot += A(bl[0])
            continue
        vb = vertex_dp([(sum(vecs[i][0] for i in B), sum(vecs[i][1] for i in B)) for B in bl], True)
        if vb == 0:
            continue
        prod = vb
        for B in bl:
            prod *= A(B)
            if prod == 0:
                break
        tot += prod
    return tot


def _pmul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def _pdiv_qm1(c):
    out = [0] * (len(c) - 1); acc = 0
    for i in range(len(c) - 1, 0, -1):
        acc += c[i]; out[i - 1] = acc
    assert acc + c[0] == 0, "not divisible by (q - 1)"
    return out


def potential_free_poincare(blocks, theta):
    """#M(F_q) for stable thin representations of the block quiver (a_ij = max([b_i b_j], 0) arrows i -> j, cycles
    allowed) at stability theta (a Poincare polynomial only when the quiver is acyclic; the name is historical): sum over connected support patterns E that are stable (every successor-closed proper
    subset U has theta(U) < 0) of prod_{e in E} (q^{a_e} - 1) / (q - 1)^(k-1).  Returns (coefficients, dimension)."""
    k = len(blocks)
    if k == 1:
        return [1], 0
    pairs = [(i, j, _br(blocks[i], blocks[j])) for i in range(k) for j in range(k)
             if i != j and _br(blocks[i], blocks[j]) > 0]
    dim = sum(int(a) for (_, _, a) in pairs) - (k - 1)
    thU = {U: sum(theta[i] for i in range(k) if U >> i & 1) for U in range(1, (1 << k) - 1)}
    tot = [0]
    for mask in range(1 << len(pairs)):
        E = [pairs[t] for t in range(len(pairs)) if mask >> t & 1]
        if len(E) < k - 1:
            continue
        ok = True
        for U, t in thU.items():
            if t == 0:
                raise ZeroDivisionError("stability on a wall")
            if t < 0:
                continue
            if all((U >> j & 1) for (i, j, _) in E if U >> i & 1):
                ok = False
                break
        if not ok:
            continue
        w = [1]
        for (_, _, a) in E:
            w = _pmul(w, [-1] + [0] * (int(a) - 1) + [1])
        n = max(len(tot), len(w))
        tot = [(tot[i] if i < len(tot) else 0) + (w[i] if i < len(w) else 0) for i in range(n)]
    if not any(tot):
        return [0], dim
    for _ in range(k - 1):
        tot = _pdiv_qm1(tot)
    while len(tot) > 1 and tot[-1] == 0:
        tot.pop()
    return tot, dim


def _sym(cd, t):
    c, dim = cd
    if c == [0]:
        return F(0)
    return sum(F(x) * t ** (2 * i) for i, x in enumerate(c)) / F(t) ** dim


def refined_index(blocks, theta, t):
    """chi_t(Q; theta): the symmetrized point count t^(-dim) P(t^2) of potential_free_poincare (0 if empty).
    At t = 1 it is stable_tree_index (only spanning-tree supports survive)."""
    return _sym(potential_free_poincare(blocks, theta), t)


def refined_corrections(vecs, t):
    """A_t as a function of a frozenset of leg indices: A_t({a}) = 1 and
    A_t(S) = - sum_{sigma |- S, |sigma| >= 2} chi_t(Q_sigma; theta_-^S) prod_C A_t(C)."""
    vecs = [(_num(a), _num(b)) for a, b in vecs]
    cache = {}

    def bvec(B):
        return (sum(vecs[i][0] for i in B), sum(vecs[i][1] for i in B))

    def A(S):
        S = frozenset(S)
        if len(S) == 1:
            return F(1)
        if S in cache:
            return cache[S]
        tot = F(0)
        for p in set_partitions(sorted(S)):
            if len(p) < 2:
                continue
            bl = [bvec(B) for B in p]
            P = (sum(b[0] for b in bl), sum(b[1] for b in bl))
            v = refined_index(bl, [-_br(b, P) for b in bl], t)
            if v == 0:
                continue
            prod = -v
            for B in p:
                prod *= A(B)
            tot += prod
        cache[S] = tot
        return tot

    return A


def refined_flow_function(vecs, S, theta, t, A=None):
    """F_t(S; theta) = sum_{pi |- S} chi_t(Q_pi; theta) prod_B A_t(B).  theta: one value per leg."""
    if A is None:
        A = refined_corrections(vecs, t)
    tot = F(0)
    for p in set_partitions(sorted(S)):
        if len(p) == 1:
            tot += A(frozenset(p[0]))
            continue
        bl = [(sum(vecs[a][0] for a in B), sum(vecs[a][1] for a in B)) for B in p]
        g = refined_index(bl, [sum(theta[a] for a in B) for B in p], t)
        if g == 0:
            continue
        prod = g
        for B in p:
            prod *= A(frozenset(B))
        tot += prod
    return tot


def refined_amplitude(vecs, t):
    """sum_pi Vbar_t(pi) prod_B A_t(B) = F_t(L; theta_+), with Vbar_t / V_t = t^(-dim) #_{t^2} the symmetrized point
    counts of the potential-free thin moduli at theta_+ / theta_- and A_t from the same recursion as A (claim T10: the Block-Goettsche refined
    tropical count, in every configuration).  Exact for rational t."""
    vecs = [(_num(a), _num(b)) for a, b in vecs]
    k = len(vecs)
    P = (sum(v[0] for v in vecs), sum(v[1] for v in vecs))
    return refined_flow_function(vecs, range(k), [_br(v, P) for v in vecs], t)
