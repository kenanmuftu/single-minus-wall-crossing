"""The abelian quiver attached to one-incoming kinematics, and its thin moduli space.

Quiver Q: vertices = plus legs 1..k, a_ij = max([l_i l_j], 0) arrows i -> j (needs INTEGER vectors).
Stability theta_i = [l_i, P], P = sum l_a  (so sum theta_i = 0).  King convention used here: a representation
is stable iff theta(U) < 0 for every proper nonzero subrepresentation U.  Dimension vector (1, ..., 1).

Three independent ways to get the invariants of the moduli space M_Q:
  * hn_point_count_numerator / poincare_polynomial : Reineke's Harder-Narasimhan resolution over F_q;
  * pattern_point_count : exact #M_Q(F_q) by support patterns (which pairs carry a nonzero arrow);
  * stable_tree_count   : the q -> 1 limit of the pattern count = weighted count of stable spanning trees.
"""
from itertools import combinations
from math import comb
from .kinematics import br

__all__ = ["arrows", "stability", "hn_point_count_numerator", "poincare_polynomial", "euler_characteristic",
           "pattern_point_count", "stable_tree_count"]


def _int(x):
    if x != int(x):
        raise ValueError("quiver functions need integer kinematics (scale the vectors first)")
    return int(x)


def arrows(vecs):
    k = len(vecs)
    return [[_int(max(br(vecs[i], vecs[j]), 0)) if i != j else 0 for j in range(k)] for i in range(k)]


def stability(vecs):
    P = (sum(v[0] for v in vecs), sum(v[1] for v in vecs))
    return [br(v, P) for v in vecs]


def hn_point_count_numerator(vecs):
    """Return N as a dict {exponent E: coefficient} with #M_Q(F_q) = N(q) / (q-1)^(k-1).
    Reineke's resolution: #R^sst_d/#G_d = sum over ordered decompositions (S_1..S_s), prefix unions with
    theta > 0, of (-1)^(s-1) q^(sum_{r<l} #arrows(S_l -> S_r)) prod_r q^(#arrows inside S_r) / (q-1)^|S_r|."""
    k = len(vecs)
    a = arrows(vecs); th = stability(vecs); full = (1 << k) - 1
    inside_cache = {}

    def inside(S):
        if S not in inside_cache:
            inside_cache[S] = sum(a[i][j] for i in range(k) for j in range(k) if S >> i & 1 and S >> j & 1)
        return inside_cache[S]

    def between(S, T):
        return sum(a[i][j] for i in range(k) if S >> i & 1 for j in range(k) if T >> j & 1)

    def thS(S):
        return sum(th[i] for i in range(k) if S >> i & 1)

    N = {}

    def rec(U, blocks, sign):
        S = full ^ U
        bl = blocks + [S]
        E = sum(inside(B) for B in bl) + sum(between(bl[l], bl[r]) for r in range(len(bl)) for l in range(r + 1, len(bl)))
        N[E] = N.get(E, 0) + sign
        rest = full ^ U
        T = (rest - 1) & rest
        while T:
            if thS(U | T) > 0:
                rec(U | T, blocks + [T], -sign)
            T = (T - 1) & rest

    rec(0, [], 1)
    for mm in range(k - 1):
        assert sum(c * comb(E, mm) for E, c in N.items()) == 0, "numerator not divisible by (q-1)^(k-1)"
    return N


def poincare_polynomial(vecs):
    """Coefficients [c_0, c_1, ...] of P(q) = #M_Q(F_q) (palindromic, positive, P(1) = chi)."""
    k = len(vecs)
    N = hn_point_count_numerator(vecs)
    deg = max(N); c = [0] * (deg + 1)
    for E, v in N.items():
        c[E] += v
    for _ in range(k - 1):                     # synthetic division by (q - 1)
        out = [0] * (len(c) - 1); acc = 0
        for i in range(len(c) - 1, 0, -1):
            acc += c[i]; out[i - 1] = acc
        assert acc + c[0] == 0, "remainder in division by (q-1)"
        c = out
    while c and c[-1] == 0:
        c.pop()
    return c


def euler_characteristic(vecs):
    k = len(vecs)
    N = hn_point_count_numerator(vecs)
    return sum(c * comb(E, k - 1) for E, c in N.items())


def _pairs(vecs):
    k = len(vecs)
    return [(i, j, _int(br(vecs[i], vecs[j]))) for i in range(k) for j in range(k) if i != j and br(vecs[i], vecs[j]) > 0]


def _stable_pattern(E, k, thU):
    for U, t in thU.items():          # every successor-closed proper subset U must have theta(U) < 0
        if t < 0:
            continue
        if all((U >> j & 1) for (i, j, _) in E if U >> i & 1):
            return False
    return True


def pattern_point_count(vecs, q):
    """Exact #M_Q(F_q) by summing over support patterns E: prod_{e in E} (q^{a_e} - 1) / (q-1)^(k-1)."""
    k = len(vecs); pairs = _pairs(vecs); th = stability(vecs)
    thU = {U: sum(th[i] for i in range(k) if U >> i & 1) for U in range(1, (1 << k) - 1)}
    total = 0
    for mask in range(1 << len(pairs)):
        E = [pairs[t] for t in range(len(pairs)) if mask >> t & 1]
        if len(E) < k - 1 or not _stable_pattern(E, k, thU):
            continue
        w = 1
        for (_, _, a) in E:
            w *= (q ** a - 1)
        total += w
    assert total % (q - 1) ** (k - 1) == 0
    return total // (q - 1) ** (k - 1)


def stable_tree_count(vecs):
    """q -> 1 limit of pattern_point_count: sum over stable spanning-tree patterns of prod of arrow counts."""
    k = len(vecs); pairs = _pairs(vecs); th = stability(vecs)
    thU = {U: sum(th[i] for i in range(k) if U >> i & 1) for U in range(1, (1 << k) - 1)}
    tot = 0
    for E in combinations(pairs, k - 1):
        if _stable_pattern(E, k, thU):
            w = 1
            for (_, _, a) in E:
                w *= a
            tot += w
    return tot
