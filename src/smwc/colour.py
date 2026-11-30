"""Colour-dressed single-minus gluon amplitudes and the free (current-algebra) scattering diagram.

gluon_general(order, lt)
    Colour-ordered stripped single-minus gluon amplitude A(order..., minus) in ANY half-collinear kinematics
    (GLSSW gluon paper, arXiv:2602.12176, eqs. 19-22 and B11, with the minus leg LAST).  order: tuple of the plus
    legs; lt: dict leg -> 2-vector.  In one-incoming kinematics it agrees with smwc.gluon.gluon_amplitude.

free_ks(vecs)
    Consistent completion of the lines R*l_a (a = 0..k-1) in the current algebra Lie(T_0..T_{k-1}) (x) C[R^2],
    [x e_u, y e_v] = [x, y] e_{u+v}.  Crossing the ray +l_a counterclockwise acts by exp(+T_a), the ray -l_a by
    exp(-T_a); each S with |S| >= 2 gets an outgoing ray R>=0 m_S carrying exp(C_S); the counterclockwise product
    (later crossings on the left) is 1.  Returns C_full as a dict word -> coefficient (words are tuples of 0-based
    letters; C_full is a multilinear Lie polynomial written in the tensor algebra).
    Claim T13:  C_full[w] = A(reverse(w), minus) for every word w.

ordered_trop(vecs, offsets, S, x)
    The deformed free diagram (lines theta_a(x) = [l_a x] + c_a = 0): total element of the class-S rays through
    x on l_S.  At a vertex the two incoming elements X (charge m), Y (charge m') with m' counterclockwise of m give
    [X, Y].  Far along +m_S this is C_S ("ordered tropical count": each tropical curve contributes +-1 per
    compatible colour order).

gluon_flow(S, vecs, theta)
    Word-by-word flow function F_w(S; theta) = sum over interval partitions pi of w of chi_theta(pi) prod Abar(B),
    with chi_theta the signed stable-path count.  Claim: ordered_trop(S, x) = reverse(F(S; theta(x))).

dc_image(C, vecs, weight)
    Image of a multilinear Lie element under T_a -> e_{l_a}, [e_u, e_v] = weight(det(u, v)) e_{u+v} (left-normed comb
    basis with first letter 0).  weight = identity gives the graviton amplitude M_n (claim T14, the DDM double copy);
    weight = qnum(., t) gives the refined amplitude (claim T15).

See docs/gluons.md.  Exact arithmetic throughout (int / Fraction).
"""
from fractions import Fraction as F
from functools import lru_cache, cmp_to_key
from itertools import permutations

from .kinematics import br, det
from .scattering import angle_cmp

__all__ = ["gluon_vertex", "gluon_general", "free_ks", "ordered_trop", "gluon_flow", "dc_image", "lie_bracket",
           "reverse_word"]


def _sg(x):
    if x == 0:
        raise ZeroDivisionError("non-generic kinematics")
    return 1 if x > 0 else -1


def _sum(vs):
    a = 0; b = 0
    for v in vs:
        a += v[0]; b += v[1]
    return (a, b)


def _compositions(L):
    """Interval partitions of range(L) as lists of half-open intervals (a, b)."""
    for mask in range(1 << (L - 1)):
        parts = []; start = 0
        for t in range(L - 1):
            if mask >> t & 1:
                parts.append((start, t + 1)); start = t + 1
        parts.append((start, L))
        yield parts


def gluon_vertex(blocks, advanced):
    """GLSSW gluon vertex (their eq. 20) on ORDERED blocks b_1..b_m:
    prod_k sg[b_k b_k+1] Theta(-/+ [b_1+..+b_k, b_k+1+..+b_m] / [b_k b_k+1]);  1 for a single block."""
    m = len(blocks)
    if m == 1:
        return 1
    val = 1
    for k in range(m - 1):
        b = br(blocks[k], blocks[k + 1])
        x = br(_sum(blocks[:k + 1]), _sum(blocks[k + 1:]))
        if b == 0 or x == 0:
            raise ZeroDivisionError("non-generic kinematics (on a wall)")
        if ((x > 0) == (b > 0)) != advanced:
            return 0
        val *= _sg(b)
    return val


def _preamplitude(vec):
    """Abar on sub-words (i, j) of the ordered vector list vec (GLSSW gluon eqs. 18-19)."""
    @lru_cache(maxsize=None)
    def bsum(a, b):
        return _sum(vec[a:b])

    @lru_cache(maxsize=None)
    def Abar(i, j):
        L = j - i
        if L == 1:
            return 1
        if L == 2:
            return 0
        tot = 0
        for parts in _compositions(L):
            if len(parts) < 2:
                continue
            v = gluon_vertex([bsum(i + a, i + b) for a, b in parts], False)
            if v == 0:
                continue
            for a, b in parts:
                v *= Abar(i + a, i + b)
                if v == 0:
                    break
            tot += v
        return -tot
    return Abar, bsum


def gluon_general(order, lt):
    """A(order..., minus): colour-ordered stripped single-minus gluon amplitude, minus leg last, any kinematics."""
    vec = [lt[a] for a in order]
    Abar, bsum = _preamplitude(vec)
    tot = 0
    for parts in _compositions(len(vec)):
        if len(parts) < 2:
            continue
        blocks = [bsum(a, b) for a, b in parts]
        pt = gluon_vertex(blocks, False) - gluon_vertex(blocks, True)
        if pt == 0:
            continue
        for a, b in parts:
            pt *= Abar(a, b)
            if pt == 0:
                break
        tot += pt
    return -tot


def lie_bracket(X, Y):
    """[X, Y] = XY - YX for dicts word -> coefficient (words with distinct letters)."""
    out = {}
    for u, cu in X.items():
        for v, cv in Y.items():
            out[u + v] = out.get(u + v, 0) + cu * cv
            out[v + u] = out.get(v + u, 0) - cu * cv
    return {w: c for w, c in out.items() if c}


def reverse_word(X):
    return {tuple(reversed(w)): c for w, c in X.items()}


def free_ks(vecs, return_all=False):
    """Consistent completion in the current algebra (see module docstring).  Returns C_full (dict word -> coef);
    with return_all=True, the dict S (bitmask) -> C_S."""
    k = len(vecs)
    full = (1 << k) - 1
    pc = [bin(S).count('1') for S in range(full + 1)]
    m = {S: _sum([vecs[i] for i in range(k) if S >> i & 1]) for S in range(1, full + 1)}
    rays = []
    for a in range(k):
        rays.append((vecs[a], 1 << a, {(a,): 1}))
        rays.append(((-vecs[a][0], -vecs[a][1]), 1 << a, {(a,): -1}))
    C = {}
    for S in range(1, full + 1):
        if pc[S] >= 2:
            C[S] = {}
            rays.append((m[S], S, C[S]))
    rays.sort(key=cmp_to_key(lambda r, s: angle_cmp(r[0], s[0])))
    for d in range(2, k + 1):
        P = {0: {(): 1}}                       # elements grouped by letter set (bitmask)
        for _, Sr, x in rays:                  # counterclockwise; later crossings multiply on the left
            if not x or pc[Sr] > d:
                continue
            add = {}
            for M, words in P.items():
                if M & Sr or pc[M] + pc[Sr] > d:
                    continue
                tgt = add.setdefault(M | Sr, {})
                for u, cu in x.items():
                    for w, cw in words.items():
                        tgt[u + w] = tgt.get(u + w, 0) + cu * cw
            for M2, words in add.items():
                dst = P.setdefault(M2, {})
                for w, v in words.items():
                    nv = dst.get(w, 0) + v
                    if nv:
                        dst[w] = nv
                    else:
                        dst.pop(w, None)
        for S, words in P.items():
            if pc[S] == d:
                C[S].update({w: -v for w, v in words.items() if v})
    return C if return_all else C[full]


def ordered_trop(vecs, offsets, S, x):
    """Element of the class-S rays through x (x on l_S) in the deformed free diagram; see module docstring.
    offsets: list of exact numbers c_a.  Raises ZeroDivisionError at non-generic points."""
    k = len(vecs)
    m = {}; c = {}
    for T in range(1, 1 << k):
        m[T] = _sum([vecs[i] for i in range(k) if T >> i & 1]); c[T] = sum(offsets[i] for i in range(k) if T >> i & 1)

    def meet(A, B):                            # [m_A x] + c_A = 0 = [m_B x] + c_B, with [a x] = a1 x0 - a0 x1
        a, b = m[A], m[B]
        dt = a[0] * b[1] - a[1] * b[0]
        if dt == 0:
            raise ZeroDivisionError("parallel classes")
        return (F(b[0] * c[A] - a[0] * c[B], dt), F(b[1] * c[A] - a[1] * c[B], dt))

    memo = {}

    def omega(T, y):
        if T & (T - 1) == 0:
            return {(T.bit_length() - 1,): 1}
        key = (T, y)
        if key in memo:
            return memo[key]
        tot = {}
        sub = (T - 1) & T
        while sub:
            B1, B2 = sub, T ^ sub
            if B1 < B2:
                ys = meet(B1, B2)
                dot = (y[0] - ys[0]) * m[T][0] + (y[1] - ys[1]) * m[T][1]
                if dot == 0:
                    raise ZeroDivisionError("point at a vertex")
                if dot > 0:
                    o1 = omega(B1, ys); o2 = omega(B2, ys)
                    if o1 and o2:
                        # [X, Y] with the charge of Y counterclockwise of the charge of X
                        bb = lie_bracket(o1, o2) if det(m[B1], m[B2]) > 0 else lie_bracket(o2, o1)
                        for w, v in bb.items():
                            tot[w] = tot.get(w, 0) + v
            sub = (sub - 1) & T
        tot = {w: v for w, v in tot.items() if v}
        memo[key] = tot
        return tot

    return omega(S, x)


def gluon_flow(S_legs, vecs, theta):
    """Dict word -> F_w(S; theta) for words w = orderings of S_legs (0-based legs); theta: dict leg -> number with
    sum over S equal to 0.  chi_theta(pi) = prod over consecutive blocks of sg[b b'] * [the side the arrow points
    into has theta < 0] (arrow b -> b' if [b b'] > 0, i.e. into the suffix)."""
    out = {}
    for w in permutations(S_legs):
        vec = [vecs[a] for a in w]
        Abar, bsum = _preamplitude(vec)
        tot = 0
        for parts in _compositions(len(w)):
            ths = [sum(theta[w[i]] for i in range(a, b)) for a, b in parts]
            val = 1
            for j in range(len(parts) - 1):
                bb = br(bsum(*parts[j]), bsum(*parts[j + 1]))
                side = sum(ths[j + 1:]) if bb > 0 else sum(ths[:j + 1])
                if side == 0 or bb == 0:
                    raise ZeroDivisionError("theta on a wall")
                if side > 0:
                    val = 0
                    break
                val *= _sg(bb)
            if val == 0:
                continue
            for a, b in parts:
                val *= Abar(a, b)
                if val == 0:
                    break
            tot += val
        if tot:
            out[w] = tot
    return out


def dc_image(C, vecs, weight=lambda d: d):
    """Image of the multilinear Lie element C (letters 0..k-1) under T_a -> e_{l_a}, [e_u, e_v] = weight(det(u, v))
    e_{u+v}: sum over words starting with 0 of C[w] * prod_j weight(det(l_0 + ... + l_{w_j-1}, l_{w_j}))."""
    tot = 0
    for w, cw in C.items():
        if w[0] != 0:
            continue
        P = vecs[0]; val = cw
        for a in w[1:]:
            val *= weight(det(P, vecs[a]))
            P = (P[0] + vecs[a][0], P[1] + vecs[a][1])
        tot += val
    return tot
