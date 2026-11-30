"""Two-dimensional scattering diagrams whose initial lines point in ANY directions (several incoming gravitons).

ks_all_directions(vecs)
    Multilinear consistent completion of the lines R*l_a through the origin, for plus legs l_a with any signs of
    omega.  Lie algebra [e_u, e_v] = det(u, v) e_{u+v}, as in smwc.ks.  Crossing the ray +l_a counterclockwise acts
    by exp(+t_a e_{l_a}) and the ray -l_a by exp(-t_a e_{l_a}); every subset S with |S| >= 2 gets an outgoing ray
    R_{>=0} m_S carrying exp(c_S t^S e_{m_S}).  Consistency (the counterclockwise path-ordered product is 1) is
    solved degree by degree through the faithful action on functions z^(m_T + w).  Returns c_{all legs}, the
    coefficient on the ray of P; in a half-plane it equals smwc.ks.ks_coefficient.

local_wall_function(vecs, S, offsets, x, refine=None)
    The deformed diagram with lines {theta_a(x) = [l_a x] + c_a = 0}: total Mikhalkin multiplicity of tropical
    curves of class S whose outgoing root ray contains the point x (x must lie on the line theta(S)(x) = 0).
    With refine=t: Block-Goettsche multiplicities [m]_t (claim T10).

half_plane(vecs)
    True iff the vectors lie in an open half-plane.  Otherwise the configuration is "surrounding".

See docs/several-incoming.md.  Exact arithmetic throughout (int / Fraction).
"""
from fractions import Fraction as F
from functools import cmp_to_key
import random

__all__ = ["ks_all_directions", "local_wall_function", "half_plane", "angle_cmp"]


def _det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def _br(a, b):
    return a[1] * b[0] - a[0] * b[1]


def _half(v):
    return 0 if (v[1] > 0 or (v[1] == 0 and v[0] > 0)) else 1


def angle_cmp(a, b):
    """Compare nonzero 2-vectors by counterclockwise angle in [0, 2 pi)."""
    ha, hb = _half(a), _half(b)
    if ha != hb:
        return ha - hb
    c = _det(a, b)
    return -1 if c > 0 else (1 if c < 0 else 0)


def half_plane(vecs):
    """True iff the nonzero vectors lie in an open half-plane (some counterclockwise gap exceeds pi)."""
    vs = sorted(vecs, key=cmp_to_key(angle_cmp))
    k = len(vs)
    if k == 1:
        return True
    for i in range(k):
        a, b = vs[i], vs[(i + 1) % k]
        d = _det(a, b)
        if d < 0 or (d == 0 and a[0] * b[0] + a[1] * b[1] < 0):
            return True
    return False


def _as_int(x):
    if x != int(x):
        raise ValueError("ks_all_directions needs integer vectors (scale the kinematics first)")
    return int(x)


def ks_all_directions(vecs, w=None, return_all=False):
    k = len(vecs)
    vecs = [(_as_int(a), _as_int(b)) for a, b in vecs]
    full = (1 << k) - 1
    m = [(0, 0)] * (full + 1)
    for S in range(1, full + 1):
        i = (S & -S).bit_length() - 1
        p = m[S & (S - 1)]
        m[S] = (p[0] + vecs[i][0], p[1] + vecs[i][1])
    if w is None:
        rng = random.Random(12345)
        while True:
            w = (rng.randint(-10 ** 9, 10 ** 9), rng.randint(-10 ** 9, 10 ** 9))
            if all(_det(m[S], w) != 0 for S in range(1, full + 1)):
                break
    walls = []                                      # (direction, subset mask, fixed sign or None = unknown ray)
    for i, d in enumerate(vecs):
        walls.append((d, 1 << i, 1))
        walls.append(((-d[0], -d[1]), 1 << i, -1))
    for S in range(1, full + 1):
        if S & (S - 1):
            walls.append((m[S], S, None))
    walls.sort(key=cmp_to_key(lambda a, b: angle_cmp(a[0], b[0])))
    for a, b in zip(walls, walls[1:]):
        if angle_cmp(a[0], b[0]) == 0:
            raise ZeroDivisionError("non-generic kinematics: two walls in the same direction")
    c = {}
    pc = [bin(S).count("1") for S in range(full + 1)]
    mw = [(m[S][0] + w[0], m[S][1] + w[1]) for S in range(full + 1)]

    def run():
        Fv = [0] * (full + 1); Fv[0] = 1                # coefficients of t^T z^(m_T + w)
        for (_, g, sg) in walls:                        # counterclockwise; the later wall acts later
            coef = sg if sg is not None else c.get(g, 0)
            if not coef:
                continue
            mg = m[g]; rest = full ^ g; T = rest
            while True:                                 # every T disjoint from g, including 0
                if Fv[T]:
                    Fv[T | g] += coef * Fv[T] * _det(mg, mw[T])
                if T == 0:
                    break
                T = (T - 1) & rest
        return Fv

    for s in range(2, k + 1):
        Fv = run()
        for S in range(1, full + 1):
            if pc[S] == s:
                num, den = -Fv[S], _det(m[S], w)
                if num % den:
                    raise ArithmeticError("non-integer ray coefficient")
                c[S] = num // den
    Fv = run()
    assert Fv[0] == 1 and not any(Fv[1:]), "inconsistent diagram"
    if return_all:
        return c
    return c[full] if k >= 2 else 1


def _binary_trees(leaves):
    leaves = tuple(leaves)
    if len(leaves) == 1:
        yield leaves[0]
        return
    first, rest = leaves[0], leaves[1:]
    r = len(rest)
    for mask in range(2 ** r):
        L = (first,) + tuple(rest[i] for i in range(r) if mask >> i & 1)
        R = tuple(rest[i] for i in range(r) if not mask >> i & 1)
        if not R:
            continue
        for tl in _binary_trees(L):
            for tr in _binary_trees(R):
                yield (tl, tr)


def _leaves(t):
    return [t] if isinstance(t, int) else _leaves(t[0]) + _leaves(t[1])


def _solve(A, b):
    n = len(A)
    M = [[F(x) for x in row] + [F(bb)] for row, bb in zip(A, b)]
    for col in range(n):
        p = next((r for r in range(col, n) if M[r][col] != 0), None)
        if p is None:
            return None
        M[col], M[p] = M[p], M[col]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col] / M[col][col]
                M[r] = [x - f * y for x, y in zip(M[r], M[col])]
    return [M[i][n] / M[i][i] for i in range(n)]


def local_wall_function(vecs, S, offsets, x, refine=None):
    """vecs: list of 2-vectors (legs 0..k-1); S: iterable of leg indices; offsets: c_a for every leg in S; x: a point
    with sum_{a in S} ([l_a x] + c_a) = 0.  Returns Omega(S; x).  With refine=t: Block-Goettsche weights [m]_t
    instead of m (the refined local wall function Omega_t(S; x))."""
    S = sorted(S)
    lt = {a: (F(vecs[a][0]), F(vecs[a][1])) for a in S}
    c = {a: F(offsets[a]) for a in S}
    x = (F(x[0]), F(x[1]))
    mS = (sum(lt[a][0] for a in S), sum(lt[a][1] for a in S))
    if sum(_br(lt[a], x) + c[a] for a in S) != 0:
        raise ValueError("x is not on the line of class S")
    if len(S) == 1:
        return 1

    def charge(t):
        ls = _leaves(t)
        return (sum(lt[a][0] for a in ls), sum(lt[a][1] for a in ls))

    tot = 0
    for T in _binary_trees(S):
        verts = []

        def walk(t, parent):
            if isinstance(t, int):
                return
            idx = len(verts); verts.append((t, parent)); walk(t[0], idx); walk(t[1], idx)

        walk(T, None)
        nv = len(verts); rows = []; rhs = []
        for i, (t, par) in enumerate(verts):
            for ch in t:
                if isinstance(ch, int):                 # [l_a, p_i] + c_a = 0
                    la = lt[ch]; row = [0] * (2 * nv)
                    row[2 * i] = la[1]; row[2 * i + 1] = -la[0]
                    rows.append(row); rhs.append(-c[ch])
            if par is not None:                         # [m_i, p_par - p_i] = 0
                mi = charge(t); row = [0] * (2 * nv)
                row[2 * par] += mi[1]; row[2 * par + 1] -= mi[0]
                row[2 * i] -= mi[1]; row[2 * i + 1] += mi[0]
                rows.append(row); rhs.append(0)
        sol = _solve(rows, rhs)
        if sol is None:
            continue
        P = [(sol[2 * i], sol[2 * i + 1]) for i in range(nv)]
        ok = True
        for i, (t, par) in enumerate(verts):            # internal edges point along their charge
            if par is None:
                continue
            mi = charge(t)
            d = (P[par][0] - P[i][0], P[par][1] - P[i][1])
            s = d[0] / mi[0] if mi[0] != 0 else d[1] / mi[1]
            if s <= 0:
                ok = False
                break
        if not ok:
            continue
        d = (x[0] - P[0][0], x[1] - P[0][1])            # verts[0] is the root
        s = d[0] / mS[0] if mS[0] != 0 else d[1] / mS[1]
        if s < 0:
            continue
        mult = 1
        for (tt, _) in verts:
            m = abs(_br(charge(tt[0]), charge(tt[1])))
            mult *= m if refine is None else (F(refine) ** m - F(refine) ** (-m)) / (F(refine) - 1 / F(refine))
        tot += mult
    return tot
