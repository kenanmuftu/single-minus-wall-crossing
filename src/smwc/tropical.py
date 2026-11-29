"""Tropical curve counts (Mikhalkin multiplicities) and the Block-Goettsche refinement.

trop_count(lt, n, offsets): rational plane tropical curves with unbounded ends in the directions lt_a
(a = 1..n), the ends a = 1..n-1 lying on the generic parallel lines {x : det(lt_a, x) = offsets[a]},
weighted by prod over trivalent vertices of |det(left flux, right flux)|.  The result should not depend
on the (generic) offsets.  refined_trop_count replaces each vertex weight m by [m]_t = (t^m - t^-m)/(t - 1/t).
"""
from fractions import Fraction as F
from .kinematics import add, det

__all__ = ["binary_trees", "trop_count", "refined_trop_count", "qnum"]


def binary_trees(leaves):
    leaves = tuple(leaves)
    if len(leaves) == 1:
        yield leaves[0]
        return
    first, rest = leaves[0], leaves[1:]
    m = len(rest)
    for mask in range(2 ** m):
        L = (first,) + tuple(rest[i] for i in range(m) if mask >> i & 1)
        R = tuple(rest[i] for i in range(m) if not mask >> i & 1)
        if not R:
            continue
        for tl in binary_trees(L):
            for tr in binary_trees(R):
                yield (tl, tr)


def _leaves(t):
    return [t] if isinstance(t, int) else _leaves(t[0]) + _leaves(t[1])


def _solve(A, b):
    n = len(A); M = [row[:] + [bb] for row, bb in zip(A, b)]
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return None
        M[c], M[p] = M[p], M[c]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c] / M[c][c]
                M[r] = [x - f * y for x, y in zip(M[r], M[c])]
    return [M[i][n] / M[i][i] for i in range(n)]


def qnum(m, t):
    m = int(m)
    return (t ** m - t ** (-m)) / (t - 1 / t)


def _count(d, n, c, weight):
    total = F(0); nreal = 0
    for T in binary_trees(range(1, n)):
        verts = []

        def walk(tt, parent):
            if isinstance(tt, int):
                return
            idx = len(verts); verts.append((tt, parent))
            walk(tt[0], idx); walk(tt[1], idx)

        walk(T, None)
        k = len(verts); nv = 2 * k; rows = []; rhs = []
        flux = lambda tt: add(d[a] for a in _leaves(tt))
        for i, (tt, par) in enumerate(verts):
            for ch in tt:
                if isinstance(ch, int):
                    row = [F(0)] * nv; da = d[ch]
                    row[2 * i] = -da[1]; row[2 * i + 1] = da[0]          # det(d_a, p_i) = c_a
                    rows.append(row); rhs.append(c[ch])
            if par is not None:
                dS = flux(tt); row = [F(0)] * nv
                row[2 * par] += -dS[1]; row[2 * par + 1] += dS[0]
                row[2 * i] -= -dS[1]; row[2 * i + 1] -= dS[0]            # det(dS, p_par - p_i) = 0
                rows.append(row); rhs.append(F(0))
        sol = _solve(rows, rhs)
        if sol is None:
            continue
        ok = True
        for i, (tt, par) in enumerate(verts):
            if par is None:
                continue
            dS = flux(tt)
            dp = (sol[2 * par] - sol[2 * i], sol[2 * par + 1] - sol[2 * i + 1])
            lam = -(dp[0] / dS[0]) if dS[0] != 0 else -(dp[1] / dS[1])  # need p_par - p_i = -lam dS, lam > 0
            if lam <= 0:
                ok = False
                break
        if not ok:
            continue
        mult = F(1)
        for (tt, par) in verts:
            mult *= weight(abs(det(flux(tt[0]), flux(tt[1]))))
        total += mult; nreal += 1
    return total, nreal


def trop_count(lt, n, offsets):
    """Returns (weighted count, number of realized combinatorial types)."""
    return _count(lt, n, offsets, lambda m: m)


def refined_trop_count(lt, n, offsets, t):
    return _count(lt, n, offsets, lambda m: qnum(m, t))[0]
