"""GLSSW's Lw_{1+infinity} Ward identity (arXiv:2603.04330, eq. 22) in all kinematics (docs/lw-infinity.md).

For plus legs vecs (any signs of omega) and a plus leg s, the Ward terms are, for i over the other plus legs and the
minus leg n (lt_n = -P):   ( [s i],  configuration without s and with lt_i -> lt_i + lt_s )   (no shift for i = n).
  ward_halves(vecs, s)  -> (sum over [s i] > 0 of |[s i]| M(shifted),  same over [s i] < 0)
Claim T11: if scaling lt_s to 0 crosses no wall (soft_adjacent), each half equals M; GLSSW's eq. 22 is their average.
  soft_adjacent(vecs, s): no bracket of disjoint subset sums changes sign as lt_s is scaled from 1 to 0+.
  soft_reachable(vecs, s): along that straight path, M is ONE polynomial on all of (0, 1] (GLSSW's bootstrap can reach
      the point along that path).
Exact integer / Fraction arithmetic.  M defaults to smwc.scattering.ks_all_directions (= B11 by claim T7).
"""
from fractions import Fraction as F
from .kinematics import br
from .scattering import ks_all_directions

__all__ = ["ward_terms", "ward_halves", "soft_adjacent", "soft_reachable"]


def _M(v):
    return ks_all_directions(v) if len(v) >= 2 else 1


def ward_terms(vecs, s):
    vecs = [tuple(x) for x in vecs]
    ls = vecs[s]
    rest = [x for i, x in enumerate(vecs) if i != s]
    P = (sum(x[0] for x in vecs), sum(x[1] for x in vecs))
    out = []
    for j, li in enumerate(rest):
        sh = list(rest)
        sh[j] = (li[0] + ls[0], li[1] + ls[1])
        out.append((br(ls, li), sh))
    out.append((br(ls, (-P[0], -P[1])), rest))
    return out


def ward_halves(vecs, s, amplitude=_M):
    pos = neg = 0
    for b, conf in ward_terms(vecs, s):
        if b == 0:
            raise ZeroDivisionError("non-generic: [s i] = 0")
        val = abs(b) * amplitude(conf)
        if b > 0:
            pos += val
        else:
            neg += val
    return pos, neg


def _sums(vs):
    m = len(vs)
    return [(sum(vs[i][0] for i in range(m) if S >> i & 1), sum(vs[i][1] for i in range(m) if S >> i & 1))
            for S in range(1 << m)]


def soft_adjacent(vecs, s):
    hard = [x for i, x in enumerate(vecs) if i != s]
    ls = vecs[s]
    sums = _sums(hard)
    full = len(sums)
    for S in range(1, full):
        a = sums[S]
        a1 = (a[0] + ls[0], a[1] + ls[1])
        for T in range(1, full):
            if S & T:
                continue
            b0, b1 = br(a, sums[T]), br(a1, sums[T])
            if b0 == 0 or b1 == 0 or (b0 > 0) != (b1 > 0):
                return False
    return True


def _M_scaled(vecs, s, t):
    t = F(t)
    q = t.denominator
    w = [(x[0] * q, x[1] * q) for x in vecs]
    w[s] = (vecs[s][0] * t.numerator, vecs[s][1] * t.numerator)
    return F(ks_all_directions(w), q ** (2 * (len(vecs) - 1)))     # M is homogeneous of degree 2(n-2)


def _interp(xs, ys):
    n = len(xs)
    coeffs = [F(0)] * n
    for i in range(n):
        basis = [F(1)]
        den = F(1)
        for j in range(n):
            if j == i:
                continue
            basis = [F(0)] + basis
            for k in range(len(basis) - 1):
                basis[k] -= xs[j] * basis[k + 1]
            den *= (xs[i] - xs[j])
        for k in range(n):
            coeffs[k] += ys[i] * basis[k] / den
    return coeffs


def soft_reachable(vecs, s):
    """True iff M(vecs with leg s scaled by t) is ONE polynomial in t on the whole path (0, 1]: on every interval between
    consecutive walls it agrees with the polynomial of the interval next to t = 1 at deg + 1 points (deg <= n - 2)."""
    hard = [x for i, x in enumerate(vecs) if i != s]
    ls = vecs[s]
    sums = _sums(hard)
    walls = set()
    for S in range(1, len(sums)):
        for T in range(1, len(sums)):
            if S & T:
                continue
            d = br(ls, sums[T])
            if d:
                t = F(-br(sums[S], sums[T]), d)
                if 0 < t < 1:
                    walls.add(t)
    pts = [F(0)] + sorted(walls) + [F(1)]
    deg = len(vecs) - 1

    def nodes(lo, hi):
        return [lo + (hi - lo) * F(j + 1, deg + 2) for j in range(deg + 1)]

    xs = nodes(pts[-2], pts[-1])
    top = _interp(xs, [_M_scaled(vecs, s, x) for x in xs])

    def ev(c, x):
        return sum(ci * x ** i for i, ci in enumerate(c))

    for lo, hi in zip(pts[:-2], pts[1:-1]):          # every other interval, from t = 0 upwards
        for x in nodes(lo, hi):
            if _M_scaled(vecs, s, x) != ev(top, x):
                return False
    return True
