"""Kontsevich-Soibelman / tropical-vertex coefficient (multilinear, classical limit).

Lie algebra [e_a, e_b] = det(a, b) e_{a+b} (Poisson torus / Lw_{1+infinity}).  For plus legs l_1..l_k with
positive first components, factorize
    prod_{a, increasing slope} exp(t_a e_{l_a})  =  prod_{S, decreasing slope} exp(c_S t^S e_{l_S})
and return c_{full set}, the coefficient of t_1...t_k on the ray of P = sum l_a.  Computed exactly through
the faithful action on functions sum_S f_S t^S exp((l_S + w).x) truncated to multilinear terms.
"""
from fractions import Fraction as F
from .kinematics import det

__all__ = ["ks_coefficient"]


def ks_coefficient(vecs):
    k = len(vecs)
    if any(v[0] <= 0 for v in vecs):
        raise ValueError("ks_coefficient needs positive first components (one-incoming kinematics)")
    full = (1 << k) - 1
    m = {S: (sum(vecs[i][0] for i in range(k) if S >> i & 1), sum(vecs[i][1] for i in range(k) if S >> i & 1))
         for S in range(1, full + 1)}
    w = (F(123457, 997), F(-77713, 1009))      # generic test vector; the result does not depend on it

    def act(g, coef, Fd):
        out = dict(Fd)
        for T, f in Fd.items():
            if T & g:
                continue
            v = (m[T][0] + w[0], m[T][1] + w[1]) if T else w
            d = det(m[g], v)
            if d:
                out[T | g] = out.get(T | g, 0) + coef * f * d
        return out

    slope = lambda v: F(v[1]) / F(v[0])
    Fl = {0: F(1)}
    for i in reversed(sorted(range(k), key=lambda i: slope(vecs[i]))):   # rightmost factor acts first
        Fl = act(1 << i, F(1), Fl)
    subs = sorted(range(1, full + 1), key=lambda S: -slope(m[S]))
    c = {S: F(0) for S in subs}
    for s in range(1, k + 1):
        Fr = {0: F(1)}
        for S in reversed(subs):
            if c[S]:
                Fr = act(S, c[S], Fr)
        for S in subs:
            if bin(S).count('1') == s:
                c[S] = (Fl.get(S, 0) - Fr.get(S, 0)) / det(m[S], w)
    assert all(c[1 << i] == 1 for i in range(k))
    return c[full]
