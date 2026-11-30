"""Exact plane geometry for D3-brane / string-web problems (independent implementation).

Conventions (from the task statement):
  det(u, v) = u0 v1 - u1 v0 ;  bracket [uv] = -det(u, v)
  complex numbers c = c0 + i c1, p = p0 + i p1
  Z_gamma = - sum_b conj(c_b) p_b
All arithmetic is exact (int / Fraction).
"""
from fractions import Fraction as Fr
from math import gcd
from itertools import combinations


def det(u, v):
    return u[0] * v[1] - u[1] * v[0]


def dot(u, v):
    return u[0] * v[0] + u[1] * v[1]


def add(u, v):
    return (u[0] + v[0], u[1] + v[1])


def sub(u, v):
    return (u[0] - v[0], u[1] - v[1])


def scal(a, u):
    return (a * u[0], a * u[1])


def neg(u):
    return (-u[0], -u[1])


def vsum(vs):
    x, y = 0, 0
    for v in vs:
        x += v[0]
        y += v[1]
    return (x, y)


def cmul(z, w):
    """complex product of pairs"""
    return (z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0])


def conj(z):
    return (z[0], -z[1])


def is_primitive(u):
    return gcd(abs(int(u[0])), abs(int(u[1]))) == 1


def is_primitive_lattice(gamma):
    """gamma: dict brane -> integer 2-vector.  Primitive in the direct sum iff gcd of all entries is 1."""
    g = 0
    for c in gamma.values():
        g = gcd(g, abs(int(c[0])))
        g = gcd(g, abs(int(c[1])))
    return g == 1


def Zc(gamma, pos):
    """central charge of charge assignment gamma (dict brane -> charge) at positions pos (dict brane -> point)."""
    re, im = Fr(0), Fr(0)
    for b, c in gamma.items():
        if c[0] == 0 and c[1] == 0:
            continue
        w = cmul(conj(c), pos[b])
        re -= w[0]
        im -= w[1]
    return (re, im)


def pairing(g1, g2):
    """<g1, g2> = sum over branes det(g1_b, g2_b)"""
    tot = 0
    for b in set(g1) | set(g2):
        u = g1.get(b, (0, 0))
        v = g2.get(b, (0, 0))
        tot += det(u, v)
    return tot


def qint(m, t):
    """symmetric quantum integer [m]_t = (t^m - t^-m)/(t - 1/t), m integer"""
    t = Fr(t)
    return (t ** m - t ** (-m)) / (t - 1 / t)


# ---------- lines of moments -------------------------------------------------------------

class Lines:
    """Plus legs a (keys of l) with charges l[a] and moments mu[a] = det(l_a, p_a).
    For W subset of legs: m_W = sum l_a, mu_W = sum mu_a, line ell_W = {y : det(m_W, y) = mu_W}."""

    def __init__(self, l, mu):
        self.l = dict(l)
        self.mu = dict(mu)
        self.legs = sorted(self.l)

    def m(self, W):
        return vsum(self.l[a] for a in W)

    def M(self, W):
        return sum((self.mu[a] for a in W), Fr(0))

    def cross(self, V, W):
        """intersection point of ell_V and ell_W"""
        mV, mW = self.m(V), self.m(W)
        d = Fr(det(mV, mW))
        if d == 0:
            raise ZeroDivisionError("parallel lines")
        muV, muW = self.M(V), self.M(W)
        return ((muV * mW[0] - muW * mV[0]) / d, (muV * mW[1] - muW * mV[1]) / d)

    def on_line(self, W, y):
        return det(self.m(W), y) == self.M(W)

    def base_point(self, W):
        """a point of ell_W"""
        m = self.m(W)
        n2 = dot(m, m)
        u = (Fr(-m[1], n2), Fr(m[0], n2))   # det(m, u) = 1
        return scal(self.M(W), u)


def subsets(items, nonempty=True, proper=False):
    items = list(items)
    k = len(items)
    for r in range(1 if nonempty else 0, k + (0 if proper else 1)):
        for c in combinations(items, r):
            yield frozenset(c)


def star_like_plus(lines, pos, S):
    """every crossing of ell_a (a in S) with ell_W (W subset of S minus a, nonempty) lies strictly in front of
    p_a along l_a.  Returns True/False; raises on degenerate coincidences."""
    for a in S:
        la = lines.l[a]
        for W in subsets([b for b in S if b != a]):
            y = lines.cross(frozenset([a]), W)
            s = dot(sub(y, pos[a]), la)
            if s == 0:
                raise ZeroDivisionError("brane on a crossing")
            if s < 0:
                return False
    return True


def minus_downstream(lines, x, S):
    """the absorbing brane at x (on ell_S) is downstream (along +m_S) of every crossing of ell_S with ell_W"""
    mS = lines.m(S)
    for W in subsets(S, proper=True):
        y = lines.cross(S, W)
        s = dot(sub(x, y), mS)
        if s == 0:
            raise ZeroDivisionError("absorbing brane on a crossing")
        if s < 0:
            return False
    return True


def crossing_params(lines, S, x0):
    """parameters s of the crossings ell_S cap ell_W, written as x0 + s m_S (distinct values, sorted)"""
    mS = lines.m(S)
    n2 = dot(mS, mS)
    out = set()
    for W in subsets(S, proper=True):
        y = lines.cross(S, W)
        out.add(dot(sub(y, x0), mS) / n2)
    return sorted(out)
