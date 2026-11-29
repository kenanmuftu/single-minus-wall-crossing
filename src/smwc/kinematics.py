"""Half-collinear kinematics: brackets, genericity, sampling, chamber labels.

Conventions (GLSSW, arXiv:2603.04330):
  * every leg a carries a 2-vector lt_a = (w_a, w_a * zt_a)  ("lambda-tilde");
  * bracket  [a b] = a_1 b_0 - a_0 b_1 = w_a w_b (zt_a - zt_b);   det(a, b) = a_0 b_1 - a_1 b_0 = -[a b];
  * momentum conservation: sum over all n legs of lt_a = 0.
One-incoming ("decay") kinematics: the n-1 plus-helicity legs have w > 0 and the
minus-helicity leg n carries lt_n = -P with P = sum_{a<n} lt_a.

All functions use exact arithmetic (int / fractions.Fraction).  Never use floats for identity checks.
"""
from fractions import Fraction as F
from itertools import combinations
from math import gcd

__all__ = ["br", "det", "add", "subset_sums", "generic", "momenta", "chamber_label",
           "in_decay_chamber", "sample_one_incoming", "sample_general", "sample_surrounding"]


def br(a, b):
    """GLSSW bracket [a b] = a_1 b_0 - a_0 b_1."""
    return a[1] * b[0] - a[0] * b[1]


def det(a, b):
    """det(a, b) = a_0 b_1 - a_1 b_0 = -[a b]."""
    return a[0] * b[1] - a[1] * b[0]


def add(vs):
    vs = list(vs)
    return (sum(v[0] for v in vs), sum(v[1] for v in vs))


def subset_sums(vecs):
    """Dict bitmask S -> sum of vecs[i] for i in S (S nonempty)."""
    k = len(vecs)
    return {S: add(vecs[i] for i in range(k) if S >> i & 1) for S in range(1, 1 << k)}


def generic(vecs):
    """True if no two distinct nonempty subset sums are parallel (all brackets nonzero).
    This keeps every test point off every wall of every formula used here."""
    sums = list(subset_sums(vecs).values())
    return all(br(a, b) != 0 for a, b in combinations(sums, 2))


def momenta(vecs):
    """Plus legs 1..n-1 from vecs, minus leg n = -(sum).  Returns (lt dict, n)."""
    n = len(vecs) + 1
    lt = {a + 1: (F(v[0]), F(v[1])) for a, v in enumerate(vecs)}
    s = add(lt.values())
    lt[n] = (-s[0], -s[1])
    return lt, n


def chamber_label(vecs):
    """One-incoming kinematics: j = number of plus legs whose slope is below the slope of P.
    j = n-2 is GLMS's decay chamber R_{n,n-1}; j = 1 is its parity mirror; 2 <= j <= n-3 are interior."""
    P = add(vecs)
    tot = F(P[1]) / F(P[0])
    return sum(F(v[1]) / F(v[0]) < tot for v in vecs)


def in_decay_chamber(vecs):
    return chamber_label(vecs) == len(vecs) - 1


def sample_one_incoming(k, rng, lo=1, hi=13, coprime=True):
    """k plus legs (N, m) with lo <= N <= hi, |m| <= hi, gcd(N, m) = 1 (optional), generic."""
    while True:
        v = []
        while len(v) < k:
            N, m = rng.randint(lo, hi), rng.randint(-hi, hi)
            if not coprime or gcd(N, abs(m)) == 1:
                v.append((N, m))
        if generic(v):
            return v


def sample_general(k, rng, hi=9):
    """k plus legs with mixed signs of N (at least one incoming plus leg), total N > 0, generic."""
    while True:
        v = [(rng.choice([-1, 1]) * rng.randint(1, hi), rng.randint(-hi, hi)) for _ in range(k)]
        if all(x[0] > 0 for x in v) or sum(x[0] for x in v) <= 0:
            continue
        if generic(v):
            return v


def sample_surrounding(k, rng, hi=9):
    """k >= 3 plus legs that do NOT lie in any open half-plane (0 inside their convex hull), total N > 0, generic.
    These are the genuinely several-incoming configurations; half-plane ones are one-incoming up to SL2(R)."""
    from .scattering import half_plane
    if k < 3:
        raise ValueError("a surrounding configuration needs at least 3 plus legs")
    while True:
        v = sample_general(k, rng, hi)
        if not half_plane(v):
            return v
