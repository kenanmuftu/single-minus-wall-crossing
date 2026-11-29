"""Closed forms in GLMS's decay chamber R_{n,n-1} (arXiv:2608.25239, eq. 5.12), plus the refined product.

With legs labelled by increasing slope, m_a = sum_{b>a} <Gamma_a, Gamma_b> = sum_{b>a} det(l_a, l_b) > 0 and
    I_n = prod_{a=1}^{n-2} m_a          (their index = the amplitude, mu = 1)
    P(q) = prod_{a=1}^{n-2} [m_a]_q    (refined: Poincare polynomial of the quiver moduli space).
"""
from fractions import Fraction as F
from .kinematics import det

__all__ = ["decay_multiplicities", "glms_index", "decay_poincare_polynomial"]


def decay_multiplicities(vecs):
    o = sorted(range(len(vecs)), key=lambda i: F(vecs[i][1]) / F(vecs[i][0]))
    return [sum(det(vecs[o[a]], vecs[o[b]]) for b in range(a + 1, len(o))) for a in range(len(o) - 1)]


def glms_index(vecs):
    p = 1
    for m in decay_multiplicities(vecs):
        p *= m
    return p


def decay_poincare_polynomial(vecs):
    out = [1]
    for m in decay_multiplicities(vecs):
        m = int(m); new = [0] * (len(out) + m - 1)
        for i, x in enumerate(out):
            for j in range(m):
                new[i + j] += x
        out = new
    return out
