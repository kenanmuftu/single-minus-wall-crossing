"""Kinematics (repo samplers, filtered to primitive l_a) and star-like brane configurations."""
from fractions import Fraction as Fr
from geom import (det, dot, sub, add, scal, vsum, is_primitive, Lines, subsets, star_like_plus, minus_downstream)
from smwc.kinematics import sample_one_incoming, sample_general, sample_surrounding, generic


def sample_kin(region, k, rng):
    while True:
        if region == "one":
            v = sample_one_incoming(k, rng)
        elif region == "general":
            v = sample_general(k, rng)
        elif region == "surrounding":
            v = sample_surrounding(k, rng)
        else:
            raise ValueError(region)
        if all(is_primitive(a) for a in v) and generic(v):
            return v


def rfrac(rng, lo, hi, den):
    return Fr(rng.randint(lo * den, hi * den), den)


def near_star(v, rng, eps=Fr(1, 10 ** 6)):
    """p_b = -t_b c_b, then moved off by eps * (generic delta), keeping the phase-0 frame.
    Returns (l, pos_plus, p_minus, lines).  Legs are 1..k."""
    k = len(v)
    l = {a + 1: (int(v[a][0]), int(v[a][1])) for a in range(k)}
    L = frozenset(l)
    while True:
        pos = {}
        for a in l:
            t = rfrac(rng, 1, 3, 1000)
            d = (rfrac(rng, -1, 1, 10 ** 6), rfrac(rng, -1, 1, 10 ** 6))
            pos[a] = add(scal(-t, l[a]), scal(eps, d))
        lines = Lines(l, {a: det(l[a], pos[a]) for a in l})
        P = lines.m(L)
        tn = rfrac(rng, 1, 3, 1000)
        pn = add(lines.base_point(L), scal(tn, P))   # on ell_L (phase-0 frame), near t_n P = -t_n c_n
        if star_like_plus(lines, pos, L) and minus_downstream(lines, pn, L):
            return l, pos, pn, lines


def general_starlike(v, rng, mu_scale=10):
    """O(1) moments (lines far from concurrent), each plus brane placed upstream of every crossing on its line."""
    k = len(v)
    l = {a + 1: (int(v[a][0]), int(v[a][1])) for a in range(k)}
    L = frozenset(l)
    mu = {a: rfrac(rng, -mu_scale, mu_scale, 10 ** 4) for a in l}
    lines = Lines(l, mu)
    pos = {}
    for a in l:
        q = lines.base_point(frozenset([a]))
        n2 = dot(l[a], l[a])
        ss = [dot(sub(lines.cross(frozenset([a]), W), q), l[a]) / n2 for W in subsets(L - {a})]
        smin = min(ss)
        pos[a] = add(q, scal(smin - rfrac(rng, 0, 3, 10 ** 4) - Fr(1, 10 ** 3), l[a]))
    assert star_like_plus(lines, pos, L)
    return l, pos, lines


def points_on_line(lines, S, include_far=True):
    """generic points of ell_S: midpoints between consecutive crossings, plus one beyond each end"""
    from geom import crossing_params
    x0 = lines.base_point(S)
    mS = lines.m(S)
    ps = crossing_params(lines, S, x0)
    out = []
    for i in range(len(ps) - 1):
        out.append(add(x0, scal((ps[i] + ps[i + 1]) / 2, mS)))
    if include_far:
        span = (ps[-1] - ps[0]) if len(ps) > 1 else Fr(1)
        out.insert(0, add(x0, scal(ps[0] - span - 1, mS)))
        out.append(add(x0, scal(ps[-1] + span + 1, mS)))
    return out
