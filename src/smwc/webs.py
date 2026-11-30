"""String webs between D3-branes (GLMS, arXiv:2608.25239; Sen, arXiv:1203.4889) and GLMS's wall-crossing rules.

Claim T16 (docs/glms-index.md).  A *problem* is a list of D3-branes b = 0..m-1, each with an emitted charge c[b] in
Q^2 and a position p[b] in Q^2 (the (tau, x^8) plane), with sum_b c[b] = 0, in the frame where the BPS phase is 0:
    Im Z = -sum_b det(c_b, p_b) = 0,     Z_gamma(p) = -sum_b conj(c_b) p_b   (c, p read as complex numbers).
The last brane is the *sink* (the minus leg, emitting -P, or the absorbing brane of a smaller problem).
A tree web is a tree whose leaves are the branes; the edge cutting off a set W of branes carries c_W and points
along c_W, away from W.  Its weight is the product over junctions of |det(c_left, c_right)|.

web_count(c, p, z): weighted number of tree webs, enumerated as class-(B minus z) tropical curves whose incoming
    ends start at the branes and whose root ray reaches p[z].  The answer does not depend on z.
glms_index(c, p, mode, any_charge, t): GLMS's rules only (no enumeration of webs): start where no classical web can
    exist, slide branes along their own lines, and at every wall Z_{g1} || Z_{g2} (g1, g2 sharing one brane) add or
    remove |<g1, g2>| I(g1) I(g2) (or [|<g1,g2>|]_t I I, the motivic rule), using Denef's criterion
    <g1,g2> Im(Z1 conj Z2) > 0 for the side where the bound state exists; a single string has index 1.
        mode="sink": move only sinks (valid when the plus branes are upstream of every junction, e.g. near GLMS's
            star configuration).  Every constituent then contains an original brane, so it is primitive.
        mode="all": start with every brane far away and slide all of them in.  This can need single strings of
            composite (possibly non-primitive) charge; any_charge=True counts each as 1.
star(c, rng), perturbed_star(c, rng): GLMS's star configuration (all string lines through 0, branes behind the
    centre), moved off the common point by a small generic amount until star_like holds.
star_like(c, p): on the line of every brane, every crossing with another line l_W lies in front of the brane.
Exact arithmetic throughout (Fraction).
"""
from fractions import Fraction as F
from functools import lru_cache
from math import gcd

__all__ = ["web_count", "glms_index", "star", "perturbed_star", "star_like", "junction_radius", "check_frame", "STATS"]


def det(a, b):
    return a[0] * b[1] - a[1] * b[0]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1]


def vadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def vsub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def vmul(s, a):
    return (s * a[0], s * a[1])


def vsum(vs):
    x = F(0); y = F(0)
    for v in vs:
        x += v[0]; y += v[1]
    return (x, y)


def along(v, c):
    """t with v = t c (v must be parallel to c)."""
    if det(v, c) != 0:
        raise ValueError("not parallel")
    return v[0] / c[0] if c[0] != 0 else v[1] / c[1]


def meet(c1, m1, c2, m2):
    """Intersection of {det(c1, x) = m1} and {det(c2, x) = m2}."""
    D = det(c1, c2)
    if D == 0:
        raise ZeroDivisionError("parallel lines")
    # det(c, x) = c0 x1 - c1 x0
    x0 = (c2[0] * m1 - c1[0] * m2) / D
    x1 = (c2[1] * m1 - c1[1] * m2) / D
    return (x0, x1)


def check_frame(c, p):
    s = vsum(c)
    assert s == (0, 0), "charges must sum to zero"
    assert sum(det(cb, pb) for cb, pb in zip(c, p)) == 0, "not in the phase-0 frame"


def web_count(c, p, z=None, weight=abs):
    """Weighted count of tree webs; z is the brane used as root (the answer must not depend on it)."""
    m = len(c)
    if z is None:
        z = m - 1
    B = [b for b in range(m) if b != z]
    k = len(B)
    cs, mu = {}, {}
    for mask in range(1, 1 << k):
        idx = [B[i] for i in range(k) if mask >> i & 1]
        cs[mask] = vsum(c[b] for b in idx)
        mu[mask] = sum(det(c[b], p[b]) for b in idx)
    sub = {}
    for mask in sorted(range(1, 1 << k), key=lambda x: bin(x).count("1")):
        if mask & (mask - 1) == 0:
            i = mask.bit_length() - 1
            sub[mask] = {p[B[i]]: 1}
            continue
        low = mask & -mask
        d = {}
        rest = mask ^ low
        s = rest
        while True:
            m1 = low | s           # m1 contains the lowest bit; m2 = complement within mask
            m2 = mask ^ m1
            if m2:
                c1, c2 = cs[m1], cs[m2]
                x = meet(c1, mu[m1], c2, mu[m2])
                a1 = 0
                for s1, w1 in sub[m1].items():
                    t = along(vsub(x, s1), c1)
                    if t == 0:
                        raise ValueError("degenerate: junction at a start point")
                    if t > 0:
                        a1 += w1
                a2 = 0
                if a1:
                    for s2, w2 in sub[m2].items():
                        t = along(vsub(x, s2), c2)
                        if t == 0:
                            raise ValueError("degenerate: junction at a start point")
                        if t > 0:
                            a2 += w2
                if a1 and a2:
                    d[x] = d.get(x, 0) + weight(det(c1, c2)) * a1 * a2
            if s == 0:
                break
            s = (s - 1) & rest
        sub[mask] = d
    full = (1 << k) - 1
    total = 0
    for s0, w in sub[full].items():
        t = along(vsub(p[z], s0), cs[full])
        if t == 0:
            raise ValueError("degenerate: root junction at the root brane")
        if t > 0:
            total += w
    return total


def _key(c, p):
    """Canonical key; the last brane (the sink) keeps its place."""
    return tuple(sorted(zip(c[:-1], p[:-1]))) + ((c[-1], p[-1]),)


def _primitive(u):
    if u[0].denominator != 1 or u[1].denominator != 1:
        return True
    return gcd(int(u[0]), int(u[1])) == 1


STATS = {"walls": 0, "jumps": 0, "nonprimitive_strings": 0}


def _box(c, p):
    """Sup-norm bound for the branes and for every junction a web of these branes could have: all junctions lie on
    pairwise intersections of the lines l_W = {det(c_W, x) = mu_W} (moments do not change when a brane slides along
    its own line)."""
    m = len(c)
    lines = []
    for mask in range(1, (1 << m) - 1):
        idx = [b for b in range(m) if mask >> b & 1]
        cW = vsum(c[b] for b in idx)
        if cW == (0, 0):
            continue
        lines.append((cW, sum(det(c[b], p[b]) for b in idx)))
    R = max(max(abs(x) for x in pb) for pb in p)
    for i in range(len(lines)):
        for j in range(i + 1, len(lines)):
            if det(lines[i][0], lines[j][0]) != 0:
                x = meet(lines[i][0], lines[i][1], lines[j][0], lines[j][1])
                R = max(R, abs(x[0]), abs(x[1]))
    return R


def _qnum(m, t):
    return (t ** m - t ** (-m)) / (t - 1 / t)


@lru_cache(maxsize=None)
def _glms(key, mode, any_charge, t=None):
    c = [cp[0] for cp in key]
    p = [cp[1] for cp in key]
    m = len(c)
    if m == 2:
        if not _primitive(c[0]):
            STATS["nonprimitive_strings"] += 1
            if not any_charge:
                raise ValueError("non-primitive single string: GLMS's primitive rule does not apply")
        return 1
    z = m - 1                                    # the sink: the minus leg, or the shared brane of a sub-problem
    R = _box(c, p)

    def shifted(b, sign):
        t = 4 * (R + 1) / max(abs(c[b][0]), abs(c[b][1]))
        return vadd(p[b], vmul(sign * t, c[b]))

    if mode == "sink":
        # reference: only the sink slid far forward along its own charge; no web can reach it (checked)
        cur = list(p); cur[z] = shifted(z, +1)
        assert web_count(c, cur, z) == 0 and web_count([vmul(-1, x) for x in c], cur, z) == 0, \
            "reference configuration is not empty"
        order = [z]
    else:
        # reference: the sink far forward, every other brane far back; slide all of them home
        cur = [shifted(b, +1) if b == z else shifted(b, -1) for b in range(m)]
        order = [z] + [b for b in range(m) if b != z]
    total = 0
    for k in order:
        u, w = cur[k], p[k]
        others = [b for b in range(m) if b != k]
        crossings = []
        for mask in range(1, (1 << len(others)) - 1, 2):   # S contains others[0]: each split {g1, g2} once
            S = [others[i] for i in range(len(others)) if mask >> i & 1]
            T = [b for b in others if b not in S]
            cS = vsum(c[b] for b in S)
            muS = sum(det(c[b], cur[b]) for b in S)
            f0 = det(cS, u) - muS
            f1 = det(cS, w) - muS
            if f0 == 0 or f1 == 0:
                raise ValueError("degenerate: slide starts or ends on a wall")
            if (f0 > 0) == (f1 > 0):
                continue
            crossings.append((f0 / (f0 - f1), S, T, cS, f1))
        if len(set(x[0] for x in crossings)) != len(crossings):
            raise ValueError("degenerate: two walls at one point")
        for s_star, S, T, cS, f1 in sorted(crossings, key=lambda x: x[0]):
            pk = vadd(u, vmul(s_star, vsub(w, u)))
            # constituents, each with the shared brane k last (it is their sink)
            g1c = [c[b] for b in S] + [vmul(-1, cS)]
            g1p = [cur[b] for b in S] + [pk]
            g2c = [c[b] for b in T] + [vadd(c[k], cS)]
            g2p = [cur[b] for b in T] + [pk]
            Z1 = -sum(dot(cb, pb) for cb, pb in zip(g1c, g1p))
            Z2 = -sum(dot(cb, pb) for cb, pb in zip(g2c, g2p))
            if Z1 == 0 or Z2 == 0:
                raise ValueError("degenerate: massless constituent")
            if (Z1 > 0) != (Z2 > 0):
                continue          # anti-aligned central charges: not a wall of marginal stability
            pair = det(vmul(-1, cS), vadd(c[k], cS))      # <g1, g2>: only brane k is shared
            if pair == 0:
                continue
            STATS["walls"] += 1
            I1 = _glms(_key(g1c, g1p), mode, any_charge, t)
            if I1 == 0:
                continue
            I2 = _glms(_key(g2c, g2p), mode, any_charge, t)
            if I2 == 0:
                continue
            STATS["jumps"] += 1
            exists_after = pair * f1 * (Z1 + Z2) > 0      # Denef: <g1,g2> Im(Z1 conj Z2) > 0
            jump = (abs(pair) if t is None else _qnum(int(abs(pair)), t)) * I1 * I2
            total += jump if exists_after else -jump
        cur[k] = w
    return total


def glms_index(c, p, mode="sink", any_charge=False, t=None):
    """GLMS's index by their wall-crossing rules.  mode="sink": move only sinks (valid when the other branes are
    upstream of every junction, e.g. near the star configuration); every constituent then contains an original
    brane, so it is primitive.  mode="all": start with every brane far away and slide all of them in; this can need
    single strings of composite (possibly non-primitive) charge: any_charge=True counts each as 1.
    t: if given, the refined (motivic) primitive rule, jump [|<g1,g2>|]_t I(g1) I(g2) (GLMS's sign convention)."""
    c = [(F(a), F(b)) for a, b in c]
    p = [(F(a), F(b)) for a, b in p]
    check_frame(c, p)
    return _glms(_key(c, p), mode, any_charge, t)


def star(c, rng, spread=(1, 5)):
    """D3-branes behind a common centre 0: p_b = -t_b c_b, t_b > 0 (GLMS's figure 1)."""
    return [vmul(-F(rng.randint(*spread), rng.randint(1, 3)), cb) for cb in c]


def junction_radius(c, p):
    """Sup-norm radius of the set of all pairwise intersections of the lines l_W (every possible junction)."""
    m = len(c)
    lines = []
    for mask in range(1, (1 << m) - 1):
        idx = [b for b in range(m) if mask >> b & 1]
        cW = vsum(c[b] for b in idx)
        if cW != (0, 0):
            lines.append((cW, sum(det(c[b], p[b]) for b in idx)))
    R = F(0)
    for i in range(len(lines)):
        for j in range(i + 1, len(lines)):
            if det(lines[i][0], lines[j][0]) != 0:
                x = meet(lines[i][0], lines[i][1], lines[j][0], lines[j][1])
                R = max(R, abs(x[0]), abs(x[1]))
    return R


def star_like(c, p):
    """Exact test: on the line of every brane b, every point where another line l_W crosses it (every place a junction
    could sit) lies in front of b, along the charge b emits.  For the plus-leg branes this says they are upstream of
    every junction; for the minus-leg brane (it emits -P) that it is downstream of every junction."""
    m = len(c)
    lines = []
    for mask in range(1, (1 << m) - 1):
        idx = [b for b in range(m) if mask >> b & 1]
        cW = vsum(c[b] for b in idx)
        if cW != (0, 0):
            lines.append((cW, sum(det(c[b], p[b]) for b in idx)))
    for b in range(m):
        for cW, muW in lines:
            if det(c[b], cW) == 0:
                continue
            x = meet(c[b], det(c[b], p[b]), cW, muW)
            if x == p[b]:
                return False
            if along(vsub(x, p[b]), c[b]) <= 0:
                return False
    return True


def perturbed_star(c, rng, eps=None):
    """Star configuration (branes at distance O(1) behind the centre 0) with the lines moved by a small generic
    amount, kept in the phase-0 frame (transverse shift of the last brane).  eps=None: shrink until star-like."""
    c = [(F(a), F(b)) for a, b in c]
    p0 = star(c, rng)
    m = len(c)
    def r():
        return F(rng.randint(-9999, 9999), 9973) + F(1, 99991)
    d = [(r(), r()) for _ in range(m)]
    e = F(1, 1000) if eps is None else eps
    while True:
        p = [vadd(p0[b], vmul(e, d[b])) for b in range(m)]
        rr = sum(det(c[b], p[b]) for b in range(m))
        cz = c[-1]; Jc = (-cz[1], cz[0])
        p[-1] = vsub(p[-1], vmul(rr / dot(cz, cz), Jc))
        if eps is not None or star_like(c, p):
            break
        e /= 16
    check_frame(c, p)
    return c, p
