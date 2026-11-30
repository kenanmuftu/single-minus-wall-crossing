"""Brute-force enumeration of tree string webs between D3-branes (independent implementation).

A tree web is a binary tree whose leaves are the branes.  Root it at one brane R.  Every edge separates a set W
of the other branes (the side away from R) and carries c_W = sum_{b in W} c_b.  The edge is a segment from the
W side to the R side pointing along dir(c_W), with positive length.  Junction positions are solved bottom-up
from the two incoming edges (2x2 linear systems).  The last edge must reach R.

dir(c):  phase-0 frame, along orientation    -> c
         phase-0 frame, reversed orientation -> -c
         general phase                        -> Z * c  (complex product; arg Z is the web's phase)
Weight: product over junctions of |det(c_left, c_right)|  (refined: product of [|det|]_t).
"""
from fractions import Fraction as Fr
from itertools import combinations
from geom import det, dot, sub, add, scal, vsum, cmul, is_primitive, Zc, qint


def rooted_binary_trees(leaves):
    leaves = tuple(leaves)
    if len(leaves) == 1:
        yield leaves[0]
        return
    first, rest = leaves[0], leaves[1:]
    for r in range(0, len(rest)):
        for comb in combinations(rest, r):
            B1 = (first,) + comb
            B2 = tuple(x for x in rest if x not in comb)
            for t1 in rooted_binary_trees(B1):
                for t2 in rooted_binary_trees(B2):
                    yield (t1, t2)


def count_trees(k):
    out = 1
    for j in range(1, 2 * k - 2, 2):
        out *= j
    return out


class Degenerate(Exception):
    pass


def _place(tree, charges, pos, dirfun, juncs):
    """returns (position, charge) of the top of `tree`, or None if some edge has non-positive length.
    Appends (left charge, right charge, junction position) to juncs."""
    if not isinstance(tree, tuple):
        return pos[tree], charges[tree]
    r1 = _place(tree[0], charges, pos, dirfun, juncs)
    if r1 is None:
        return None
    r2 = _place(tree[1], charges, pos, dirfun, juncs)
    if r2 is None:
        return None
    (qu, cu), (qv, cv) = r1, r2
    du, dv = dirfun(cu), dirfun(cv)
    # qu + su du = qv + sv dv
    D = Fr(-det(du, dv))
    if D == 0:
        raise Degenerate("parallel edges at a junction")
    rhs = sub(qv, qu)
    su = det(rhs, (-dv[0], -dv[1])) / D
    sv = det(du, rhs) / D
    if su == 0 or sv == 0:
        raise Degenerate("zero-length edge (junction on a brane or junctions colliding)")
    if su < 0 or sv < 0:
        return None
    J = add(qu, scal(su, du))
    assert J == add(qv, scal(sv, dv))
    juncs.append((cu, cv, J))
    return J, add(cu, cv)


def webs(charges, pos, root, mode="along", t=None):
    """All tree webs.  charges, pos: dicts brane -> integer charge / exact point.  root: the brane at the root.
    mode: 'along' | 'reversed' (phase-0 frame) | 'phase' (general phase, dir = Z c).
    Returns list of dicts with tree, weight, refined weight (if t), junction data, edge charges."""
    tot = vsum(charges.values())
    assert tot == (0, 0), "charges must sum to zero"
    Z = Zc(charges, pos)
    if mode == "along":
        assert Z[1] == 0, "not in the phase-0 frame"
        dirfun = lambda c: c
    elif mode == "reversed":
        assert Z[1] == 0, "not in the phase-0 frame"
        dirfun = lambda c: (-c[0], -c[1])
    elif mode == "phase":
        if Z == (0, 0):
            raise Degenerate("Z = 0")
        dirfun = lambda c: cmul(Z, c)
    else:
        raise ValueError(mode)
    leaves = sorted(b for b in charges if b != root)
    out = []
    for tree in rooted_binary_trees(leaves):
        juncs = []
        r = _place(tree, charges, pos, dirfun, juncs)
        if r is None:
            continue
        J, cW = r
        d = dirfun(cW)
        x = pos[root]
        if det(d, sub(x, J)) != 0:
            raise AssertionError("root edge does not close: frame/phase inconsistent")
        s = Fr(dot(sub(x, J), d))
        if s == 0:
            raise Degenerate("root junction on the root brane")
        if s < 0:
            continue
        w = 1
        wt = Fr(1)
        for (cu, cv, _) in juncs:
            m = abs(det(cu, cv))
            w *= m
            if t is not None:
                wt *= qint(m, t)
        edge_charges = [cu for (cu, cv, _) in juncs] + [cv for (cu, cv, _) in juncs] + [cW]
        out.append(dict(tree=tree, weight=w, rweight=wt if t is not None else None, juncs=juncs,
                        edge_charges=edge_charges,
                        nonprimitive=any(not is_primitive(c) for c in edge_charges),
                        nonprim_internal=any(not is_primitive(c) for c in edge_charges[:-1]),
                        nonprim_root=not is_primitive(cW)))
    return out


def web_count(charges, pos, root, mode="along", t=None):
    ws = webs(charges, pos, root, mode, t)
    if t is None:
        return sum(w["weight"] for w in ws), ws
    return sum(w["rweight"] for w in ws), ws
