"""GLMS's rules R1-R4 as an algorithm that never enumerates webs (independent implementation).

Problem (S; x): plus branes a in S at p_a emitting l_a, and one brane 'X' at x absorbing m_S (emitting -m_S),
with x on ell_S (phase-0 frame).  I(S; x) is computed by moving X along ell_S from s0 (far upstream, index 0 by R3)
to the target, x(s) = x + s m_S, s in [s0, 0]:
  * R1: candidate walls = sign changes of Im Z_gamma1 along the path, over EVERY decomposition gamma = gamma1 + gamma2
        that shares exactly one brane (any brane, plus or X); a wall needs Re Z_1, Re Z_2 of the same sign there;
  * R2: gamma1, gamma2 must be primitive in the direct sum (else we stop: rule not applicable);
        jump |<g1,g2>| I(g1) I(g2) (or [|<g1,g2>|]_t ..., or Sen's sign (-1)^(<g1,g2>+1)),
        gained on the side where <g1,g2> Im(Z1 conj Z2) > 0 (sign of the derivative at the wall);
  * R3: at s0 we require Re Z < 0 (no web along the charges, since such a web has Z = sum |c| len > 0) and that the
        plus branes of S are star-like (no web against the charges: the leaf edge of each a would end at a crossing
        ell_a cap ell_W, which star-likeness puts in front of p_a);
  * R4: |S| = 1: a single primitive string, index 1.
The constituents at a wall sharing X are exactly the sub-problems (B1; x*), (B2; x*), computed recursively.
"""
from fractions import Fraction as Fr
from itertools import combinations
from geom import (det, dot, sub, add, scal, vsum, cmul, conj, Zc, pairing, is_primitive, is_primitive_lattice,
                  qint, Lines, star_like_plus)


class RuleError(Exception):
    pass


class RulesEngine:
    def __init__(self, l, pos, t=None, sen_sign=False):
        self.l = dict(l)
        self.pos = dict(pos)
        self.lines = Lines(self.l, {a: det(self.l[a], self.pos[a]) for a in self.l})
        self.t = t
        self.sen = sen_sign
        self.memo = {}
        self.stats = dict(problems=0, walls=0, antialigned=0, gains=0, losses=0, zero_jumps=0,
                          r4_downstream=0, r4_upstream=0, plus_shared_walls=0, nonprimitive_mS=0)
        self.wall_log = []   # (S, B1, B2, x*) for walls with nonzero jump

    def m(self, S):
        return self.lines.m(S)

    def index(self, S, x):
        S = frozenset(S)
        key = (S, x)
        if key in self.memo:
            return self.memo[key]
        val = self._index(S, x)
        self.memo[key] = val
        return val

    def _index(self, S, x):
        self.stats["problems"] += 1
        lines = self.lines
        mS = lines.m(S)
        if det(mS, x) != lines.M(S):
            raise RuleError("absorbing brane not on its line (not phase-0)")
        if len(S) == 1:
            (a,) = tuple(S)
            if not is_primitive(self.l[a]):
                raise RuleError("R4 needs a primitive string")
            s = dot(sub(x, self.pos[a]), self.l[a])
            if s == 0:
                raise RuleError("branes coincide")
            self.stats["r4_downstream" if s > 0 else "r4_upstream"] += 1
            return Fr(1)
        if not is_primitive(mS):
            self.stats["nonprimitive_mS"] += 1
        # charges of gamma
        gam = {a: self.l[a] for a in S}
        gam["X"] = (-mS[0], -mS[1])

        def posat(s):
            p = {a: self.pos[a] for a in S}
            p["X"] = add(x, scal(s, mS))
            return p

        P0, P1 = posat(Fr(0)), posat(Fr(1))
        Z0 = Zc(gam, P0)
        assert Z0[1] == 0
        n2 = Fr(dot(mS, mS))
        s_Z0 = -Z0[0] / n2          # Re Z(s) = Z0 + s |m_S|^2
        # ---- R1: candidate walls over all decompositions sharing one brane
        branes = sorted(S) + ["X"]
        cands = []
        for shared in branes:
            others = [b for b in branes if b != shared]
            first, rest = others[0], others[1:]
            for r in range(0, len(rest)):
                for comb in combinations(rest, r):
                    A1 = (first,) + comb
                    A2 = tuple(b for b in rest if b not in comb)
                    g1 = {b: gam[b] for b in A1}
                    c1 = vsum(gam[b] for b in A1)
                    g1[shared] = (-c1[0], -c1[1])
                    g2 = {b: gam[b] for b in A2}
                    c2 = vsum(gam[b] for b in A2)
                    g2[shared] = (-c2[0], -c2[1])
                    f0 = Zc(g1, P0)[1]
                    f1 = Zc(g1, P1)[1] - f0
                    if f1 == 0:
                        if f0 == 0:
                            raise RuleError("decomposition aligned along the whole path (non-generic)")
                        continue
                    sstar = -Fr(f0) / f1
                    if sstar == 0:
                        raise RuleError("target point lies on a wall (non-generic)")
                    if sstar > 0:
                        continue
                    if shared != "X":
                        self.stats["plus_shared_walls"] += 1
                        raise RuleError("unexpected wall sharing a plus brane")
                    cands.append((sstar, shared, A1, A2, g1, g2))
        cands.sort(key=lambda w: w[0])
        for i in range(1, len(cands)):
            if cands[i][0] == cands[i - 1][0]:
                raise RuleError("two walls at the same point (non-generic)")
        # ---- R3 at the start s0
        s0 = min([w[0] for w in cands] + [s_Z0, Fr(0)]) - 1
        ReZ_start = Z0[0] + s0 * n2
        if not ReZ_start < 0:
            raise RuleError("start not justified: Re Z >= 0")
        if not star_like_plus(lines, self.pos, S):
            raise RuleError("start not justified: plus branes not star-like")
        I = Fr(0)
        # ---- cross the walls in order
        for (sstar, shared, A1, A2, g1, g2) in cands:
            self.stats["walls"] += 1
            Pst = posat(sstar)
            Z1, Z2 = Zc(g1, Pst), Zc(g2, Pst)
            if Z1[1] != 0 or Z2[1] != 0:
                raise AssertionError("not aligned at the wall")
            if Z1[0] == 0 or Z2[0] == 0:
                raise RuleError("a constituent has Z = 0 at the wall")
            if (Z1[0] > 0) != (Z2[0] > 0):
                self.stats["antialigned"] += 1
                continue
            if not (is_primitive_lattice(g1) and is_primitive_lattice(g2)):
                raise RuleError("R2 not applicable: non-primitive constituent")
            k = pairing(g1, g2)
            if k == 0:
                self.stats["zero_jumps"] += 1
                continue
            B1, B2 = frozenset(A1), frozenset(A2)
            xst = Pst["X"]
            I1 = self.index(B1, xst)
            if I1 == 0:
                self.stats["zero_jumps"] += 1
                continue
            I2 = self.index(B2, xst)
            if I2 == 0:
                self.stats["zero_jumps"] += 1
                continue
            mag = (qint(abs(k), self.t) if self.t is not None else abs(k)) * I1 * I2
            if self.sen:
                mag *= (-1) ** ((k + 1) % 2)
            # Denef: sign of k * Im(Z1 conj Z2) just after the wall (s > s*)
            dZ1 = sub(Zc(g1, P1), Zc(g1, P0))
            dZ2 = sub(Zc(g2, P1), Zc(g2, P0))
            gprime = cmul(dZ1, conj(Z2))[1] + cmul(Z1, conj(dZ2))[1]
            side = k * gprime
            if side == 0:
                raise RuleError("Denef side undetermined")
            if side > 0:
                I += mag
                self.stats["gains"] += 1
            else:
                I -= mag
                self.stats["losses"] += 1
            self.wall_log.append((S, B1, B2, xst, side > 0))
        return I
