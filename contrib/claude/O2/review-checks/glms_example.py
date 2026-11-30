"""GLMS 4-point example (docs/glms-index.md Remark 2): l = (1,0),(1,1),(1,5); move brane 2 sideways from the star."""
import sys
from fractions import Fraction as Fr
from geom import det, add, scal, Lines, star_like_plus, minus_downstream
from webs_enum import web_count
from rules import RulesEngine
from smwc.glssw import amplitude
from smwc.kinematics import momenta

v = [(1, 0), (1, 1), (1, 5)]
lt, n = momenta(v)
M = amplitude(lt, n)
l = {1: (1, 0), 2: (1, 1), 3: (1, 5)}
L = frozenset(l)
ok = True
for sgn in (+1, -1):
    for eps in (Fr(1, 1000), Fr(1, 10 ** 5)):
        pos = {1: scal(Fr(-1), l[1]), 2: add(scal(Fr(-1), l[2]), scal(sgn * eps, (1, -1))), 3: scal(Fr(-1), l[3])}
        lines = Lines(l, {a: det(l[a], pos[a]) for a in l})
        P = lines.m(L)
        pn = add(lines.base_point(L), scal(1, P))
        assert star_like_plus(lines, pos, L) and minus_downstream(lines, pn, L)
        charges = dict(l); charges["X"] = (-P[0], -P[1])
        ps = dict(pos); ps["X"] = pn
        W, ws = web_count(charges, ps, "X", "along")
        Wr, _ = web_count(charges, ps, "X", "reversed")
        I = RulesEngine(l, pos).index(L, pn)
        desc = [(w["tree"], w["weight"], [abs(det(a, b)) for a, b, _ in w["juncs"]]) for w in ws]
        print(f"side {sgn:+d} eps={eps}: webs={desc}  web count={W} reversed={Wr} rules={I} M={M}")
        ok &= (W == I == M == 24) and Wr == 0
print("GLMS example OK" if ok else "GLMS example FAILED")
