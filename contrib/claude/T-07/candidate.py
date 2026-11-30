"""T-07 candidate: the colour-ordered single-minus gluon amplitude as an ORDERED TROPICAL COUNT.

candidate_gluon(order, lt): order[0] is the minus leg (as in smwc.gluon.gluon_amplitude), order[1:] the plus legs.

Recipe (docs/gluons.md, claim T13):
  * put a free letter T_a on each plus leg and deform the lines R*l_a to generic parallel lines
    theta_a(x) = [l_a x] + c_a = 0;
  * build the tropical curves of class L (the plus legs): every vertex where a curve of charge m meets a curve of
    charge m' (m' counterclockwise of m) contributes the commutator [X_m, X_m'] of the two subtrees' elements;
  * far along the outgoing direction P, the total element is a Lie polynomial C_L; it does not depend on the
    offsets.  The coefficient of the word reverse(plus order) in C_L is the amplitude.
Each tropical curve contributes +-1 to the colour orders that read it as a planar tree and 0 to the others, so this
is a signed count of curves compatible with the colour order.  It holds in ALL kinematics (any signs of omega).
"""
import os, sys, random
from fractions import Fraction as F
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "..", "src"))
from smwc.colour import ordered_trop

_cache = {}


def colour_dressed(lt, minus, seed=0):
    """C_L for the plus legs of lt (all legs except `minus`), as a dict word (tuple of leg labels) -> coefficient."""
    plus = sorted(a for a in lt if a != minus)
    key = (tuple((a, lt[a]) for a in plus), seed)
    if key in _cache:
        return _cache[key], plus
    vecs = [lt[a] for a in plus]
    rng = random.Random(seed)
    for _ in range(100):                                   # generic offsets (retry on an accidental coincidence)
        offs = [F(rng.randint(-10 ** 9, 10 ** 9), rng.randint(10 ** 5, 10 ** 6)) for _ in plus]
        mP = (sum(v[0] for v in vecs), sum(v[1] for v in vecs)); cP = sum(offs)
        x0 = (F(-cP) / mP[1], F(0)) if mP[1] != 0 else (F(0), F(cP) / mP[0])
        far = (x0[0] + 10 ** 12 * mP[0], x0[1] + 10 ** 12 * mP[1])
        try:
            C = ordered_trop(vecs, offs, (1 << len(vecs)) - 1, far)
            break
        except ZeroDivisionError:
            continue
    C = {tuple(plus[i] for i in w): c for w, c in C.items()}
    _cache[key] = C
    return C, plus


def candidate_gluon(order, lt):
    """A(order) with order[0] the minus leg: the coefficient of reverse(order[1:]) in the ordered tropical count."""
    C, _ = colour_dressed(lt, order[0])
    return C.get(tuple(reversed(order[1:])), 0)
