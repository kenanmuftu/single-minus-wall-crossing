"""Single-minus gluon amplitude (one-incoming region) and the q-deformed double copy (DDM_q).

gluon_amplitude(order, lt): colour-ordered stripped single-minus gluon amplitude with order[0] the minus
leg, assumed to be the unique incoming leg (values in {-1, 0, 1}).
ddm_q(lt, n, t): sum over orderings (n, alpha, n-1) of the gluon amplitude times prod of [ [P_k, l_k] ]_t,
a q-deformed Del Duca-Dixon-Maltoni double copy.  At t -> 1 it reduces to the usual double copy.
"""
from fractions import Fraction as F
from itertools import permutations
from .kinematics import br, add
from .tropical import qnum

__all__ = ["gluon_amplitude", "ddm_q"]


def _sg(x):
    if x == 0:
        raise ZeroDivisionError("non-generic kinematics")
    return 1 if x > 0 else -1


def gluon_amplitude(order, lt):
    n = len(order); val = F(1)
    for m in range(1, n - 1):
        a, b = order[m], order[m + 1]
        blk = add(lt[order[k]] for k in range(1, m + 1))
        val *= F(_sg(br(lt[a], lt[b])) + _sg(br(lt[order[0]], blk)), 2)
    return val


def ddm_q(lt, n, t):
    x = n - 1
    others = [a for a in range(1, n) if a != x]
    S = F(0)
    for al in permutations(others):
        order = (n,) + al + (x,)
        A = gluon_amplitude(order, lt)
        if A == 0:
            continue
        val = F(1); P = lt[order[0]]
        for k in range(1, len(order) - 1):
            val *= qnum(br(P, lt[order[k]]), t)
            P = add([P, lt[order[k]]])
        S += A * val
    return S
