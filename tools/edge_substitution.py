"""Negative check for docs/gluons.md (Moyal remark): replacing every Cayley-edge weight |[uv]| in GLSSW's B11 by the
quantum integer [|[uv]|]_t does NOT give the refined amplitude (T10/T15).  Prints how many points agree.
Usage: python tools/edge_substitution.py [--seed 4] [--reps 4]"""
import argparse, os, sys, random
from fractions import Fraction as F
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from smwc.glssw import cayley_trees, _component, rooted_trees, _leafset
from smwc.kinematics import br, add, sample_one_incoming, sample_general, sample_surrounding, momenta
from smwc.tropical import qnum
from smwc.flow import refined_amplitude, amplitude_resummed


def vertex_w(blocks, advanced, weight):
    k = len(blocks)
    if k == 1:
        return F(1)
    tot = F(0)
    for edges in cayley_trees(k):
        term = F(1)
        for (u, v) in edges:
            A = _component(edges, k, (u, v)); B = [i for i in range(k) if i not in A]
            buv = br(blocks[u], blocks[v])
            x = F(br(add(blocks[i] for i in A), add(blocks[i] for i in B))) / buv
            if (x > 0) != advanced:
                term = 0; break
            term *= weight(abs(buv))
        tot += term
    return tot


def amp_w(lt, n, weight):
    tot = F(0)
    for t in rooted_trees(range(1, n)):
        blk = lambda c: add(lt[i] for i in _leafset(c))
        val = -(vertex_w([blk(c) for c in t], False, weight) - vertex_w([blk(c) for c in t], True, weight))
        stack = [c for c in t if not isinstance(c, int)]
        while stack and val != 0:
            v = stack.pop(); val *= -vertex_w([blk(c) for c in v], False, weight)
            stack.extend(c for c in v if not isinstance(c, int))
        tot += val
    return tot


ap = argparse.ArgumentParser(); ap.add_argument("--seed", type=int, default=4); ap.add_argument("--reps", type=int, default=4)
a = ap.parse_args()
rng = random.Random(a.seed); agree = total = 0
t = F(2)
for k in (3, 4):
    for sampler in (sample_one_incoming, sample_general, sample_surrounding):
        for _ in range(a.reps):
            v = sampler(k, rng); lt, n = momenta(v)
            assert amp_w(lt, n, lambda m: m) == amplitude_resummed(v)      # sanity: weight m gives B11 itself
            total += 1; agree += amp_w(lt, n, lambda m: qnum(m, t)) == refined_amplitude(v, t)
print(f"edge-substituted B11 equals the refined amplitude at {agree} of {total} points (n = 4, 5; t = 2)")
