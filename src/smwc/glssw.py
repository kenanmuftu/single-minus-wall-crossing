"""The GLSSW single-minus graviton tree amplitude in half-collinear kinematics.

Implements formula (B11) of Guevara, Lupsasca, Skinner, Strominger, Weil, arXiv:2603.04330:
a nested sum over rooted trees whose root carries -That(children) and whose internal vertices carry
-V(children), with the Cayley-tree vertices
    V(blocks)    = sum_T prod_e |[b_u b_v]| Theta(-[p_A, p_B]/[b_u b_v])     (retarded, advanced=False)
    Vbar(blocks) = sum_T prod_e |[b_u b_v]| Theta(+[p_A, p_B]/[b_u b_v])     (advanced, advanced=True)
where deleting tree edge e = (u, v) splits T into A (containing u) and B (containing v).
"""
from fractions import Fraction as F
from itertools import product
from .kinematics import br, add

__all__ = ["cayley_trees", "vertex", "that", "rooted_trees", "amplitude"]

_TREES = {}


def cayley_trees(k):
    """All labelled spanning trees on {0..k-1} (via Pruefer sequences), as edge lists. Cached."""
    if k in _TREES:
        return _TREES[k]
    if k == 1:
        out = [[]]
    elif k == 2:
        out = [[(0, 1)]]
    else:
        out = []
        for seq in product(range(k), repeat=k - 2):
            deg = [1] * k
            for s in seq:
                deg[s] += 1
            edges = []
            for s in seq:
                for leaf in range(k):
                    if deg[leaf] == 1:
                        edges.append((leaf, s)); deg[leaf] -= 1; deg[s] -= 1
                        break
            u = [i for i in range(k) if deg[i] == 1]
            edges.append((u[0], u[1]))
            out.append(edges)
    _TREES[k] = out
    return out


def _component(edges, k, e):
    adj = {i: [] for i in range(k)}
    for f in edges:
        if f == e:
            continue
        adj[f[0]].append(f[1]); adj[f[1]].append(f[0])
    seen = {e[0]}; st = [e[0]]
    while st:
        x = st.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y); st.append(y)
    return seen


def vertex(blocks, advanced):
    """GLSSW Cayley-tree vertex: Vbar if advanced else V.  blocks: list of 2-vectors (exact)."""
    k = len(blocks)
    if k == 1:
        return F(1)
    tot = F(0)
    for edges in cayley_trees(k):
        term = F(1)
        for e in edges:
            u, v = e
            A = _component(edges, k, e)
            B = [i for i in range(k) if i not in A]
            pa = add(blocks[i] for i in A); pb = add(blocks[i] for i in B)
            buv = br(blocks[u], blocks[v])
            x = F(br(pa, pb)) / buv
            if x == 0:
                raise ZeroDivisionError("non-generic kinematics (on a wall)")
            if (x > 0) != advanced:
                term = 0
                break
            term *= abs(buv)
        tot += term
    return tot


def that(blocks):
    """That = V - Vbar."""
    return vertex(blocks, False) - vertex(blocks, True)


def _set_partitions(s):
    s = list(s)
    if not s:
        yield []
        return
    first = s[0]
    for p in _set_partitions(s[1:]):
        for i in range(len(p)):
            yield p[:i] + [[first] + p[i]] + p[i + 1:]
        yield [[first]] + p


def rooted_trees(leaves):
    """Rooted trees with labelled leaves and every internal vertex having >= 2 children.
    A tree is a leaf (int) or a tuple of child trees."""
    leaves = tuple(sorted(leaves))
    if len(leaves) == 1:
        return [leaves[0]]
    out = []
    for p in _set_partitions(leaves):
        if len(p) < 2:
            continue
        kids = [rooted_trees(b) for b in p]
        for combo in product(*kids):
            out.append(tuple(combo))
    return out


def _leafset(t):
    return [t] if isinstance(t, int) else [x for c in t for x in _leafset(c)]


def amplitude(lt, n):
    """Stripped single-minus graviton amplitude M_n (GLSSW B11).  lt: dict leg -> 2-vector, minus leg = n.
    Raises ZeroDivisionError on non-generic kinematics."""
    tot = F(0)
    for t in rooted_trees(range(1, n)):
        def blk(c):
            return add(lt[i] for i in _leafset(c))
        val = -that([blk(c) for c in t])
        stack = [c for c in t if not isinstance(c, int)]
        while stack and val != 0:
            v = stack.pop()
            val *= -vertex([blk(c) for c in v], False)
            stack.extend(c for c in v if not isinstance(c, int))
        tot += val
    return tot
