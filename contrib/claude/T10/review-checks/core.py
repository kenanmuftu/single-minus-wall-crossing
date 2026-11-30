"""Independent implementation for the T10 (refined) check.  Exact arithmetic only.

Written from the definitions in the task statement, without reading the repository's
flow.py / scattering.py / tropical.py / tests.

Conventions
  bracket [x y] = x1*y0 - x0*y1
  block quiver: a_ij = max([b_i b_j], 0) arrows i -> j
  support pattern E: set of ordered pairs (i,j) with a_ij > 0
  U is E-closed: i in U, (i,j) in E  =>  j in U
  E theta-stable: every proper nonempty E-closed U has theta(U) < 0
  #_q = sum_{E stable} prod_{(i,j) in E} (q^{a_ij}-1) / (q-1)^{m-1}
  chi_t = t^{-d} #_{t^2},  d = sum a_ij - (m-1)
Laurent polynomials in t are represented exactly (python-flint fmpz_poly + shift).
"""
from fractions import Fraction as Fr
from itertools import combinations
import flint

# ----------------------------------------------------------------- basics

def br(x, y):
    return x[1] * y[0] - x[0] * y[1]


def vsum(vs):
    s0 = 0; s1 = 0
    for v in vs:
        s0 += v[0]; s1 += v[1]
    return (s0, s1)


def popcount(x):
    return bin(x).count("1")


def bits(x):
    i = 0
    out = []
    while x:
        if x & 1:
            out.append(i)
        x >>= 1; i += 1
    return out


def msum(legs, S):
    return vsum(legs[a] for a in bits(S))


# ----------------------------------------------------------------- Laurent polynomials

class LP:
    """t^e * p(t), p an fmpz_poly with p(0) != 0 (canonical form), or zero."""
    __slots__ = ("e", "p")

    def __init__(self, e, p):
        if p.is_zero():
            self.e, self.p = 0, p
            return
        c = p.coeffs()
        k = 0
        while c[k] == 0:
            k += 1
        if k:
            p = p.right_shift(k)
        self.e, self.p = e + k, p

    @staticmethod
    def const(a):
        return LP(0, flint.fmpz_poly([a]))

    def is_zero(self):
        return self.p.is_zero()

    def __add__(self, o):
        if isinstance(o, int):
            o = LP.const(o)
        if self.is_zero():
            return o
        if o.is_zero():
            return self
        e = min(self.e, o.e)
        return LP(e, self.p.left_shift(self.e - e) + o.p.left_shift(o.e - e))

    __radd__ = __add__

    def __neg__(self):
        return LP(self.e, -self.p)

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        if isinstance(o, int):
            return LP(self.e, self.p * o)
        return LP(self.e + o.e, self.p * o.p)

    __rmul__ = __mul__

    def __eq__(self, o):
        if isinstance(o, int):
            o = LP.const(o)
        if self.is_zero() and o.is_zero():
            return True
        return self.e == o.e and self.p == o.p

    def __hash__(self):
        return hash((self.e, str(self.p)))

    def coeffs(self):
        """dict exponent -> int"""
        return {self.e + i: int(c) for i, c in enumerate(self.p.coeffs()) if c != 0}

    def ev(self, t):
        t = Fr(t)
        s = Fr(0)
        for i, c in enumerate(self.p.coeffs()):
            if c != 0:
                s += int(c) * t ** (self.e + i)
        return s

    def palindromic(self):
        """invariant under t -> 1/t"""
        if self.is_zero():
            return True
        c = [int(x) for x in self.p.coeffs()]
        return self.e == -(self.e + len(c) - 1) and c == c[::-1]

    def nonneg(self):
        return all(int(c) >= 0 for c in self.p.coeffs())

    def __repr__(self):
        return "LP(%d,%s)" % (self.e, self.p)


ONE = LP.const(1)
ZERO = LP.const(0)
_QN = {}


def qint(m):
    """[m]_t = (t^m - t^-m)/(t - 1/t) as a Laurent polynomial; odd in m."""
    if m in _QN:
        return _QN[m]
    if m == 0:
        r = ZERO
    elif m < 0:
        r = -qint(-m)
    else:
        r = LP(-(m - 1), flint.fmpz_poly([1, 0] * (m - 1) + [1]))
    _QN[m] = r
    return r


# ----------------------------------------------------------------- quiver index

def quiver_pairs(blocks):
    """oriented pairs (i, j, a_ij) with a_ij > 0"""
    m = len(blocks)
    out = []
    for i, j in combinations(range(m), 2):
        b = br(blocks[i], blocks[j])
        if b > 0:
            out.append((i, j, b))
        elif b < 0:
            out.append((j, i, -b))
    return out


def theta_of(theta, U):
    return sum((theta[i] for i in bits(U)), Fr(0))


def stable_patterns(blocks, theta):
    """List of bitmasks E (over quiver_pairs) that are theta-stable.  theta: list per block."""
    m = len(blocks)
    pairs = quiver_pairs(blocks)
    full = (1 << m) - 1
    if m == 1:
        return pairs, [0]
    assert sum(theta) == 0, "stability must sum to zero"
    badmasks = []
    for U in range(1, full):
        th = theta_of(theta, U)
        if th == 0:
            raise ValueError("non-generic stability")
        if th > 0:
            om = 0
            for p, (i, j, a) in enumerate(pairs):
                if (U >> i) & 1 and not (U >> j) & 1:
                    om |= 1 << p
            badmasks.append(om)
    P = len(pairs)
    st = [E for E in range(1 << P) if all(E & bm for bm in badmasks)]
    return pairs, st


_QDIV = {}


def count_q(blocks, theta, check_div=True):
    """#_q(Q; theta) as fmpz_poly in q.  Asserts exact divisibility by (q-1)^(m-1)."""
    m = len(blocks)
    if m == 1:
        return flint.fmpz_poly([1])
    pairs, st = stable_patterns(blocks, theta)
    fac = [flint.fmpz_poly([-1] + [0] * (a - 1) + [1]) for (_, _, a) in pairs]
    total = flint.fmpz_poly(0)
    for E in st:
        pr = flint.fmpz_poly([1])
        for p in bits(E):
            pr = pr * fac[p]
        total += pr
    D = flint.fmpz_poly([-1, 1]) ** (m - 1)
    Q, R = divmod(total, D)
    if check_div:
        assert R.is_zero(), "#_q is not a polynomial?!"
    return Q


_CHI = {}


def chi_t(blocks, theta):
    """chi_t(Q; theta) = t^{-d} #_{t^2}(Q; theta), cached on (blocks, sign vector)."""
    m = len(blocks)
    if m == 1:
        return ONE
    full = (1 << m) - 1
    sig = []
    for U in range(1, full):
        th = theta_of(theta, U)
        if th == 0:
            raise ValueError("non-generic stability")
        sig.append(th > 0)
    key = (tuple(blocks), tuple(sig))
    if key in _CHI:
        return _CHI[key]
    # representative stability with the same signs is theta itself
    Q = count_q(blocks, theta)
    pairs = quiver_pairs(blocks)
    d = sum(a for (_, _, a) in pairs) - (m - 1)
    r = LP(-d, Q.inflate(2)) if not Q.is_zero() else ZERO
    _CHI[key] = r
    return r


def tree_index(blocks, theta):
    """Potential-free index (t = 1): spanning trees of K_m, weight prod a_e, kept iff for every
    edge the side its arrow points into has theta < 0.  Independent of the pattern code."""
    m = len(blocks)
    if m == 1:
        return 1
    pairs = quiver_pairs(blocks)
    tot = 0
    for T in combinations(range(len(pairs)), m - 1):
        # is it a spanning tree?
        parent = list(range(m))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        ok = True
        for p in T:
            i, j, _ = pairs[p]
            ri, rj = find(i), find(j)
            if ri == rj:
                ok = False; break
            parent[ri] = rj
        if not ok:
            continue
        good = True
        w = 1
        for p in T:
            i, j, a = pairs[p]
            # component of T - p containing j
            adj = {v: [] for v in range(m)}
            for q in T:
                if q == p:
                    continue
                u, v, _ = pairs[q]
                adj[u].append(v); adj[v].append(u)
            seen = {j}; stk = [j]
            while stk:
                x = stk.pop()
                for y in adj[x]:
                    if y not in seen:
                        seen.add(y); stk.append(y)
            th = sum((theta[v] for v in seen), Fr(0))
            if th == 0:
                raise ValueError("non-generic")
            if not th < 0:
                good = False; break
            w *= a
        if good:
            tot += w
    return tot


# ----------------------------------------------------------------- set partitions, flow function

def set_partitions(S):
    if S == 0:
        yield []
        return
    low = S & -S
    rest = S ^ low
    sub = rest
    while True:
        block = low | sub
        for p in set_partitions(rest ^ sub):
            yield [block] + p
        if sub == 0:
            break
        sub = (sub - 1) & rest


class Flow:
    """Refined flow function for given plus legs (list of integer 2-vectors)."""

    def __init__(self, legs):
        self.legs = [tuple(v) for v in legs]
        self.k = len(legs)
        self._A = {}
        self._parts = {}

    def m(self, S):
        return msum(self.legs, S)

    def parts(self, S):
        if S not in self._parts:
            self._parts[S] = list(set_partitions(S))
        return self._parts[S]

    def theta_minus(self, S):
        mS = self.m(S)
        return {a: -br(self.legs[a], mS) for a in bits(S)}

    def theta_plus(self, S):
        mS = self.m(S)
        return {a: br(self.legs[a], mS) for a in bits(S)}

    def chi_partition(self, pi, theta):
        blocks = [self.m(B) for B in pi]
        th = [sum((Fr(theta[a]) for a in bits(B)), Fr(0)) for B in pi]
        return chi_t(blocks, th)

    def A(self, S):
        if S in self._A:
            return self._A[S]
        if popcount(S) == 1:
            r = ONE
        else:
            thm = self.theta_minus(S)
            tot = ZERO
            for sigma in self.parts(S):
                if len(sigma) < 2:
                    continue
                c = self.chi_partition(sigma, thm)
                if c.is_zero():
                    continue
                pr = c
                for C in sigma:
                    a = self.A(C)
                    if a.is_zero():
                        pr = ZERO; break
                    pr = pr * a
                tot = tot + pr
            r = -tot
        self._A[S] = r
        return r

    def F(self, S, theta):
        """F_t(S; theta); theta: dict leg -> value (only legs of S used), summing to 0 on S."""
        tot = ZERO
        for pi in self.parts(S):
            c = self.chi_partition(pi, theta)
            if c.is_zero():
                continue
            pr = c
            for B in pi:
                a = self.A(B)
                if a.is_zero():
                    pr = ZERO; break
                pr = pr * a
            tot = tot + pr
        return tot

    def M(self):
        L = (1 << self.k) - 1
        return self.F(L, self.theta_plus(L))


# ----------------------------------------------------------------- tropical curves

class Trop:
    """Block-Goettsche refined tropical counts for legs with offsets c (exact)."""

    def __init__(self, legs, offs):
        self.legs = [tuple(v) for v in legs]
        self.c = [Fr(x) for x in offs]
        self.k = len(legs)
        self._trees = {}
        self._curves = {}

    def m(self, S):
        return msum(self.legs, S)

    def cS(self, S):
        return sum((self.c[a] for a in bits(S)), Fr(0))

    def trees(self, S):
        """rooted binary trees on leaf set S: leaf = bitmask with one bit; node = (T1, T2)"""
        if S in self._trees:
            return self._trees[S]
        if popcount(S) == 1:
            out = [S]
        else:
            out = []
            low = S & -S
            rest = S ^ low
            sub = rest
            while sub:
                T2 = sub
                T1 = S ^ T2
                for a in self.trees(T1):
                    for b in self.trees(T2):
                        out.append((a, b))
                sub = (sub - 1) & rest
        self._trees[S] = out
        return out

    @staticmethod
    def mask(tree):
        if isinstance(tree, int):
            return tree
        return Trop.mask(tree[0]) | Trop.mask(tree[1])

    def meet(self, T1, T2):
        """point of l_T1 cap l_T2, l_T = {[m_T x] + c(T) = 0}"""
        m1, m2 = self.m(T1), self.m(T2)
        r1, r2 = -self.cS(T1), -self.cS(T2)
        # m1[1] x0 - m1[0] x1 = r1 ; m2[1] x0 - m2[0] x1 = r2
        det = m1[1] * (-m2[0]) - (-m1[0]) * m2[1]
        if det == 0:
            raise ValueError("parallel charges")
        x0 = Fr(r1 * (-m2[0]) - (-m1[0]) * r2, det)
        x1 = Fr(m1[1] * r2 - m2[1] * r1, det)
        return (x0, x1)

    def realize(self, tree):
        """Return (root position, weight LP) or None if some bounded edge has length <= 0.
        Leaves return (None, ONE)."""
        if isinstance(tree, int):
            return None, ONE
        a, b = tree
        Ta, Tb = self.mask(a), self.mask(b)
        pa, wa = self.realize(a)
        if wa is None:
            return None, None
        pb, wb = self.realize(b)
        if wb is None:
            return None, None
        p = self.meet(Ta, Tb)
        for child_p, T in ((pa, Ta), (pb, Tb)):
            if child_p is None:
                continue
            mT = self.m(T)
            d = (p[0] - child_p[0], p[1] - child_p[1])
            assert br(mT, d) == 0, "edge not along its charge"
            s = d[0] / mT[0] if mT[0] != 0 else d[1] / mT[1]
            if s == 0:
                raise ValueError("non-generic offsets (zero-length edge)")
            if s < 0:
                return None, None
        w = qint(abs(br(self.m(Ta), self.m(Tb)))) * wa * wb
        return p, w

    def curves(self, S):
        """list of (root position, weight) for all class-S curves"""
        if S in self._curves:
            return self._curves[S]
        out = []
        for tr in self.trees(S):
            p, w = self.realize(tr)
            if w is not None:
                out.append((p, w))
        self._curves[S] = out
        return out

    def N(self, S):
        if popcount(S) == 1:
            return ONE
        tot = ZERO
        for p, w in self.curves(S):
            tot = tot + w
        return tot

    def Omega(self, S, x):
        """local wall function at x on l_S"""
        mS = self.m(S)
        assert br(mS, x) + self.cS(S) == 0, "x not on l_S"
        if popcount(S) == 1:
            return ONE
        tot = ZERO
        for p, w in self.curves(S):
            d = (x[0] - p[0], x[1] - p[1])
            assert br(mS, d) == 0
            s = d[0] / mS[0] if mS[0] != 0 else d[1] / mS[1]
            if s == 0:
                raise ValueError("x is a root vertex")
            if s > 0:
                tot = tot + w
        return tot

    def theta(self, x, S):
        return {a: br(self.legs[a], x) + self.c[a] for a in bits(S)}


def half_plane(vecs):
    """True iff the vectors lie in an open half-plane (generic: no parallel pairs)."""
    vecs = list(vecs)
    for i, a in enumerate(vecs):
        others = [b for j, b in enumerate(vecs) if j != i]
        if all(br(a, b) < 0 for b in others) or all(br(a, b) > 0 for b in others):
            # [a b] = -det(a,b); all others strictly on one side of the line R a
            return True
    return False
