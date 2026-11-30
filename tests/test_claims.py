"""Fast automatic checks of every numerically testable claim in CLAIMS.md (exact arithmetic).
Run: python -m unittest discover -s tests -v      (standard library only)"""
import os, sys, random, unittest
from fractions import Fraction as F
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import smwc
from smwc.kinematics import sample_one_incoming, sample_general, sample_surrounding, momenta, chamber_label, br
from smwc.glssw import amplitude, vertex
from smwc.quiver import euler_characteristic, stable_tree_count, poincare_polynomial, pattern_point_count
from smwc.ks import ks_coefficient
from smwc.tropical import trop_count, refined_trop_count, qnum
from smwc.gluon import ddm_q, gluon_amplitude
from smwc.glms import glms_index, decay_poincare_polynomial
from smwc.scattering import ks_all_directions, local_wall_function, half_plane
from smwc.ward import ward_halves, soft_adjacent
from smwc.kinematics import generic
from smwc.flow import (amplitude_resummed, corrections, flow_function, stable_tree_index, vertex_dp,
                       refined_amplitude, potential_free_poincare)
from smwc.colour import gluon_general, free_ks, ordered_trop, gluon_flow, dc_image, reverse_word
from smwc import webs
from smwc.webs import web_count, perturbed_star, star_like
from itertools import permutations
from math import gcd


def offsets(n, rng):
    return {a: F(rng.randint(-10 ** 5, 10 ** 5), 101) for a in range(1, n)}


def primitive_sample(region, k, rng):
    """Generic plus legs with primitive charges (GLMS's coprime (N_i, n_i))."""
    while True:
        v = (sample_one_incoming(k, rng, 1, 9) if region == "one" else
             sample_general(k, rng) if region == "general" else sample_surrounding(k, rng))
        if all(gcd(abs(x), abs(y)) == 1 for x, y in v):
            return v


def brane_charges(v):
    lt, n = momenta(v)
    return [lt[a] for a in range(1, n + 1)], lt, n


class Claims(unittest.TestCase):

    def test_L1_retarded_vertex_vanishes_on_outgoing_blocks(self):
        rng = random.Random(1)
        for m in range(2, 6):
            for _ in range(20):
                bl = [(F(rng.randint(1, 30)), F(rng.randint(-30, 30))) for _ in range(m)]
                try:
                    self.assertEqual(vertex(bl, False), 0)
                except ZeroDivisionError:
                    pass

    def test_T1_amplitude_is_single_tree_sum(self):
        rng = random.Random(2)
        for n, reps in [(4, 15), (5, 10), (6, 4)]:
            for _ in range(reps):
                v = sample_one_incoming(n - 1, rng)
                lt, _ = momenta(v)
                self.assertEqual(amplitude(lt, n), vertex([lt[a] for a in range(1, n)], True), v)

    def test_T2_tree_sum_is_quiver_euler_characteristic(self):
        rng = random.Random(3)
        for n, reps in [(4, 15), (5, 10), (6, 4)]:
            for _ in range(reps):
                v = sample_one_incoming(n - 1, rng)
                vb = vertex([(F(a), F(b)) for a, b in v], True)
                self.assertEqual(vb, euler_characteristic(v), v)
                self.assertEqual(vb, stable_tree_count(v), v)
        for n in (4, 5):                                   # exact F_q point counts vs the HN polynomial
            for _ in range(4):
                v = sample_one_incoming(n - 1, rng, 1, 5)
                P = poincare_polynomial(v)
                for q in (2, 3):
                    self.assertEqual(pattern_point_count(v, q), sum(c * q ** i for i, c in enumerate(P)), v)

    def test_T3_ks_coefficient_and_tropical_count(self):
        rng = random.Random(4)
        for n, reps in [(4, 10), (5, 6)]:
            for _ in range(reps):
                v = sample_one_incoming(n - 1, rng)
                lt, _ = momenta(v)
                M = amplitude(lt, n)
                self.assertEqual(ks_coefficient(v), M, v)
                self.assertEqual(trop_count(lt, n, offsets(n, rng))[0], M, v)

    def test_T4_positivity(self):
        rng = random.Random(5)
        for n, reps in [(4, 20), (5, 10), (6, 3)]:
            for _ in range(reps):
                v = sample_one_incoming(n - 1, rng)
                lt, _ = momenta(v)
                self.assertGreater(amplitude(lt, n), 0, v)

    def test_T5_decay_chamber_closed_forms(self):
        rng = random.Random(6)
        for n, reps in [(4, 8), (5, 6), (6, 3)]:
            got = 0
            while got < reps:
                v = sample_one_incoming(n - 1, rng)
                if chamber_label(v) != n - 2:
                    continue
                got += 1
                lt, _ = momenta(v)
                self.assertEqual(amplitude(lt, n), glms_index(v), v)
                self.assertEqual(poincare_polynomial(v), decay_poincare_polynomial(v), v)

    def test_T6_refined_tropical_and_q_double_copy(self):
        rng = random.Random(7)
        for _ in range(3):
            v = sample_one_incoming(3, rng, 1, 9)
            lt, n = momenta(v)
            P = poincare_polynomial(v)
            for t in (F(2), F(3)):
                s = smwc.symmetrized(P, t)
                self.assertEqual(refined_trop_count(lt, n, offsets(n, rng), t), s, v)
                self.assertEqual(ddm_q(lt, n, t), s, v)

    def test_T6_n7_three_values_of_t(self):
        """Task T-03 acceptance: the q-deformed double copy equals the symmetrized Poincare polynomial at n = 7,
        three values of t."""
        rng = random.Random(70)
        for _ in range(3):
            v = sample_one_incoming(6, rng, 1, 9)
            lt, n = momenta(v)
            P = poincare_polynomial(v)
            for t in (F(2), F(3), F(5, 3)):
                self.assertEqual(ddm_q(lt, n, t), smwc.symmetrized(P, t), (v, t))

    def test_T7_all_kinematics_amplitude_is_wall_crossing_coefficient(self):
        """Several incoming gravitons (any signs of omega): B11 == KS coefficient with lines in all directions
        == tropical count.  Surrounding configurations are the genuinely new ones."""
        rng = random.Random(8)
        for n, reps in [(4, 8), (5, 5), (6, 2)]:
            for _ in range(reps):
                for v in (sample_general(n - 1, rng), sample_surrounding(n - 1, rng)):
                    lt, _ = momenta(v)
                    M = amplitude(lt, n)
                    self.assertEqual(ks_all_directions(v), M, v)
                    self.assertEqual(trop_count(lt, n, offsets(n, rng))[0], M, v)
                    self.assertEqual(amplitude_resummed(v), M, v)
                    self.assertGreaterEqual(M, 1, v)

    def test_T8_half_plane_reduction(self):
        """Plus legs in an open half-plane (whatever the signs of omega): M == Vbar, as in one-incoming kinematics."""
        rng = random.Random(9)
        got = 0
        while got < 12:
            v = sample_general(rng.choice([3, 4]), rng)
            if not half_plane(v):
                continue
            got += 1
            lt, n = momenta(v)
            self.assertEqual(amplitude(lt, n), vertex([lt[a] for a in range(1, n)], True), v)

    def test_T9_flow_decomposition_at_every_stability(self):
        """Local tropical wall function of class S at a point x == F(S; theta(x)) (docs/several-incoming.md),
        plus the vertex lemma: Vbar / V == potential-free stable-tree index at +theta / -theta, any vectors."""
        rng = random.Random(10)
        for k, reps in [(3, 6), (4, 4)]:
            for _ in range(reps):
                v = sample_surrounding(k, rng)
                P = (sum(a for a, _ in v), sum(b for _, b in v))
                thp = [br(x, P) for x in v]
                self.assertEqual(vertex_dp(v, True), stable_tree_index(v, thp), v)
                self.assertEqual(vertex_dp(v, False), stable_tree_index(v, [-t for t in thp]), v)
                A = corrections(v)
                for _ in range(4):
                    S = [i for i in range(k) if rng.random() < 0.8]
                    if len(S) < 2:
                        S = list(range(k))
                    c = {a: F(rng.randint(-10 ** 4, 10 ** 4), rng.randint(1, 97)) for a in range(k)}
                    mS = (sum(v[a][0] for a in S), sum(v[a][1] for a in S)); cS = sum(c[a] for a in S)
                    x0 = (F(0), F(cS) / mS[0]) if mS[0] != 0 else (F(-cS) / mS[1], F(0))
                    s = F(rng.randint(-3000, 3000), 7)
                    x = (x0[0] + s * mS[0], x0[1] + s * mS[1])
                    th = {a: br(v[a], x) + c[a] for a in range(k)}
                    try:
                        self.assertEqual(local_wall_function(v, S, c, x), flow_function(v, S, th, A), (v, S))
                    except ZeroDivisionError:
                        pass

    def test_T10_refined_all_kinematics(self):
        """Refined resummed B11 (potential-free Poincare polynomials) == Block-Goettsche refined tropical count, in
        surrounding configurations; in one-incoming kinematics it is the symmetrized Poincare polynomial (T6)."""
        rng = random.Random(11)
        for k, reps in [(3, 4), (4, 2)]:
            for _ in range(reps):
                v = sample_surrounding(k, rng, 6)
                lt, n = momenta(v)
                for t in (F(2), F(3, 2)):
                    self.assertEqual(refined_amplitude(v, t), refined_trop_count(lt, n, offsets(n, rng), t), v)
        v = sample_one_incoming(3, rng, 1, 7)
        P = (sum(a for a, _ in v), sum(b for _, b in v))
        c, dim = potential_free_poincare(v, [br(x, P) for x in v])
        self.assertEqual(c, poincare_polynomial(v), v)
        self.assertEqual(refined_amplitude(v, F(2)), smwc.symmetrized(c, F(2)), v)

    def test_T10_refined_jump_rule(self):
        """Lemma R2 (docs/several-incoming.md): crossing theta(B1) = 0 from < 0 to > 0, the symmetrized potential-free
        point count chi_t of a block quiver jumps by [[m_B1 m_B2]]_t chi_t(B1) chi_t(B2)."""
        from smwc.flow import refined_index, _br
        rng = random.Random(17)
        for _ in range(8):
            k = rng.choice([3, 4])
            v = sample_surrounding(k, rng) if rng.random() < 0.6 else sample_general(k, rng)
            full = (1 << k) - 1
            for B1m in range(1, full):
                B1 = [i for i in range(k) if B1m >> i & 1]; B2 = [i for i in range(k) if not B1m >> i & 1]
                while True:
                    th = [F(rng.randint(-999, 999), rng.randint(1, 97)) for _ in range(k)]
                    th[B1[0]] -= sum(th[i] for i in B1); th[B2[0]] -= sum(th[i] for i in B2)
                    if all(sum(th[i] for i in range(k) if U >> i & 1) != 0
                           for U in range(1, full) if U not in (B1m, full ^ B1m)):
                        break
                eps = F(1, 10 ** 9)
                thp = list(th); thp[B1[0]] += eps; thp[B2[0]] -= eps
                thm = list(th); thm[B1[0]] -= eps; thm[B2[0]] += eps
                m12 = sum(_br(v[i], v[j]) for i in B1 for j in B2)
                for t in (F(2), F(-3, 2)):
                    r1 = refined_index([v[i] for i in B1], [th[i] for i in B1], t) if len(B1) > 1 else 1
                    r2 = refined_index([v[i] for i in B2], [th[i] for i in B2], t) if len(B2) > 1 else 1
                    self.assertEqual(refined_index(v, thp, t) - refined_index(v, thm, t), qnum(m12, t) * r1 * r2,
                                     (v, B1, t))

    def test_T10_refined_local_wall_function(self):
        """Proposition R4: the Block-Goettsche-weighted local wall function of class S at x equals F_t(S; theta(x))."""
        from smwc.flow import refined_flow_function, refined_corrections
        rng = random.Random(18)
        for _ in range(8):
            k = rng.choice([3, 4])
            v = sample_surrounding(k, rng)
            S = [i for i in range(k) if rng.random() < 0.85]
            if len(S) < 2:
                S = list(range(k))
            t = rng.choice([F(2), F(5, 3)])
            A = refined_corrections(v, t)
            c = {a: F(rng.randint(-10 ** 4, 10 ** 4), rng.randint(1, 97)) for a in range(k)}
            mS = (sum(v[a][0] for a in S), sum(v[a][1] for a in S)); cS = sum(c[a] for a in S)
            x0 = (F(0), F(cS) / mS[0]) if mS[0] != 0 else (F(-cS) / mS[1], F(0))
            for _ in range(4):
                s = F(rng.randint(-3000, 3000), 7)
                x = (x0[0] + s * mS[0], x0[1] + s * mS[1])
                th = {a: br(v[a], x) + c[a] for a in range(k)}
                try:
                    self.assertEqual(local_wall_function(v, S, c, x, refine=t),
                                     refined_flow_function(v, S, th, t, A), (v, S, t))
                except ZeroDivisionError:
                    pass

    def test_T18_positivity_lower_bound(self):
        """Corollary P: M_n >= max over binary trees of the product of vertex brackets; the tropical count at offsets
        built from a random tree's curve (then perturbed) equals M_n; equality of the bound at n = 4."""
        from smwc.tropical import binary_trees

        def mult(T, v):
            if isinstance(T, int):
                return 1, v[T - 1]
            m1, c1 = mult(T[0], v); m2, c2 = mult(T[1], v)
            return m1 * m2 * abs(br(c1, c2)), (c1[0] + c2[0], c1[1] + c2[1])

        rng = random.Random(19)
        for k in (3, 4, 5):
            for region in ("one", "general", "surrounding"):
                v = (sample_one_incoming(k, rng, 1, 9) if region == "one" else
                     sample_general(k, rng) if region == "general" else sample_surrounding(k, rng))
                lt, n = momenta(v)
                M = amplitude_resummed(v)
                trees = list(binary_trees(range(1, n)))
                best = max(mult(T, v)[0] for T in trees)
                self.assertGreaterEqual(M, best, v)
                self.assertGreaterEqual(best, 1, v)
                if k == 3:
                    self.assertEqual(M, best, v)
                T = rng.choice(trees); c = {}

                def build(T, pos):
                    for ch in T:
                        if isinstance(ch, int):
                            c[ch] = -br(v[ch - 1], pos)
                        else:
                            m = mult(ch, v)[1]; s = F(rng.randint(1, 50), 7)
                            build(ch, (pos[0] - s * m[0], pos[1] - s * m[1]))

                build(T, (F(0), F(0)))
                c = {a: c[a] + F(rng.randint(-99, 99), 10 ** 9) for a in c}
                self.assertEqual(trop_count(lt, n, c)[0], M, v)

    def test_T11_lw_ward_identity_all_kinematics(self):
        """GLSSW's Lw_{1+inf} Ward identity (their eq. 22) for a soft leg, in every region: each half
        (sum over [s i] > 0, resp. < 0, of |[s i]| M(shifted)) equals M; checked against the resummed B11."""
        rng = random.Random(12)
        K = 10 ** 6
        seen = set()
        for k in (3, 4, 5):
            got = 0
            while got < 8:
                hard = [(rng.choice([-1, 1]) * rng.randint(1, 30) * K + rng.randint(-999, 999),
                         rng.randint(-30, 30) * K + rng.randint(-999, 999)) for _ in range(k - 1)]
                s = (rng.randint(-9, 9), rng.randint(-9, 9))
                v = hard + [s]
                if s == (0, 0) or sum(x[0] for x in v) <= 0 or not generic(v) or not soft_adjacent(v, k - 1):
                    continue
                got += 1
                seen.add(half_plane(v))
                pos, neg = ward_halves(v, k - 1)
                M = amplitude_resummed(v)
                self.assertEqual(pos, M, v)
                self.assertEqual(neg, M, v)
        self.assertEqual(seen, {True, False})          # both half-plane and surrounding configurations occurred

    def test_gl2_scaling(self):
        """B11 is SL2-invariant and scales by |det g|^(n-2) under GL2 (so reflections leave it invariant)."""
        rng = random.Random(7)
        mats = [((2, 1), (1, 1)), ((1, 0), (0, -1)), ((2, 0), (0, 1)), ((1, 2), (3, 1)), ((0, 1), (1, 0))]
        for k in (3, 4, 5):                            # k plus legs, n = k + 1
            got = 0
            while got < 6:
                v = [(rng.randint(-9, 9), rng.randint(-9, 9)) for _ in range(k)]
                if not generic(v):
                    continue
                got += 1
                M = amplitude_resummed(v)
                for g in mats:
                    d = g[0][0] * g[1][1] - g[0][1] * g[1][0]
                    w = [(g[0][0] * x[0] + g[0][1] * x[1], g[1][0] * x[0] + g[1][1] * x[1]) for x in v]
                    self.assertEqual(amplitude_resummed(w), abs(d) ** (k - 1) * M, (v, g))

    def test_gluon_general_matches_one_incoming_formula(self):
        """GLSSW's general gluon recursion (eqs. 19-22, B11; minus leg last) reduces to their closed form (39) in R_1."""
        rng = random.Random(31)
        for k in (2, 3, 4):
            for _ in range(6):
                v = sample_one_incoming(k, rng)
                lt, n = momenta(v)
                for al in permutations(range(1, n)):
                    self.assertEqual(gluon_general(al, lt), gluon_amplitude((n,) + al, lt), (v, al))

    def test_T13_gluon_amplitude_is_free_wall_crossing_coefficient(self):
        """The coefficient of the word w in C_L (free current-algebra completion of the lines R l_a, any kinematics)
        is the colour-ordered amplitude A(reverse(w), minus)."""
        rng = random.Random(32)
        seen = set()
        for k, reps in ((2, 4), (3, 4), (4, 3), (5, 1)):
            for sampler in (sample_one_incoming, sample_general, sample_surrounding):
                if sampler is sample_surrounding and k < 3:
                    continue
                for _ in range(reps):
                    v = sampler(k, rng)
                    lt, n = momenta(v)
                    C = free_ks(v)
                    seen.add(half_plane(v))
                    for w in permutations(range(k)):
                        self.assertEqual(C.get(w, 0), gluon_general(tuple(a + 1 for a in reversed(w)), lt), (v, w))
        self.assertEqual(seen, {True, False})

    def test_T13_deformed_free_diagram_equals_gluon_flow(self):
        """Proof mechanism of T13: the deformed free diagram (ordered tropical count) equals the reversed gluon flow
        function F(S; theta(x)) at random points x of l_S, and equals C_L far along +P."""
        rng = random.Random(33)
        for k in (3, 4):
            for sampler in (sample_one_incoming, sample_general, sample_surrounding):
                for _ in range(3):
                    v = sampler(k, rng)
                    offs = [F(rng.randint(-10 ** 6, 10 ** 6), 991) for _ in range(k)]
                    full = (1 << k) - 1
                    for S in range(3, full + 1):
                        if bin(S).count('1') < 2:
                            continue
                        legs = [a for a in range(k) if S >> a & 1]
                        mS = (sum(v[a][0] for a in legs), sum(v[a][1] for a in legs)); cS = sum(offs[a] for a in legs)
                        x0 = (F(-cS, 1) / mS[1], F(0)) if mS[1] != 0 else (F(0), F(cS, 1) / mS[0])
                        s = F(rng.randint(-10 ** 4, 10 ** 4), 13)
                        y = (x0[0] + s * mS[0], x0[1] + s * mS[1])
                        th = {a: br(v[a], y) + offs[a] for a in legs}
                        self.assertEqual(ordered_trop(v, offs, S, y), reverse_word(gluon_flow(legs, v, th)), (v, S, y))
                        if S == full:
                            far = (x0[0] + 10 ** 7 * mS[0], x0[1] + 10 ** 7 * mS[1])
                            self.assertEqual(ordered_trop(v, offs, S, far), free_ks(v))

    def test_T14_double_copy_all_kinematics(self):
        """Naturality (T_a -> e_{l_a} in the Poisson algebra) maps C_L to the graviton amplitude: the DDM double
        copy M = sum_sigma A(x, sigma, n) prod [P_j l_sigma_j] holds in every configuration type."""
        rng = random.Random(34)
        for k in (3, 4, 5):
            for sampler in (sample_one_incoming, sample_general, sample_surrounding):
                for _ in range(3):
                    v = sampler(k, rng)
                    self.assertEqual(dc_image(free_ks(v), v), amplitude_resummed(v), v)

    def test_T15_refined_double_copy_all_kinematics(self):
        """With [e_u, e_v] = [det(u, v)]_t e_{u+v} (quantum torus), the image of C_L is the refined amplitude of T10
        (Block-Goettsche refined tropical count), including surrounding configurations."""
        rng = random.Random(35)
        for k in (3, 4):
            for sampler in (sample_one_incoming, sample_general, sample_surrounding):
                for _ in range(2):
                    v = sampler(k, rng)
                    C = free_ks(v)
                    for t in (F(2), F(5, 3)):
                        self.assertEqual(dc_image(C, v, lambda d: qnum(d, t)), refined_amplitude(v, t), (v, t))

    def test_T6_ddm_q_is_quantum_image_of_free_coefficient(self):
        """Step 1 of the T-03 proof (docs/gluons.md, section 5a): in one-incoming kinematics the q-deformed double copy
        ddm_q equals, exactly, the quantum-torus image of the free coefficient C_L."""
        rng = random.Random(36)
        for k in (3, 4, 5, 6):
            for _ in range(4):
                v = sample_one_incoming(k, rng)
                lt, n = momenta(v)
                C = free_ks(v)
                for t in (F(2), F(3, 2)):
                    self.assertEqual(ddm_q(lt, n, t), dc_image(C, v, lambda d: qnum(d, t)), (v, t))

    def test_T16_glms_index_equals_amplitude_at_star(self):
        """GLMS's index by their own rules (only the minus-leg brane moves) = web count = B11, at a star-like
        configuration, in every region (docs/glms-index.md)."""
        rng = random.Random(41)
        for k in (2, 3, 4):
            for region in ("one", "general", "surrounding"):
                if region == "surrounding" and k < 3:
                    continue
                for _ in range(3):
                    v = primitive_sample(region, k, rng)
                    c, lt, n = brane_charges(v)
                    M = amplitude(lt, n)
                    cc, p = perturbed_star(c, rng)
                    self.assertTrue(star_like(cc, p))
                    self.assertEqual({web_count(cc, p, z) for z in range(n)}, {M}, v)
                    self.assertEqual(webs.glms_index(cc, p, mode="sink"), M, v)

    def test_T16_index_is_flow_function_of_minus_brane_position(self):
        """With the plus-leg branes star-like, the index with the minus-leg brane at x on its line is
        F(L; theta(x)), theta_a(x) = det(l_a, p_a - x) (claim T9)."""
        rng = random.Random(42)
        for k, region in ((3, "one"), (3, "surrounding"), (4, "general")):
            v = primitive_sample(region, k, rng)
            c, lt, n = brane_charges(v)
            cc, p = perturbed_star(c, rng)
            A = corrections(v)
            P = (-cc[-1][0], -cc[-1][1])
            u = (p[-1][0] * P[0] + p[-1][1] * P[1]) / (P[0] ** 2 + P[1] ** 2)
            for s in [F(rng.randint(-3000, 3000), 10 ** 6) for _ in range(8)] + [F(-1, 2), F(1, 2)]:
                x = (p[-1][0] + (s - u) * P[0], p[-1][1] + (s - u) * P[1])
                q = list(p); q[-1] = x
                theta = [webs.det(cc[a], webs.vsub(p[a], x)) for a in range(n - 1)]
                try:
                    f = flow_function(v, range(n - 1), theta, A)
                except ZeroDivisionError:
                    continue
                self.assertEqual(webs.glms_index(cc, q, mode="sink"), f, (v, s))
                self.assertEqual(web_count(cc, q), f, (v, s))
                if s == F(-1, 2):
                    self.assertEqual(f, 0)
                if s == F(1, 2):
                    self.assertEqual(f, amplitude(lt, n))

    def test_T16_all_branes_moving_agrees_with_web_count(self):
        """Away from the star (O(1) moves): GLMS's rules with every brane moving, strings of composite charge
        counted 1, agree with the web count with finite branes (the conjecture of docs/glms-index.md, Remark 5)."""
        rng = random.Random(43)
        for k, region in ((3, "one"), (3, "general"), (3, "surrounding"), (4, "surrounding")):
            for _ in range(3):
                v = primitive_sample(region, k, rng)
                c, lt, n = brane_charges(v)
                cc, p = perturbed_star(c, rng, F(rng.randint(1, 12), 4))
                w = web_count(cc, p)
                self.assertEqual(webs.glms_index(cc, p, mode="all", any_charge=True), w, v)

    def test_T16_refined_index_at_star(self):
        """Motivic primitive rule ([m]_t jumps): the refined index at the star is T10's refined amplitude."""
        rng = random.Random(44)
        for k, region in ((2, "one"), (3, "one"), (3, "general"), (3, "surrounding"), (4, "surrounding")):
            v = primitive_sample(region, k, rng)
            c, lt, n = brane_charges(v)
            cc, p = perturbed_star(c, rng)
            for t in (F(2), F(5, 3)):
                self.assertEqual(webs.glms_index(cc, p, mode="sink", t=t), refined_amplitude(v, t), (v, t))

    def test_T16_glms_side_comment(self):
        """GLMS section 5.3: decay-chamber four-point example.  Moving brane 2 one way leaves the web ((23)1), weight
        24; the other way gives ((12)3) + ((13)2) = 9 + 15.  The index is 24 either way, = M_4."""
        v = [(1, 0), (1, 1), (1, 5)]
        c, lt, n = brane_charges(v)
        self.assertEqual(amplitude(lt, n), 24)
        for eps in (F(-1, 10), F(1, 10)):
            p = [webs.vmul(F(-3), c[0]), webs.vadd(webs.vmul(F(-2), c[1]), (F(0), eps)), webs.vmul(F(-1), c[2]),
                 webs.vmul(F(-1), c[3])]
            r = sum(webs.det(c[b], p[b]) for b in range(4)); J = (-c[3][1], c[3][0])
            p[3] = webs.vadd(p[3], webs.vmul(-r / (c[3][0] ** 2 + c[3][1] ** 2), J))
            self.assertEqual(web_count(c, p), 24)
            self.assertEqual(webs.glms_index(c, p), 24)
            # the webs themselves: ((ab)d) exists if the junction of a, b is in front of both branes, the next
            # junction is in front of it and of brane d, and the minus-leg brane is in front of that
            found = {}
            for a, b, d in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
                line = lambda idx: (webs.vsum(c[i] for i in idx), sum(webs.det(c[i], p[i]) for i in idx))
                (ca, ma), (cb, mb), (cab, mab), (cd, md) = line([a]), line([b]), line([a, b]), line([d])
                x1 = webs.meet(ca, ma, cb, mb); x2 = webs.meet(cab, mab, cd, md)
                fwd = lambda u, v, w: webs.along(webs.vsub(u, v), w) > 0
                if fwd(x1, p[a], ca) and fwd(x1, p[b], cb) and fwd(x2, x1, cab) and fwd(x2, p[d], cd) \
                        and fwd(p[3], x2, webs.vmul(-1, c[3])):
                    found[f"(({a + 1}{b + 1}){d + 1})"] = abs(webs.det(ca, cb)) * abs(webs.det(cab, cd))
            self.assertEqual(found, {"((23)1)": 24} if eps < 0 else {"((12)3)": 9, "((13)2)": 15})


if __name__ == "__main__":
    unittest.main()
