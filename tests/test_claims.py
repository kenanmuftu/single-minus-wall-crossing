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
from itertools import permutations


def offsets(n, rng):
    return {a: F(rng.randint(-10 ** 5, 10 ** 5), 101) for a in range(1, n)}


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


if __name__ == "__main__":
    unittest.main()
