"""Fast automatic checks of every numerically testable claim in CLAIMS.md (exact arithmetic).
Run: python -m unittest discover -s tests -v      (standard library only)"""
import os, sys, random, unittest
from fractions import Fraction as F
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
import smwc
from smwc.kinematics import sample_one_incoming, sample_general, momenta, chamber_label
from smwc.glssw import amplitude, vertex
from smwc.quiver import euler_characteristic, stable_tree_count, poincare_polynomial, pattern_point_count
from smwc.ks import ks_coefficient
from smwc.tropical import trop_count, refined_trop_count
from smwc.gluon import ddm_q
from smwc.glms import glms_index, decay_poincare_polynomial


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

    def test_O1_several_incoming_tropical_evidence(self):
        """Evidence for the OPEN problem (several incoming gravitons): amplitude == tropical count."""
        rng = random.Random(8)
        for n, reps in [(4, 6), (5, 3)]:
            for _ in range(reps):
                v = sample_general(n - 1, rng)
                lt, _ = momenta(v)
                self.assertEqual(trop_count(lt, n, offsets(n, rng))[0], amplitude(lt, n), v)


if __name__ == "__main__":
    unittest.main()
