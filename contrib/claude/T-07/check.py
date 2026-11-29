"""T-07 acceptance check (fixed seed): candidate_gluon vs smwc.gluon.gluon_amplitude on 200 random generic
one-incoming points, all orderings; then vs the general GLSSW recursion (smwc.colour.gluon_general) on mixed and
surrounding points.  Run: python contrib/claude/T-07/check.py"""
import os, sys, random, itertools, time
sys.path.insert(0, os.path.dirname(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "..", "src"))
from candidate import candidate_gluon
from smwc.kinematics import sample_one_incoming, sample_general, sample_surrounding, momenta
from smwc.gluon import gluon_amplitude
from smwc.colour import gluon_general

rng = random.Random(7)
t0 = time.time()
pts = ords = bad = 0
for k, reps in ((2, 30), (3, 60), (4, 60), (5, 50)):          # n = 3..6, 200 points
    for _ in range(reps):
        lt, n = momenta(sample_one_incoming(k, rng))
        for al in itertools.permutations(range(1, n)):
            ords += 1
            if candidate_gluon((n,) + al, lt) != gluon_amplitude((n,) + al, lt):
                bad += 1; print("MISMATCH", lt, al)
        pts += 1
print(f"one-incoming vs gluon_amplitude: {pts} points, {ords} orderings, {bad} mismatches  [{time.time() - t0:.0f}s]")
pts2 = ords2 = bad2 = 0
for k, reps in ((3, 20), (4, 20), (5, 10)):
    for sampler in (sample_general, sample_surrounding):
        for _ in range(reps):
            lt, n = momenta(sampler(k, rng))
            for al in itertools.permutations(range(1, n)):
                ords2 += 1
                if candidate_gluon((n,) + al, lt) != gluon_general(al, lt):
                    bad2 += 1; print("MISMATCH", lt, al)
            pts2 += 1
print(f"mixed / surrounding vs gluon_general: {pts2} points, {ords2} orderings, {bad2} mismatches  [{time.time() - t0:.0f}s]")
print("PASS" if bad == 0 and bad2 == 0 else "FAIL")
