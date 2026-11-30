import sys, random, time
sys.path.insert(0, '/tmp/t10check')
from core import *
from smwc.kinematics import momenta, sample_one_incoming, sample_general, sample_surrounding, generic
from smwc.glssw import amplitude

rng = random.Random(1)
for k in (3, 4, 5):
    for samp in (sample_one_incoming, sample_general, sample_surrounding):
        v = samp(k, rng)
        t0 = time.time()
        fl = Flow(v)
        M = fl.M()
        lt, n = momenta(v)
        amp = amplitude(lt, n)
        offs = [Fr(rng.randint(-10**6, 10**6), rng.randint(1, 10**3)) for _ in range(k)]
        tr = Trop(v, offs)
        N = tr.N((1 << k) - 1)
        print(k, samp.__name__, v, 'M(1)=', M.ev(1), 'B11=', amp, 'N==M', N == M, 'pal', M.palindromic(), 'half', half_plane(v), '%.2fs' % (time.time() - t0))
