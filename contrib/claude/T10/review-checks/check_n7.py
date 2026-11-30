"""Extra: Theorem 3 at n = 7 (k = 6), surrounding and general points."""
import sys, random, time
sys.path.insert(0, '/tmp/t10check')
from core import *
from smwc.kinematics import sample_surrounding, sample_general, momenta
from smwc.glssw import amplitude
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 17)
npts = int(sys.argv[2]) if len(sys.argv) > 2 else 3
t0 = time.time()
ok = 0
for it in range(npts):
    v = (sample_surrounding if it % 2 == 0 else sample_general)(6, rng)
    fl = Flow(v)
    M = fl.M()
    offs = [Fr(rng.randint(-10 ** 5, 10 ** 5), rng.randint(1, 997)) for _ in range(6)]
    N = Trop(v, offs).N((1 << 6) - 1)
    ok += (M == N)
    print('n=7', v, 'M==N', M == N, 'M(1)=', M.ev(1), 'pal', M.palindromic(), '%.1fs' % (time.time() - t0), flush=True)
print('n=7 points', npts, 'agree', ok)
