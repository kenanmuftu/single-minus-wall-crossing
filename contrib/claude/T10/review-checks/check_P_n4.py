"""n = 4 detail for Corollary P: at offsets adapted to each tree, which trees are realized?
Claim to test: realized sets are exactly {largest} or {two smaller} (two offset chambers)."""
import sys, random
sys.path.insert(0, '/tmp/t10check')
from core import *
from check_P import adapted_offsets, mult
from smwc.kinematics import sample_one_incoming, sample_general, sample_surrounding
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 41)
ok = tot = 0
for it in range(150):
    v = [sample_one_incoming, sample_general, sample_surrounding][it % 3](3, rng)
    trees = Trop(v, [0, 0, 0]).trees(7)
    ms = [mult(T, v)[0] for T in trees]
    big = ms.index(max(ms))
    for i, T in enumerate(trees):
        for rep in range(3):
            c = [x + Fr(rng.randint(-10 ** 6, 10 ** 6), 10 ** 12) for x in adapted_offsets(T, v, rng)]
            tr = Trop(v, c)
            real = {j for j, U in enumerate(trees) if tr.realize(U)[1] is not None}
            tot += 1
            ok += (real == {big}) if i == big else (real == set(range(3)) - {big})
print('n=4 adapted-offset realizations:', ok, '/', tot)
