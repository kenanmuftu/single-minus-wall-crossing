import random
from itertools import product
from smwc.kinematics import sample_one_incoming, generic, add, det
rng = random.Random(1)
found = 0
for _ in range(20000):
    v = sample_one_incoming(4, rng, 1, 6)
    P = add(v)
    for d in product(range(4), repeat=4):
        if d == (1, 1, 1, 1) or sum(d) == 0: continue
        if add([(c * a, c * b) for c, (a, b) in zip(d, v)]) == P:
            supp = [i for i in range(4) if d[i]]
            # support on two legs with |det| >= 2 gives a Kronecker K_m with nonzero DT in many dims
            m = abs(det(v[supp[0]], v[supp[1]])) if len(supp) == 2 else None
            print(v, "P =", P, "d =", d, "2-leg |det| =", m)
            found += 1
            break
    if found >= 3: break
