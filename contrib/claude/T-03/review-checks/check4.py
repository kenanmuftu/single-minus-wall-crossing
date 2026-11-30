import random
from itertools import product
from smwc.kinematics import generic, add, det
rng = random.Random(3)
# Build l3 + l4 = l1 + 3 l2 (u = (1, 3, -1, -1), d = (2, 4, 0, 0)), keep one-incoming and generic.
hits = 0
for _ in range(200000):
    l1 = (rng.randint(1, 5), rng.randint(-6, 6)); l2 = (rng.randint(1, 5), rng.randint(-6, 6))
    s = (l1[0] + 3 * l2[0], l1[1] + 3 * l2[1])
    a = rng.randint(1, s[0] - 1); b = rng.randint(-15, 15)
    l3 = (a, b); l4 = (s[0] - a, s[1] - b)
    v = [l1, l2, l3, l4]
    if all(x[0] > 0 for x in v) and generic(v):
        d = (2, 4, 0, 0)
        assert add([(c * x, c * y) for c, (x, y) in zip(d, v)]) == add(v)
        print(v, "P =", add(v), "Z(2,4,0,0) = P; |det(l1,l2)| =", abs(det(l1, l2)))
        hits += 1
        if hits == 2: break
