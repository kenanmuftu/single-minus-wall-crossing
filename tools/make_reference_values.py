"""Reference ("golden") values, so independent implementations can be compared without importing smwc.

  python tools/make_reference_values.py           # writes data/reference_values.json
  python tools/make_reference_values.py --check   # recomputes and compares with the stored file
All numbers are exact (rationals written as strings "p/q" or integers).
"""
import json, os, random, sys
from fractions import Fraction as F
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "src"))
from smwc.kinematics import sample_one_incoming, sample_general, momenta, chamber_label
from smwc.glssw import amplitude, vertex
from smwc.quiver import euler_characteristic, poincare_polynomial
from smwc.ks import ks_coefficient
from smwc.tropical import trop_count
from smwc.kinematics import sample_surrounding
from smwc.scattering import ks_all_directions
from smwc.flow import corrections

OUT = os.path.join(ROOT, "data", "reference_values.json")


def s(x):
    return str(x)


def build():
    rng = random.Random(2026)
    rows = []
    for n, reps in [(4, 8), (5, 8), (6, 4)]:
        for _ in range(reps):
            v = sample_one_incoming(n - 1, rng, 1, 9)
            lt, _ = momenta(v)
            rows.append(dict(region="one-incoming", n=n, plus_legs=v, chamber_label=chamber_label(v),
                             amplitude=s(amplitude(lt, n)), Vbar=s(vertex([lt[a] for a in range(1, n)], True)),
                             euler_characteristic=euler_characteristic(v), poincare_polynomial=poincare_polynomial(v),
                             ks_coefficient=s(ks_coefficient(v))))
    for n, reps in [(4, 4), (5, 3)]:
        for _ in range(reps):
            v = sample_general(n - 1, rng)
            lt, _ = momenta(v)
            offs = {a: F(rng.randint(-10 ** 5, 10 ** 5), 101) for a in range(1, n)}
            rows.append(dict(region="general", n=n, plus_legs=v, amplitude=s(amplitude(lt, n)),
                             tropical_count=s(trop_count(lt, n, offs)[0]),
                             Vbar=s(vertex([lt[a] for a in range(1, n)], True)),
                             V=s(vertex([lt[a] for a in range(1, n)], False))))
    for n, reps in [(4, 4), (5, 3), (6, 2)]:             # several incoming, genuinely new (not in any half-plane)
        for _ in range(reps):
            v = sample_surrounding(n - 1, rng)
            lt, _ = momenta(v)
            offs = {a: F(rng.randint(-10 ** 5, 10 ** 5), 101) for a in range(1, n)}
            rows.append(dict(region="surrounding", n=n, plus_legs=v, amplitude=s(amplitude(lt, n)),
                             ks_all_directions=s(ks_all_directions(v)),
                             tropical_count=s(trop_count(lt, n, offs)[0]),
                             Vbar=s(vertex([lt[a] for a in range(1, n)], True)),
                             V=s(vertex([lt[a] for a in range(1, n)], False)),
                             correction_A_all_legs=s(corrections(v)(frozenset(range(n - 1))))))
    return dict(conventions="lt_a=(N_a, m_a) for plus legs 1..n-1, lt_n=-sum; bracket [a b]=a_1 b_0 - a_0 b_1; "
                            "see src/smwc/kinematics.py", rows=rows)


if __name__ == "__main__":
    data = build()
    if "--check" in sys.argv:
        stored = json.load(open(OUT))
        fresh = json.loads(json.dumps(data))
        if stored != fresh:
            sys.exit("reference values differ from a fresh computation")
        print(f"reference values reproduced ({len(data['rows'])} rows)")
    else:
        json.dump(data, open(OUT, "w"), indent=1)
        print(f"wrote {OUT} ({len(data['rows'])} rows)")
