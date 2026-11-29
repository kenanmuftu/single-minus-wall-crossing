"""Check a candidate formula against the GLSSW single-minus graviton amplitude, exactly.

Usage:
  python tools/check_formula.py CANDIDATE.py [--region one-incoming|general] [--n 4 5 6] [--points 30] [--seed 1]

CANDIDATE.py must define   candidate(lt, n) -> int or Fraction
  lt : dict leg -> (Fraction, Fraction), legs 1..n-1 plus helicity, leg n minus helicity (lt[n] = -sum)
Kinematics are random, generic, integer-valued, in the chosen region.  Exit code 0 iff every point agrees.
Report the printed summary (including the seed) in your pull request.
"""
import argparse, importlib.util, os, random, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from smwc.kinematics import sample_one_incoming, sample_general, momenta, chamber_label
from smwc.glssw import amplitude


def load(path):
    spec = importlib.util.spec_from_file_location("candidate_module", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if not hasattr(mod, "candidate"):
        sys.exit(f"{path} does not define candidate(lt, n)")
    return mod.candidate


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("candidate")
    ap.add_argument("--region", choices=["one-incoming", "general"], default="one-incoming")
    ap.add_argument("--n", type=int, nargs="+", default=[4, 5, 6])
    ap.add_argument("--points", type=int, default=30)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    cand = load(args.candidate)
    rng = random.Random(args.seed)
    all_ok = True
    for n in args.n:
        ok = bad = 0; t0 = time.time(); shown = 0; chambers = set()
        while ok + bad < args.points:
            v = sample_one_incoming(n - 1, rng) if args.region == "one-incoming" else sample_general(n - 1, rng)
            lt, _ = momenta(v)
            try:
                M = amplitude(lt, n)
            except ZeroDivisionError:
                continue
            if args.region == "one-incoming":
                chambers.add(chamber_label(v))
            got = cand(dict(lt), n)
            if got == M:
                ok += 1
            else:
                bad += 1
                if shown < 3:
                    print(f"  MISMATCH n={n} plus legs={v}: amplitude={M} candidate={got}")
                    shown += 1
        all_ok &= (bad == 0)
        extra = f" | chamber labels seen {sorted(chambers)}" if chambers else ""
        print(f"n={n} region={args.region} seed={args.seed}: {ok}/{ok + bad} agree{extra}  [{time.time() - t0:.1f}s]")
    print("PASS" if all_ok else "FAIL")
    sys.exit(0 if all_ok else 1)


if __name__ == "__main__":
    main()
