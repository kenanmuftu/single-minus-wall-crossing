"""Example candidate for tools/check_formula.py: the single advanced spanning-tree sum Vbar over the plus legs.

Expected: PASS in the one-incoming region (claim T1), FAIL in the general region (open problem O1).
  python tools/check_formula.py examples/candidate_vbar.py --region one-incoming
  python tools/check_formula.py examples/candidate_vbar.py --region general --n 5
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from smwc.glssw import vertex


def candidate(lt, n):
    return vertex([lt[a] for a in range(1, n)], True)
