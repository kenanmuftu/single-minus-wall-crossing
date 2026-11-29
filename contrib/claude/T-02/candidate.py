"""T-02 candidate: the Kontsevich-Soibelman coefficient with incoming lines in ALL directions.

candidate(lt, n) = coefficient of the ray R_{>=0} P in the consistent completion of the n-1 lines R*lt[a] through the
origin (multilinear, Lie bracket [e_u, e_v] = det(u, v) e_{u+v}); see src/smwc/scattering.py.
Theorem 1 of docs/several-incoming.md proves it equals the GLSSW amplitude for every generic configuration.
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "src"))
from smwc.scattering import ks_all_directions


def candidate(lt, n):
    return ks_all_directions([lt[a] for a in range(1, n)])
