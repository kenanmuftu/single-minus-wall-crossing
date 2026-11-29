"""smwc: exact-arithmetic tools for single-minus graviton amplitudes, quivers and wall-crossing.

Modules
  kinematics  brackets, genericity, sampling, chamber labels
  glssw       the GLSSW amplitude (B11) and its Cayley-tree vertices V, Vbar
  ks          Kontsevich-Soibelman / tropical-vertex coefficient (one-incoming kinematics)
  quiver      thin quiver moduli: Harder-Narasimhan point count, Poincare polynomial, pattern counts
  tropical    tropical curve counts and Block-Goettsche refinement
  gluon       single-minus gluon amplitude and the q-deformed double copy
  glms        GLMS decay-chamber closed forms
"""
from .kinematics import br, det, generic, momenta, chamber_label, in_decay_chamber, sample_one_incoming, sample_general
from .glssw import amplitude, vertex
from .ks import ks_coefficient
from .quiver import poincare_polynomial, euler_characteristic, pattern_point_count, stable_tree_count
from .tropical import trop_count, refined_trop_count, qnum
from .gluon import gluon_amplitude, ddm_q
from .glms import glms_index, decay_poincare_polynomial

__version__ = "0.1.0"


def symmetrized(P, t):
    """t^(-deg) * P(t^2): the symmetric (spin-character) normalization of a palindromic polynomial."""
    dim = len(P) - 1
    return sum(c * t ** (2 * i) for i, c in enumerate(P)) / t ** dim
