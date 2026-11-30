"""smwc: exact-arithmetic tools for single-minus graviton amplitudes, quivers and wall-crossing.

Modules
  kinematics  brackets, genericity, sampling, chamber labels
  glssw       the GLSSW amplitude (B11) and its Cayley-tree vertices V, Vbar
  ks          Kontsevich-Soibelman / tropical-vertex coefficient (one-incoming kinematics)
  quiver      thin quiver moduli: Harder-Narasimhan point count, Poincare polynomial, pattern counts
  tropical    tropical curve counts and Block-Goettsche refinement
  gluon       single-minus gluon amplitude and the q-deformed double copy
  glms        GLMS decay-chamber closed forms
  scattering  scattering diagrams with lines in all directions; local tropical wall functions
  flow        the flow / Coulomb-branch-type structure of B11 (several incoming gravitons)
  ward        GLSSW's Lw_{1+infinity} Ward identity in all kinematics (two halves), soft reachability
  colour      general single-minus gluon amplitude; free (current-algebra) scattering diagram; double copy by naturality
  webs        string webs between D3-branes and GLMS's wall-crossing rules for their matrix-theory index (claim T16)
"""
from .kinematics import (br, det, generic, momenta, chamber_label, in_decay_chamber, sample_one_incoming, sample_general,
                         sample_surrounding)
from .glssw import amplitude, vertex
from .ks import ks_coefficient
from .quiver import poincare_polynomial, euler_characteristic, pattern_point_count, stable_tree_count
from .tropical import trop_count, refined_trop_count, qnum
from .gluon import gluon_amplitude, ddm_q
from .glms import glms_index, decay_poincare_polynomial
from .scattering import ks_all_directions, local_wall_function, half_plane
from .flow import stable_tree_index, vertex_dp, corrections, flow_function, amplitude_resummed
from .ward import ward_terms, ward_halves, soft_adjacent, soft_reachable
from .colour import gluon_general, free_ks, ordered_trop, gluon_flow, dc_image
from .webs import web_count, glms_index as glms_rules_index, perturbed_star, star_like

__version__ = "0.5.0"


def symmetrized(P, t):
    """t^(-deg) * P(t^2): the symmetric (spin-character) normalization of a palindromic polynomial."""
    dim = len(P) - 1
    return sum(c * t ** (2 * i) for i, c in enumerate(P)) / t ** dim
