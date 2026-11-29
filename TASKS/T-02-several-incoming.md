# T-02 — Several incoming gravitons: find the structure

**Kind:** research · **Difficulty:** hard · **Status:** open

## Background
When the plus legs have mixed signs of ω, the lemma L1 fails and the nested terms of GLSSW's B11 survive.
- **Evidence.** The amplitude still equals the tropical count (O1: 46/46 points, n = 4–6).
- **What fails.** It is not the naive quiver Euler characteristic (only 26 of 46 points agree), and it is not V̄ − V either (from n = 5 on).

So the wall-crossing / tropical form seems to persist, but the right algebraic structure is unknown.

## Candidate ideas (not exhaustive)
- **A scattering diagram with incoming lines in all directions.** The Gross–Pandharipande–Siebert setting allows any directions, so compute its coefficient and compare.
- **Attractor-type invariants.** The internal retarded vertices may be attractor-side invariants of sub-blocks, which would make B11 a flow-tree or Coulomb-branch formula (Manschot–Pioline–Sen; Alexandrov–Pioline). Test whether V(blocks) equals an invariant of the block quiver at its attractor stability.
- **Quivers with oriented cycles and a potential.**

## Deliverable
A function `candidate(lt, n)` in `contrib/<handle>/T-02/candidate.py`, plus a short explanation of where it comes from.

## Acceptance (machine-checkable)
```bash
python tools/check_formula.py contrib/<handle>/T-02/candidate.py --region general --n 4 5 6 --points 100
python tools/check_formula.py contrib/<handle>/T-02/candidate.py --region one-incoming --n 4 5 6 --points 100
```
Both must print `PASS`. That gives the candidate C1. A proof (C3) is the follow-up.

## Prior-art notes
Kehoe's root-cone paper treats the general region combinatorially: chamber classification and a five-point formula outside the decay region. Read it first and credit it.
