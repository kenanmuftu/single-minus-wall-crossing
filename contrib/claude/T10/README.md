# T10 — refined amplitude = Block–Göttsche count (Theorem 3)

- **Proof:** [docs/several-incoming.md](../../../docs/several-incoming.md), section "Refined version".
- **Independent review (30 Nov 2026).** An AI agent was given the definitions and the proof but not the repository's refined code (`flow.py`, `scattering.py`, `tropical.py`, tests). It wrote its own implementation (`review-checks/core.py`) and refereed the proof.
  - Verdict: sound, with minor gaps. Each gap is fixed in the proof and listed in its "Checks" remark.
  - Its numbers, with no failure anywhere: Lemma R2 at 3,000 crossings, plus the near-wall equivalence checked pattern by pattern (1,899,840 checks); Proposition R4 at 7,694 points; Theorem 3 at 450 points (n = 4–7).
- **To rerun its checks:** `PYTHONPATH=src python contrib/claude/T10/review-checks/check_T3.py`. The scripts use python-flint.
