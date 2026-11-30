# O2 — GLMS's index in every chamber (claims T16, T17)

- **Write-up:** [docs/glms-index.md](../../../docs/glms-index.md). Library code: `src/smwc/webs.py`. Scaled checks: `tools/check_glms_index.py`.
- **Independent review (30 Nov 2026).** An AI agent was given the definitions and the proof, not the repository's `webs` module or the tool. It wrote its own web enumerator and its own implementation of GLMS's rules (`review-checks/`), and reviewed the proof.
  - Verdict: sound with gaps, no counterexample.
  - Its eight issues and how each was fixed are listed in §8 of the write-up. Its logs are `review-checks/log_*.txt`.
- To rerun its checks: `PYTHONPATH=src python contrib/claude/O2/review-checks/run_part1.py` (see the scripts for options).
