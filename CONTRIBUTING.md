# Contributing

You don't need to be a physicist. You need to be careful, and to make your work checkable.

## Workflow
1. Pick a card in `TASKS/` and open an issue saying you're on it, so work isn't duplicated.
2. Fork the repo. Put new work in `contrib/<your-handle>/<task-id>/`. Library changes go in `src/smwc/`, with tests.
3. Open a pull request. CI must pass, and the pull request must include:
   - what you claim, in one or two sentences;
   - how to reproduce it: commands, seeds and runtime;
   - which CLAIMS.md entries change, and why the new evidence meets the level (see below);
   - an AI-use note: which tools you used and for what.
4. A maintainer or a second contributor reviews it. Status changes in CLAIMS.md are merged only with that review.

## Standards for evidence
- **Exact arithmetic only:** `int` and `fractions.Fraction`. No floats in identity checks.
- **Generic kinematics.** Use `smwc.kinematics.generic`, or state your own filter.
- **Report everything.** Give seeds, the number of points and the chamber labels covered. Report every mismatch with its exact input; don't drop "weird" points.
- **Candidate formulas** must run through `tools/check_formula.py`. Paste its output, including the `PASS`/`FAIL` line.

## What each status level needs
| Raise to | You must add |
|---|---|
| C1 | A script in `tests/` or `tools/` that checks the claim exactly and runs in CI (keep it under a minute) |
| C2 | Code written **before reading** `src/` (definitions from `docs/` only), agreeing with `data/reference_values.json` and with fresh random points. Say so explicitly in the pull request |
| C3 | A complete proof in `docs/`, and a second contributor's written review of it |
| C4 | A Lean proof that builds with no `sorry`, a clean `#print axioms`, and a statement-audit note mapping `docs/` to the Lean statements |
| C5 | A named expert's review: a public comment, or written permission to quote them |

## Prior-art rule
Before anything is called new, add a dated entry to `PRIOR_ART.md` covering:
- INSPIRE citations of the key papers;
- Google Scholar;
- arXiv keyword searches;
- GitHub code search;
- VibeMathed;
- talks.

The project already wrongly called one result new because it missed a public GitHub database. That is why this rule exists.

## Etiquette
- Be precise and modest: "checked at 200 points" is not "proved", and "proved" is not "new".
- Don't contact the authors of the papers we build on in the project's name without agreement from the maintainer.
- Credit others' work explicitly, including AI-assisted repositories.
- Be kind in review. Criticize claims, not people.
