# T-01 — Independent re-implementation audit

**Kind:** audit · **Difficulty:** easy to medium · **Status:** open

## Goal
Raise confidence in claims L1 and T1–T6 by rebuilding them from the definitions alone. Independent code is the cheapest strong check there is. It's how this project caught its own earlier mistakes.

## Rules
- Don't read `src/` until you have finished. Take the definitions from `docs/quiver-euler-characteristic.md` (Setup) and from the papers.
- Any language is fine. Use exact rational arithmetic.

## Deliverable
`contrib/<handle>/T-01/` containing your code and a `REPORT.md` with:
- which claims you re-implemented;
- the number of points and the chamber labels covered;
- every mismatch, with its exact input.

## Acceptance (machine-checkable)
1. Your code reproduces every row of `data/reference_values.json` for the quantities you implemented.
2. For each claim, at least 200 fresh random generic points agree. A script must regenerate them from a fixed seed.

**Upgrades:** each claim you reproduce gets C2 credit, with your handle in CLAIMS.md.

## Hints
- The trickiest conventions are the bracket sign, `[a b] = a_1 b_0 − a_0 b_1`, and the stability convention, θ(U) < 0 for subrepresentations.
- If you get 0 where we get a positive number, you probably flipped one of them.
