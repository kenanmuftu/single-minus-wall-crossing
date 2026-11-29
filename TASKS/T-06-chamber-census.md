# T-06 — Chamber census, cross-checked with the root-cone classification

**Kind:** data · **Difficulty:** medium · **Status:** open

## Goal
For one-incoming kinematics with n = 5 and 6, list every chamber the amplitude actually has, then cross-check against Kehoe's classification.
- A chamber is a region where the amplitude is a single polynomial in the brackets.
- In quiver language, chambers are stability chambers of the thin quiver; walls sit where a subset sum is parallel to P.

## Deliverable
`data/chambers_n5.json` and `data/chambers_n6.json`, produced by a script in `tools/`, listing for each chamber:
- a representative kinematic point;
- its sign data (which subset sums lie above or below P);
- the amplitude polynomial or its Poincaré polynomial at the representative.

## Cross-check
Compare with `data/chamber-certificates.json` in [graviton-root-cones](https://github.com/jimpeebles/graviton-root-cones):
- they report 24 realizable chambers at four blocks and 296 at five;
- their counts cover all energy signs, and ours only one incoming leg, so map one to the other explicitly.

Document agreements and disagreements.

## Acceptance
- The script regenerates the files exactly.
- Every chamber's representative passes T1 and T2 (`tests/` helpers).
- The cross-check is written up in `docs/`.
