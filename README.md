# Single-minus graviton amplitudes, quivers and wall-crossing

An open, **verification-first** collaboration. Anyone, with or without an AI assistant, can contribute progress that a machine can check.

> **Status: working draft. Not reviewed by a human expert.** Read [CLAIMS.md](CLAIMS.md) before citing anything here.

## The question
Single-minus graviton tree amplitudes have one negative-helicity graviton and the rest positive. They were long believed to vanish.
- Guevara, Lupsasca, Skinner, Strominger and Weil ("GLSSW", [arXiv:2603.04330](https://arxiv.org/abs/2603.04330)) showed they are nonzero in half-collinear (Klein-space) kinematics and gave an explicit formula.
- Guevara, Lupsasca, Maldacena and Strominger ("GLMS", [arXiv:2608.25239](https://arxiv.org/abs/2608.25239)) matched them to a BPS index from matrix theory in one region of kinematic space and expect the match to hold everywhere.

**What this repository adds.** First, one incoming graviton, every chamber, any number of gravitons:
- the amplitude is a single sum over spanning trees;
- that sum is the Euler characteristic of a moduli space of quiver representations, with one node per positive-helicity graviton and |[ij]| arrows between nodes i and j;
- so, by known theorems (Reineke; Gross–Pandharipande–Siebert), it is a Kontsevich–Soibelman wall-crossing coefficient and a tropical curve count;
- it is strictly positive;
- in GLMS's region it reproduces their index, and we prove a refined version of it.

Second, **several incoming gravitons** (any signs of ω, every chamber):
- the amplitude is still a tropical count, and a wall-crossing coefficient, now for lines pointing in all directions;
- GLSSW's nested formula is a flow / Coulomb-branch-type decomposition, valid at every stability;
- whenever the plus-helicity momenta lie in a half-plane, everything reduces to the one-incoming case;
- the refined version (B11 with symmetrized point counts of the same quiver moduli) is the Block–Göttsche refined tropical count in every configuration (T10, now proved);
- M_n ≥ 1 everywhere: every binary tree can be realized as a tropical curve by moving the lines, and the count does not depend on the lines, so M_n is at least each tree's product of vertex brackets (T18).

Third, **the Lw₁₊∞ connection** ([docs/lw-infinity.md](docs/lw-infinity.md)):
- the Lie algebra of our wall-crossing formula is the Poisson algebra of plane waves on one twistor fibre, which we read as the half-collinear restriction of Lw₁₊∞ (an interpretation);
- GLSSW's Lw₁₊∞ Ward identity, which they assumed and checked in the decay region, holds for the amplitude itself, for a soft leg, in every chamber. Its two-halves form was already implicit in GLSSW's decay-region proof and was derived by GLMS for their matrix-theory index (their §7); our proof is the tropical version of their string-web argument;
- along straight soft paths, their soft bootstrap does not reach every chamber (numerically), but wall-crossing consistency determines the amplitude everywhere.

Fourth, **gluons** ([docs/gluons.md](docs/gluons.md)):
- put a free "colour" letter on each gluon and run the same wall-crossing in the free current algebra; the coefficient of each word is a colour-ordered single-minus gluon amplitude, in every chamber (T13). Each amplitude is therefore an ordered tropical count (task T-07, `contrib/claude/T-07/`);
- wall-crossing is functorial in the Lie algebra: mapping colour to kinematics (the Poisson algebra) gives the graviton amplitude, i.e. the DDM double copy in every chamber (T14; the double copy itself is Serrani–Skvortsov's), and mapping to the quantum torus gives the refined amplitude (T15).

Fifth, **GLMS's matrix-theory index** ([docs/glms-index.md](docs/glms-index.md)):
- in the frame where the BPS phase is 0, GLMS's string webs between D3-branes are exactly our tropical curves, with each incoming end starting at its D3-brane;
- computed by GLMS's own wall-crossing rules, their index equals the amplitude at their "star" configuration in every chamber, for any signs of ω (T16). This is conditional on those rules, which GLMS assume but do not derive. A path that moves only the minus-leg D3-brane keeps every constituent primitive, so no assumption about composite charges is needed;
- as a function of where the minus-leg D3-brane sits, the index is our flow decomposition (T9), with the attractor point as the empty side;
- with the refined (motivic) rule it is the refined amplitude (T17).

**Expert note.** A 12-page LaTeX summary of all five parts (gravitons, gluons and GLMS's index), with statements, proofs (some sketched) and the verification record: [docs/note/single-minus-note.pdf](docs/note/single-minus-note.pdf), source alongside. It has not been reviewed by a human expert.

**Open.** Formal proofs; the physics behind GLMS's wall-crossing rules for their 1+1-dimensional problem; the index at arbitrary D3 positions (O6). Write-ups: [docs/quiver-euler-characteristic.md](docs/quiver-euler-characteristic.md) (one incoming) and [docs/several-incoming.md](docs/several-incoming.md) (all kinematics). New to the area? Start with [docs/glossary.md](docs/glossary.md).

## Ground rules: why "verification-first"
Generating claims with AI is cheap; checking that they are true and new is the hard part. So:
1. Every claim lives in [CLAIMS.md](CLAIMS.md) with an explicit status, from C0 (conjecture) to C5 (expert-reviewed).
2. Numerical evidence uses exact arithmetic and a script anyone can rerun. CI reruns it on every change.
3. Nothing is called new until [PRIOR_ART.md](PRIOR_ART.md) records a search covering papers, citations, GitHub and talks.
4. AI use is disclosed. Humans are responsible for what they submit.
5. Human experts are the final gate. Please don't contact paper authors on the project's behalf without the maintainer's agreement.

## Quick start
Python 3.10 or newer, standard library only.
```bash
python -m unittest discover -s tests -v          # checks every numerical claim (a few seconds)
python tools/check_formula.py examples/candidate_vbar.py --region one-incoming
python tools/check_formula.py examples/candidate_vbar.py --region surrounding --n 5   # fails: V̄ is not the answer there
python tools/check_formula.py contrib/claude/T-02/candidate.py --region surrounding --n 4 5 6   # passes (T-02)
```

## Contribute
Pick a task, read [CONTRIBUTING.md](CONTRIBUTING.md), and open an issue to claim it.

| Task | What | Kind |
|---|---|---|
| [T-01](TASKS/T-01-independent-audit.md) | Re-implement the claims from the definitions only | audit |
| [T-02](TASKS/T-02-several-incoming.md) | Several incoming gravitons: find the structure (**solved**; review wanted) | research |
| [T-03](TASKS/T-03-q-double-copy.md) | Prove the q-deformed double copy equals the Poincaré polynomial (**solved**) | proof |
| [T-04](TASKS/T-04-lean.md) | Lean: finish the graph-theoretic steps (arithmetic core done) | formal |
| [T-05](TASKS/T-05-prior-art.md) | Prior-art audit | literature |
| [T-06](TASKS/T-06-chamber-census.md) | Chamber census, cross-checked with the root-cone classification | data |
| [T-07](TASKS/T-07-gluons.md) | Gluon analogue | research |

## Layout
- `src/smwc/` — library:
  - `kinematics` — kinematics, brackets, sampling;
  - `glssw` — the GLSSW amplitude and its vertices;
  - `ks` — Kontsevich–Soibelman coefficient;
  - `quiver` — quiver moduli invariants;
  - `tropical` — tropical counts;
  - `gluon` — gluon amplitude and q-deformed double copy;
  - `glms` — GLMS closed forms;
  - `scattering` — scattering diagrams with lines in all directions, local tropical wall functions;
  - `flow` — the flow / Coulomb-branch structure of the amplitude, and a fast resummed amplitude;
  - `ward` — GLSSW's Lw₁₊∞ Ward identity in all kinematics, and soft reachability;
  - `colour` — the general single-minus gluon amplitude and the free (current-algebra) scattering diagram.
- `tests/` — one check per claim in CLAIMS.md.
- `tools/check_formula.py` — tests any candidate formula against the amplitude.
- `tools/check_gluons.py` — scaled checks of the gluon claims T13–T15.
- `tools/make_reference_values.py` and `data/reference_values.json` — exact reference values for independent implementations.
- `docs/` — write-ups, glossary, and `docs/note/` (the LaTeX expert note).
- `contrib/` — task deliverables (e.g. `contrib/claude/T-02/`).
- `lean/` — Lean proofs of the arithmetic core of the lemma and of the stability criterion, built in CI with no `sorry` (task T-04 continues).
- `TASKS/` — task cards.

## Credits and prior art
- **Amplitude and conjecture.** The amplitude formula is from GLSSW, and the index conjecture from GLMS.
- **Root cones.** J. Kehoe's root-cone paper ([github.com/jimpeebles/graviton-root-cones](https://github.com/jimpeebles/graviton-root-cones)) already writes the vertices as spanning-tree sums with a positive-flow condition.
- **Mathematics.** Reineke, Weist, Gross–Pandharipande–Siebert, Kontsevich–Soibelman, Block–Göttsche, Bousseau, Filippini–Stoppa, Manschot–Pioline–Sen, Gross–Hacking–Keel–Kontsevich.

Details are in [PRIOR_ART.md](PRIOR_ART.md).

## AI disclosure
The initial code and write-up were produced by Claude (Anthropic) at the direction of [kenanmuftu](https://github.com/kenanmuftu). A separate Claude agent then re-derived the main claims with its own code. The same was done for the several-incoming results (T7–T9), and that agent also reviewed the proof. No AI system is listed as an author.

## License
MIT for code ([LICENSE](LICENSE)) and CC BY 4.0 for text ([LICENSE-DOCS.md](LICENSE-DOCS.md)).
