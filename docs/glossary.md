# Glossary for newcomers

Plain-language meanings of the words used in this project. For precise definitions, use the papers and `docs/quiver-euler-characteristic.md`.

## Physics
- **Scattering amplitude.** A number (or function) that gives the probability of a particle collision outcome. Here it is gravitons colliding, at "tree level", meaning the classical, lowest-order approximation.
- **Helicity (plus / minus).** A graviton's spin direction along its motion. "Single-minus" means exactly one minus graviton.
- **Half-collinear / Klein-space kinematics.** A special momentum configuration, in a spacetime signature with two time directions, where these amplitudes are nonzero.
  - Each graviton is described by a 2-vector λ̃ = (ω, ω z̃).
  - The bracket of two gravitons is [ab] = ω_a ω_b (z̃_a − z̃_b).
- **One incoming / decay kinematics.** One graviton comes in (the minus one, carrying −P) and the others go out (ω > 0).
- **Several incoming.** Some plus-helicity gravitons also come in (ω < 0).
  - **Half-plane configuration.** All plus-helicity λ̃'s lie on one side of a line through the origin. The amplitude only sees brackets, which are unchanged by rotations, so this is one-incoming kinematics in disguise.
  - **Surrounding configuration.** The λ̃'s point all around the origin. This is the genuinely new case.
- **Chamber.** A region of kinematic space where the amplitude is a single polynomial. **Walls** separate chambers.
- **BPS index.** A protected count of special states in a quantum theory. GLMS relate the amplitude to one such count in matrix theory.
- **Wall-crossing.** The rule for how such counts jump across walls. The Kontsevich–Soibelman (KS) formula is the general version.

- **w₁₊∞ / Lw₁₊∞.** The symmetry algebra of self-dual gravity: area-preserving transformations of a plane ("w₁₊∞"), varying over the celestial sphere ("L", loop). Its generators are the infinite tower of soft graviton theorems.
- **Ward identity (soft).** An equation that builds an amplitude with one extra very low-energy ("soft") graviton from amplitudes without it.

## Mathematics
- **Quiver.** A set of dots joined by arrows. Here there is one dot per outgoing graviton, with |[ij]| arrows between dots i and j.
- **Thin representation.** A number attached to every arrow. Rescaling at the dots counts as the same representation.
- **Stability.** A rule (θ) that keeps only "balanced" representations. Changing θ across a wall changes which ones survive, which is exactly wall-crossing.
- **Moduli space M_Q.** The geometric space of stable representations.
- **Euler characteristic χ.** A topological count of a space. For M_Q it equals the number of stable spanning trees, weighted by arrow counts.
- **Poincaré polynomial P(q).** A refinement of χ that records more of the shape of the space, with P(1) = χ. For M_Q it is also the number of points over a finite field with q elements.
- **Spanning tree.** A set of edges connecting all the dots with no loops.
- **Tropical curve.** A piecewise-linear "skeleton" of a curve. Counting them with Mikhalkin multiplicities reproduces wall-crossing coefficients (Gross–Pandharipande–Siebert).
- **Scattering diagram.** Lines and rays in the plane, each carrying an algebra element. It is **consistent** if going once around any point multiplies to the identity. Adding the rays that make a set of lines consistent is called the **consistent completion**; its coefficients are the wall-crossing coefficients.
- **Attractor point.** For a class S, the stability where bound states of S are least favoured (here θ₋ = −[·, P_S]). Invariants there are the "building blocks" from which all others follow. The opposite stability θ₊ is where GLSSW's advanced vertex V̄ lives.
- **Flow tree / Coulomb branch formula.** Formulas (Alexandrov–Pioline; Manschot–Pioline–Sen) that build invariants at any stability from attractor-point data plus universal tree sums. GLSSW's nested formula turns out to be one of these.
- **Double copy.** The idea that gravity amplitudes are built from products of gluon amplitudes. "q-deformed" means numbers are replaced by quantum integers [m]_q = 1 + q + … + q^(m−1).

## Verification
- **Exact arithmetic.** Whole numbers and fractions only, never decimals, so that "equal" means exactly equal.
- **Lean.** A proof assistant: a program that checks every step of a mathematical proof.
