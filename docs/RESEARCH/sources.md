# Choreo — research provenance

Three primary-source research sweeps grounded this design (2026-07-20). This file records the sources
and the durable, verified facts; the exact formulas and numbers live in `../DESIGN.md`. Every quantitative
claim below was either read from a primary source *or* independently reproduced by direct numerical
integration in the research pass (marked **[verified by integration]**).

## Primary sources
- **Moore 1993** — C. Moore, *Braids in Classical Dynamics*, Phys. Rev. Lett. **70**, 3675 (1993).
  The figure-eight found numerically by relaxing a discretised space-time path down the action gradient
  (a fictional-time gradient flow whose velocity is the Newton residual). **No Fourier series** — that
  attribution is a later-practice conflation.
- **Chenciner & Montgomery 2000** — *A remarkable periodic solution of the three-body problem in the case
  of equal masses*, Annals of Math. **152**, 881 (2000). Existence proof of the eight by action
  minimisation in a symmetry-constrained loop space; coined "choreography". Collision bound
  `A₂ = (3/2)^{2/3}(π/2) = 2.0583255…`; the eight's `A_min = 2.0309938…`.
- **Montgomery 2001** — *A New Solution to the Three-Body Problem*, Notices AMS **48**(5), 471 (2001).
  Clearest plain statement: `L = kinetic + U` (U = positive force function); the ℤ_N choreography
  condition; Palais symmetric criticality; scaling symmetry `xᵢ(t) ↦ λxᵢ(λ^{-3/2}t)`.
- **Fujiwara & Montgomery 2003** — arXiv:math/0308252. Explicit statement that the eight minimises the
  action among `T`-periodic loops with `D₆` (order-12) symmetry.
- **Simó 2000** — *New Families of Solutions in N-Body Problems*, 3rd European Congress of Math. The
  numerical method (discretised path or trig polynomial + trapezoid quadrature + analytic gradient),
  Newton refinement via `G(Z)=Φ(T/N,Z)−S(Z)=0` with the variational Jacobian, gauge fixing, "the zoo".
- **Montgomery, Scholarpedia (2010)** — *N-body choreographies*. Synthesis; strong-force/topological
  class method for collision avoidance; test-path method; Marchal's lemma.
- **Yoshida 1990** — *Construction of higher order symplectic integrators*, Phys. Lett. A **150**, 262.
  The 4th-order composition coefficients (= Forest–Ruth). **[verified by integration]** `Σcᵢ=Σdᵢ=1`,
  4th-order convergence.
- **Šuvakov & Dmitrašinović 2013** — *Three Classes of Newtonian Three-Body Planar Periodic Orbits*,
  Phys. Rev. Lett. **110**, 114301. Table I "zoo" initial conditions (integrator validation targets,
  not all simple choreographies).

## Durable verified facts (the code depends on these)
- Lagrangian sign: `L = T + U`, `U = +Σ Gmᵢmⱼ/rᵢⱼ > 0`. Confirmed across Mont2001/Scholarpedia/CM2000.
- Discrete action gradient reduces to Moore's residual (mass·discrete-acceleration − force).
- Yoshida-4 coefficients (exact, in DESIGN §2.8). **[verified by integration]**
- Variational Jacobian `∂aᵢ/∂xⱼ = Gmⱼ(I − 3d̂d̂ᵀ)/r³`, diagonal by translation invariance.
- Figure-eight ICs / `T = 6.32591398` / `E = −1.2871419917663258` / `L = 0`. **[verified by integration]**
  (state returns to start at the tabulated period; energy conserved to ~13 digits with Yoshida-4).
- Several zoo orbits (butterfly I, moth I/II, yin-yang I, dragonfly) close at their tabulated periods.
  **[verified by integration]**

## Honestly still uncertain (carried into the pre-flight, DESIGN §8)
- Figure-eight **action value ≈ 24.4** is *computed, not primary-cited*; normalisation-dependent. Use
  only as a sanity band, never asserted as literature ground truth.
- Period's last digits verified to ~6 sig figs by integration, not all 9; the Newton corrector confirms.
- Simó eq. (3) printed as `L = K − U` — judged a typo/notation-local artefact; correct Lagrangian is
  `T + U` (cross-checked against three other sources). Confirm in pre-flight.
- `D₆` vs `D₁₂` labelling — same order-12 group, two naming conventions; state `|group| = 12` in code.
- Whether the eight is also a minimum of the *free* (unsymmetrised) action is subtler than the
  symmetry-constrained claim — do NOT claim "global/free minimum".
