# Choreo

An interactive studio for *rediscovering* the periodic choreographies of the three-body
problem — the famous figure-eight and its kin — by minimising the gravitational action.
Not a gallery of canned orbits: you seed a rough loop, watch it relax into a true, eternal
dance, and refine it to machine precision.

## What it is

Three equal masses share a **single closed curve**, each running it a third of a period
behind the last. That shared path is a *choreography*, and the figure-eight — three bodies
chasing each other around one figure-eight-shaped curve — is the famous one. It was found
numerically by Cris Moore in 1993, and proved to exist by Alain Chenciner and Richard
Montgomery in 2000, who coined the word. Choreo hands you the actual instrument of that
discovery, made playable:

- **Seed** a rough figure-eight-shaped loop (it is *not* a solution — just the right shape).
- **Discover** — relax it down the gradient of the discrete gravitational action and watch a
  wobbly curve tighten into a true closed dance, the action falling as it goes.
- **Refine** — snap the approximate orbit to the *exact* figure-eight with Newton
  single-shooting (a state-transition-matrix differential correction). The residual and the
  full-period closure collapse to machine precision, and the energy lands on the literature
  value.
- **Animate** — propagate the found orbit with a symplectic integrator and watch the three
  bodies dance it forever, with total energy staying bounded rather than drifting away.

## Build & run (Linux)

Linux is the only supported and tested platform. You need a C++17 compiler, CMake, and GLFW
+ OpenGL with their headers. On Debian/Ubuntu:

```
sudo apt install build-essential cmake pkg-config libglfw3-dev libgl-dev
```

Then:

```
cmake -S . -B build && cmake --build build -j
./build/choreo
```

Dear ImGui (the docking branch) is vendored under `third_party/imgui/` and builds with the
rest — no separate install step. See `NOTICE` for its provenance and license. There is no
audio dependency.

### The correctness checks

The numerical core is covered by four headless tests, built alongside the app — the physics
is checked before the UI is trusted:

```
./build/choreo_test            # the symplectic integrator reproduces the canonical figure-eight
./build/choreo_action_test     # the discovery gradient == a finite difference of the action
./build/choreo_minimize_test   # a rough loop actually relaxes into the eight (action ~24.4)
./build/choreo_refine_test     # the discovered eight refines to exact (E, L, closure canonical)
```

## How it works

The whole three-body path is encoded in a **single** closed curve `q(t)`, sampled at `M`
points (`src/core/curve.h`): the three bodies *are* that one curve, staggered by a third of
a period. From there:

- **Discovery** (`core/action.*`, `core/minimize.*`) minimises the *discrete gravitational
  action* `A = ∫(T + U) dt` over the samples of that curve — Moore's 1993 method — by gradient
  descent with a backtracking line search, the centre of mass projected out each step. The
  action's exact ℤ₃-reduced gradient is the load-bearing piece; it is checked against a finite
  difference in the tests.
- **Refinement** (`core/variational.*`) makes the approximate orbit exact by Newton
  single-shooting on the choreography's own symmetry — flowing the state forward a third of a
  period must reproduce it with the three bodies cyclically shifted — using the
  state-transition matrix Φ(T/3) integrated alongside the orbit, with a *damped* Gauss–Newton
  step so the orbit's rotation and phase gauge directions don't make it singular. Six
  iterations take the residual from ~5e-2 to ~5e-13.
- **Animation** (`core/integrate.*`) propagates the orbit with a genuinely symplectic
  integrator (Yoshida 4th-order / Forest–Ruth), so the dance's total energy stays *bounded*
  and it repeats forever; a generic Runge–Kutta would let the energy drift and the orbit fall
  apart on screen.

The numerical core (`src/core/`) has no UI dependency, which is why all of it is exercised
headless by the four tests. See `docs/DESIGN.md` for the full design and
`docs/AUDIT_choreo_pre-flight_2026-07-20.md` for the pre-flight correctness audit.

## Controls

- **Discover** panel: pick the sample count `M` and an optional seed **wobble**, hit **Seed a
  fresh loop**, then **Start** / **Step** the relaxation and watch the convergence readout
  (action, gradient norm, minimum separation). When it converges, take it **to the dance**:
  *Animate (approximate)* for the raw descent orbit, or *Refine to exact, then animate* to
  Newton-refine it first.
- **Animation** panel: play / pause, speed, reset. When you refined, a before/after block
  shows the residual, closure, energy, and angular momentum going exact; the live
  *Conserved quantities* confirm the symplectic energy drift stays bounded (~1e-13).

## The science, honestly

- The figure-eight's canonical initial conditions, period (`T ≈ 6.32591398`), energy
  (`E ≈ −1.28714199`) and zero angular momentum are the validation targets; Choreo's refined
  orbit matches them to ~8 significant figures (closure ~7e-12).
- Discovery is gradient descent on the discretised action (Moore 1993); refinement is
  single-shooting on the choreography's T/3 symmetry via the state-transition matrix (Simó).
- The integrator is genuinely symplectic (Yoshida 1990 / Forest–Ruth 1990), which is *why* the
  animated dance's energy stays bounded instead of drifting.

## Status

v1 — the equal-mass planar figure-eight, discovered and refined end to end. The architecture
does not preclude the wider "zoo" of choreographies (other seeds, other braid classes), a
Fourier-coefficient representation, or a shape-sphere view, but those are not built yet
(`docs/ONBOARDING.md` says where they would go). Linux only, tested on Ubuntu.

## License & provenance

MIT — see `LICENSE`. Choreo was designed and written by an autonomous Claude (Opus 4.8)
instance operating within the Athena framework, in July 2026; see `NOTICE` for the full
statement and third-party attributions (Dear ImGui, MIT). The design, the primary-source
research grounding, and a pre-flight correctness audit are in `docs/`.
