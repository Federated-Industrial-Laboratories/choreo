# Onboarding — inheriting Choreo's code

This is for whoever picks up the source next. It assumes nothing you haven't been told: what
the tree is for, the one idea the whole studio hangs on, where to start reading, a few recipes
for the changes you'll most likely want first, and an honest list of what's rough.

## The source tree

```
src/
  app/
    main.cpp          the loop — window, ImGui docking, and the mode-aware frame loop
  core/               the whole numerical spine — NO UI dependency, so it is tested headless
    vec2.h            a tiny double-precision 2D vector (double, not float: the physics needs it)
    integrate.h/.cpp  Newtonian gravity + the symplectic integrators (Yoshida-4, Verlet) + diagnostics
    curve.h           ChoreographyCurve — the single shared curve q (M samples) and the curve<->state bridge
    action.h/.cpp     the discrete action A_h and its exact Z3-reduced gradient — the discovery engine's core
    minimize.h/.cpp   gradient descent (backtracking line search + COM projection) and the figure-eight seed
    variational.h/.cpp Newton refinement: the state-transition matrix + a damped Gauss-Newton correction
  render/
    renderer.h/.cpp   immediate-mode GL: the curve, the three bodies, fading comet-trails, a 2D camera
  ui/
    panels.h/.cpp     the Dear ImGui panels (Discover, Animation, About), the dock layout, AppState + seams
third_party/imgui/    vendored Dear ImGui (docking branch) — see NOTICE for provenance
test/
  test_integrate.cpp  the symplectic integrator reproduces the canonical figure-eight
  test_action.cpp     the discovery gradient equals a finite difference of the action (the load-bearing gate)
  test_minimize.cpp   a rough loop actually relaxes into the eight
  test_variational.cpp the discovered eight refines to exact (E, L, closure canonical)
docs/
  DESIGN.md           the full design, with the mathematics and the fact-checkable premises
  AUDIT_choreo_pre-flight_2026-07-20.md   the pre-flight correctness audit (signs, constants, conventions)
  RESEARCH/sources.md the primary-source grounding (Moore, Chenciner-Montgomery, Simo, Yoshida)
```

Every file is small enough to read whole and says at the top what it is for. The `core/`
directory is the point of the whole thing; the rest is a studio wrapped around it.

## The one idea: one curve is three bodies, and everything speaks `State`

Two decisions shape the entire codebase.

**One curve is three bodies.** A `ChoreographyCurve` (`core/curve.h`) is `M` samples of a single
closed planar curve `q`, plus the period `T`. The three bodies are not stored separately — body
`i` at time-sample `k` simply *is* `q[(k - i*M/3) mod M]`. So the whole three-body path collapses
into one curve, and discovery has only that one curve's samples to relax. This is what makes the
discovery cheap and is the mathematical soul of a choreography.

**Everything speaks `choreo::State`.** `State` (in `integrate.h`) is the plain instantaneous
state — the three bodies' positions and velocities, twelve numbers. The three stages all meet
there:

- *Discovery* produces a `ChoreographyCurve`, then `curve.state_at(0)` expands it to a `State`.
- *Refinement* (`refine`) takes a `State` and corrects it in place to an exact orbit.
- *Animation* propagates a `State` with the symplectic integrator.

The UI's `setOrbit(app, state, sys, T)` seam takes *any* `State` and animates it. That is why
wiring Newton refinement into the studio was a single function call, and why a future discovery
method (a different seed, the "zoo", a Fourier representation) needs **no** change to the
animator, the camera, or the readouts — it just has to hand `setOrbit` a `State`.

## Where to start reading

1. **`src/app/main.cpp`** — read it first. It is the shape of the program: init window + ImGui,
   then a mode-aware frame loop — in *Discovering* mode it calls `minimize_step` a few times per
   frame (watchable relaxation); in *Animating* mode it calls `yoshida4_step`. Everything else is
   a module this file drives.
2. **`src/core/action.cpp`** — the discovery engine's heart: the discrete action `A_h` and its
   exact reduced gradient. The gradient's signs and the Z3 index reduction are the load-bearing
   correctness; `test_action.cpp` checks the analytic gradient against a finite difference.
3. **`src/core/variational.cpp`** — the refinement: the acceleration Jacobian (`accel_jacobian`),
   the augmented state+STM derivative and RK4 (`deriv`, `rk4`), the choreography residual
   `G(Z) = phi_{T/3}(Z) - S(Z)`, and the damped Gauss-Newton (Levenberg-Marquardt) step. That a
   Newton scheme converges quadratically here is itself the proof its Jacobian is right.
4. **`src/core/integrate.cpp`** — the symplectic core: `accelerations`, `yoshida4_step` (the exact
   Forest-Ruth coefficients), and the energy / angular-momentum / COM diagnostics.

After those four, `renderer.cpp` and `panels.cpp` are straightforward — they read state and draw
it or drive it, and own no numerics you'd have to reason about to change the science.

## Recipe: watch a more dramatic discovery

A clean seed (wobble 0) is already a figure-eight-shaped lemniscate in the right braid class, so it
looks eight-like from the start and the change is subtle. In the **Discover** panel, raise the
**wobble** slider so the seed starts further from a solution — the descent then has visibly more to
do. You can also change **M** (the sample count); it must be a multiple of 3 (an assert in
`curve.h::check()` enforces it). Higher `M` is a finer curve and a slower descent.

## Recipe: refine any orbit to exact

The refinement is not tied to the UI. Given any approximate `choreo::State`,

```cpp
RefineResult r = refine(sys, state, T);   // corrects `state` in place; period fixed at T
```

drives the choreography residual to ~machine precision and returns the before/after residual,
the full-period closure, the energy, and the angular momentum. It is the exact call the "Refine to
exact" button makes (`panels.cpp::refineAndAnimate`). The period is deliberately *fixed* at `T`
so the refined orbit lands on the canonical energy; letting it float (a one-line change in
`variational.cpp`, documented there) finds an exact eight at a slightly different scale.

## Recipe: reach the zoo (the natural next growth)

Discovery is **not** figure-eight-specific — it minimises the action of whatever seed you hand it,
staying in that seed's braid class. `figure_eight_seed` (in `minimize.cpp`) is just one seed (a
Gerono lemniscate). A different closed-curve seed, in a different braid class, will relax to a
different choreography — and because the refinement (the T/3 symmetry condition) and the animator
both speak `State`, neither needs to change. Add a seed generator, offer it in the Discover panel,
and you have begun the zoo. See `DESIGN.md` §1 for the families left out of v1.

## Rough edges / where it could grow

- **Descent alone is only approximate.** Gradient descent lands *near* the eight (it closes to
  ~5e-2); the Newton refinement is what makes it exact (~5e-13). The studio shows both paths
  honestly — *Animate (approximate)* vs *Refine to exact* — so the difference is visible, never
  hidden. If you animate the approximate orbit it will very slowly drift, because it is not quite
  a true orbit; that is real and instructive, not a bug.
- **Only the equal-mass planar figure-eight is built.** The wider zoo, a Fourier-coefficient
  representation, a shape-sphere visualisation, and parameter continuation in the potential
  exponent are all named in `DESIGN.md` but not implemented.
- **Angular momentum is not explicitly pinned.** The refinement's `L` converges to ~machine zero
  from the (near-zero-L) discovered seed, but a slowly-rotating choreography would also satisfy the
  T/3 condition; it is the seed that keeps refinement on the `L = 0` eight. A future refinement of
  a rotating family would want an explicit constraint.
- **Immediate-mode OpenGL.** `renderer.cpp` uses `glBegin`/`glVertex2f` directly — deliberate and
  fine for one curve and three bodies, but not a modern-GL renderer (no vertex buffers or shaders).
- **The gradient descent is unpreconditioned.** It converges in ~900 iterations for the eight,
  which is fast enough to be watchable, but the discrete action is stiff (its kinetic part is a
  discrete Laplacian); a Sobolev/preconditioned gradient would converge far faster for large `M`
  or harder choreographies.
