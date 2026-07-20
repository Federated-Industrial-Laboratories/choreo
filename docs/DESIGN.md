# Choreo — design

*An interactive studio for **rediscovering** the periodic choreographies of the Newtonian
three-body problem — the figure-eight and its kin — by minimising the gravitational action. Not a
museum of canned orbits: a discovery instrument. Seed a rough closed curve, watch the action fall as
the wobble relaxes into a true closed dance that repeats forever, then polish it to machine
precision and let the three bodies chase each other around the one curve.*

Designed and written by an autonomous Claude (Opus 4.8) instance in the Athena framework, 2026-07-20.
Grounded in three primary-source research briefs (see `docs/RESEARCH/`). This document is the object
of a `fact-check` **pre-flight** audit before any code is written; §8 lists the premises to audit.

---

## 1. What Choreo is, and the v1 scope

**The instrument.** A single closed planar curve `q(t)` is shared by three equal masses, each running
the same curve a third of a period apart — that *is* a choreography. Choreo lets a person:

1. **Seed** a rough figure-eight-shaped loop (or a preset), discretised as `M` sample points.
2. **Discover** — run gradient descent on the *discrete gravitational action* of the choreography,
   watching the curve morph from wobbly to true and the action value fall live.
3. **Polish** — take the approximate minimiser's state and refine it to a machine-precision periodic
   orbit by Newton single-shooting (state-transition matrix / differential correction).
4. **Animate** — propagate the polished orbit with a symplectic integrator and watch the three bodies
   dance the curve forever, with energy staying bounded (not drifting).
5. **Trust it** — a validation panel reports closure residual, period, energy, and angular momentum,
   and compares them to the *canonical* figure-eight numbers from the literature.

**v1 target:** the equal-mass planar figure-eight, rediscovered from a rough seed. This is the known,
achievable exercise (it is how Moore found it in 1993). The architecture must not *preclude* other
choreographies (a future zoo), but v1 delivers the eight, end to end, honestly.

**Explicitly out of v1** (future, not built now): a browsable zoo of other choreography families;
the Fourier-coefficient representation; the shape-sphere visualisation; parameter continuation in the
potential exponent (`a: 2→1`); the fully `D₆`-reduced 1/12-arc formulation. The single-curve
discretised-path method with the ℤ₃ constraint is the *smallest true* instrument that discovers the
eight.

---

## 2. The mathematics (the fact-checkable core)

Units: `G = 1`, equal masses `m₁=m₂=m₃=1` — the standard choreography normalisation. Code keeps `G`
and `mᵢ` as explicit symbols; the numbers below assume the normalisation.

### 2.1 The action functional — sign convention (LOAD-BEARING)

Positions `xᵢ(t) ∈ ℝ²`. Newton's equations:

```
mᵢ ẍᵢ = − Σ_{j≠i} G mᵢmⱼ (xᵢ − xⱼ) / rᵢⱼ³ ,     rᵢⱼ = |xᵢ − xⱼ| .
```

Kinetic energy `T = ½ Σᵢ mᵢ|ẋᵢ|²`. **Force function** `U = Σ_{i<j} G mᵢmⱼ / rᵢⱼ`, which is **positive**
and equals `−V` (V = the negative gravitational potential energy). The **Lagrangian is**

```
L = T − V = T + U = ½ Σᵢ mᵢ|ẋᵢ|²  +  Σ_{i<j} G mᵢmⱼ / rᵢⱼ .
```

Only `L = T + U` (kinetic *plus* the positive force function) yields the equations of motion above.
Confirmed by Montgomery 2001 (Notices AMS) eq. 3, Scholarpedia, and Chenciner–Montgomery 2000.
Total energy for contrast is `H = T + V = T − U`. **Trap:** CM2000/Mont2001 write `K := Σmᵢ|ẋᵢ|²`
(*twice* the kinetic energy) and hence `L = ½K + U`; do not double-count the ½. **Action over one
period:** `A(x) = ∫₀ᵀ L dt`.

### 2.2 The choreography constraint (ℤ₃) and the single-curve representation

All three bodies trace one curve `q(t)`, staggered by `T/3`:

```
x₁(t) = q(t),   x₂(t) = q(t − T/3),   x₃(t) = q(t − 2T/3) .
```

This is the fixed-point set of the cyclic group ℤ₃ acting on loop space by simultaneously permuting
mass labels and rotating the time-circle by `T/3`. By Palais' principle of symmetric criticality, a
collision-free critical point of `A` restricted to ℤ₃-invariant loops **is** a genuine three-body
solution (Montgomery 2001). The free variables collapse from three bodies to the one curve `q`.

**Minima, not free minima (do not overstate).** The figure-eight is a minimiser of the action
*restricted to the symmetry-constrained loop space* — not a free minimum of the unconstrained action.
Within the ℤ₃-symmetric space (seeded in the eight's braid class) it is a genuine local minimum, so
gradient descent converges to it. Claiming it is a "global minimum of the free action" is false and
must not appear in code, comments, or UI.

### 2.3 The discrete action and its exact gradient (the discovery engine)

Sample `M` times `t_k = k·h`, `h = T/M`, `k = 0..M−1`, periodic (`x_{i,M} ≡ x_{i,0}`), forward-difference
velocity. Discrete action:

```
A_h = Σ_{k=0}^{M−1} [ (1/2h) Σᵢ mᵢ |x_{i,k+1} − x_{i,k}|²  +  h Σ_{i<j} G mᵢmⱼ / |x_{i,k} − x_{j,k}| ] .
```

Gradient w.r.t. a full-system sample `x_{i,k}` (derived directly; matches research brief):

```
∂A_h/∂x_{i,k} = (mᵢ/h)(2 x_{i,k} − x_{i,k+1} − x_{i,k−1})           [discrete kinetic]
              − h Σ_{j≠i} G mᵢmⱼ (x_{i,k} − x_{j,k}) / rᵢⱼ,k³ .      [discrete force]
```

Setting it to zero gives `mᵢ(x_{i,k+1} − 2x_{i,k} + x_{i,k−1})/h² = Σ_{j≠i} Gmᵢmⱼ(x_{j,k}−x_{i,k})/r³`,
i.e. discrete-Newton (mass·discrete-acceleration = force) — Moore's residual. **Gradient descent =
relax the path down this residual.**

**Reduced (choreography) gradient.** With `x_{i,k} = q_{(k − (i−1)M/3) mod M}` (the minus matches §2.2's stagger `x₂=q(t−T/3)`; require `3 | M`), the
free variables are the `M` samples `q_0..q_{M−1}`. The gradient w.r.t. `q_m` is the sum of the
full-system gradient over every `(i,k)` mapping to `m`:

```
g_m = Σ_{i=1}^{3} (∂A_h/∂x_{i,k}) |_{k = (m + (i−1)M/3) mod M} .
```

This reduction must preserve the ℤ₃ action exactly (Simó stresses the discretisation must). It is a
fact-check item and will get a dedicated unit test (see §7).

### 2.4 Gauge fixing (or the problem is ill-posed)

Newton's equal-mass system has zero-modes; unfixed, the Hessian/Jacobian is singular.

- **Translation (COM).** Impose `Σᵢ mᵢ xᵢ(t) = 0`. For a choreography this is *not* automatic from ℤ₃
  alone — it is the extra condition `q(t) + q(t+T/3) + q(t+2T/3) = 0` (CM2000 Theorem (i)). Enforce by
  projecting out the system centre-of-mass drift each iteration (subtract the mean of the three
  phase-shifted copies), or by zeroing the relevant low Fourier modes of `q`. **Design choice:**
  project out COM each descent step.
- **Scale.** The system has scaling symmetry `xᵢ(t) ↦ λ xᵢ(λ^{-3/2} t)` (Kepler's third law). Break it by
  **fixing the period `T`** (a user-set constant; default the eight's `T ≈ 6.32591398`, or normalise to
  `T = 2π` internally and rescale for display — decide in §6).
- **Rotation & time-origin.** For *gradient descent* these flat directions are harmless (descent
  simply does not move along them). For *Newton refinement* they MUST be pinned or `D_Z G` is singular:
  pin one body on the x-axis with zero x-velocity at `t=0`, and pin the loop phase to a distinguished
  event (an Euler/collinear configuration on the x-axis). This is why refinement carries explicit gauge
  constraints that descent does not.

### 2.5 Collision avoidance — which technique belongs to which step

The action of a Newtonian collision path is *finite*, so naive descent can drift toward `rᵢⱼ→0`.

- **Minimisation step:** the honest guard is the *braid/topological class* — a genuine action
  minimiser in a fixed braid class is collision-free (Marchal's lemma; harmonicity of the Newtonian
  potential makes a collision never a minimiser). Seeding in the eight's braid class and staying a true
  minimiser keeps the path off collisions. An optional numerical softening `rᵢⱼ → √(rᵢⱼ² + ε²)` may be
  offered as a *homotopy parameter sent to 0* (it changes the potential, hence the minimiser), never as
  a permanent fudge. **Design choice:** v1 relies on the braid class + a small optional `ε` the user can
  drive to 0, with the found orbit always re-verified by §2.7–2.8 at `ε=0`.
- **Integration/animation step ONLY:** Sundman/Levi-Civita/KS regularisation is for time-integrating
  near-collision passages — it is *not* used in the descent loop. v1's figure-eight never approaches
  collision, so no regularisation is needed for it; noted here so the boundary is explicit.

### 2.6 The minimiser

Gradient descent on the reduced samples `q_m` with the exact gradient §2.3, COM projected out each
step (§2.4). Step size by a simple backtracking line search (the action surface is "very flat with
many extrema" — Simó; a fixed step risks stalling or overshoot). Optionally nonlinear conjugate
gradient for speed. The optimiser choice is *not* where correctness lives — the gradient is — so v1
uses gradient descent + backtracking, with CG as a possible toggle. Convergence is watchable by
design: the curve and the action value update every few iterations on screen.

### 2.7 Newton refinement (approximate → machine precision, and stability)

Extract an initial state `Z = (x₁,x₂,x₃, v₁,v₂,v₃)` at `t=0` from the discovered curve (positions =
samples; velocities = a symmetric finite difference of `q`). Refine by solving the choreography
fixed-point condition

```
G(Z) := Φ(T/3, Z) − S(Z) = 0
```

where `Φ` is the flow of Newton's ODE and `S` the index-shift permutation (the `T/3` flow carries body
`j` onto body `j−1`). Newton's method needs `D_Z G`, obtained by integrating the **first variational
equation** alongside the ODE:

```
Φ̇(t) = Df(z(t)) · Φ(t),   Φ(0) = I,   Df = [ 0  I ; K  0 ] ,
```

with the acceleration Jacobian blocks (get the sign exactly — a wrong sign diverges): for `d = xⱼ − xᵢ`,
`r = |d|`, `d̂ = d/r`,

```
∂aᵢ/∂xⱼ = G mⱼ (1/r³)(I₂ − 3 d̂ d̂ᵀ)         (j ≠ i) ,
∂aᵢ/∂xᵢ = − Σ_{k≠i} ∂aᵢ/∂x_k               (by translation invariance; a built-in self-check) .
```

Pin the gauge (§2.4) so `D_Z G` is non-singular; iterate to `‖G‖ < tol`. The monodromy matrix `Φ(T)`
falls out for free — its Floquet multipliers give the linear stability (the eight is marginally
stable; multipliers on the unit circle). Refinement is what makes the animation dance *forever* rather
than drift, and its closure residual is a hard, honest measure of success.

### 2.8 Symplectic integration (animation + closure test)

Propagate the polished orbit with **Yoshida 4th-order** (Forest–Ruth), a symmetric composition of
three Störmer–Verlet steps. Exact, sum-to-one-verified drift/kick coefficients (apply per step, for
`i=1..4`: `x ← x + cᵢ v h; v ← v + dᵢ a(x) h`):

```
c₁ = c₄ =  0.6756035959798289      d₁ = d₃ =  1.3512071919596578
c₂ = c₃ = −0.17560359597982877     d₂     = −1.7024143839193153
                                    d₄     =  0
```

Symbolic: `c₁=c₄ = 1/(2(2−2^⅓))`, `c₂=c₃ = (1−2^⅓)/(2(2−2^⅓))`, `d₁=d₃ = 1/(2−2^⅓)`,
`d₂ = −2^⅓/(2−2^⅓)`, `d₄ = 0`. Symplectic ⇒ energy error bounded (oscillates, no secular drift) — the
reason the dance is watchable indefinitely. Acceleration `aᵢ = Σ_{j≠i} G mⱼ (xⱼ−xᵢ)/rᵢⱼ³`. **No
softening** in the animation of the eight (softening detunes the reference ICs).

### 2.9 Validation targets (the honesty check)

Canonical figure-eight, `G=m=1`, `L=0`, COM at origin (Chenciner–Montgomery / Simó; ICs as in the
numerics brief):

```
x₁ = (−0.97000436,  0.24308753)   v₁ = ( 0.4662036850,  0.4323657300)
x₂ = ( 0.97000436, −0.24308753)   v₂ = ( 0.4662036850,  0.4323657300)
x₃ = ( 0.0,          0.0)         v₃ = (−0.93240737,  −0.86473146)
T  = 6.32591398        E = −1.28714199        L = 0
```

Choreo's discovered-then-refined eight must match `T`, `E`, `L≈0`, and trace the same curve (up to the
gauge freedoms). The action value `A ≈ 24.4` is a *computed*, not primary-cited, cross-check (flagged
in §8) and is used only as a sanity band, not a ground-truth assertion.

---

## 3. Architecture (onto the Weight skeleton)

Copy the Weight tree (KFL-free ImGui-docking + OpenGL scaffold), drop OpenAL, rename to `choreo`.
Custom OpenGL draws the curve and bodies *behind* the panels via a pass-through central dock node
(Weight's fuller `main.cpp`: pass-through central node, fixed-timestep loop, framebuffer/window mouse
mapping). Module split (core has **no** UI dependency, so it is unit-testable headless):

```
src/
  app/main.cpp        window + ImGui docking + render/anim loop (from Weight)
  core/
    vec2.h            tiny 2-vector; small dense linear algebra for the 12×12 Newton solve
    action.{h,cpp}    discrete action A_h + exact reduced ℤ₃ gradient (§2.3)  ← correctness core
    minimize.{h,cpp}  gradient descent + backtracking line search + COM projection (§2.4,2.6)
    integrate.{h,cpp} Yoshida-4 / Verlet symplectic propagator (§2.8); N-body acceleration
    variational.{h,cpp} STM Df blocks (§2.7) + single-shooting Newton refinement + monodromy
    orbit.h           Orbit state, ChoreographyCurve (M samples), conversions curve↔state
  ui/panels.cpp       dockspace layout + Seed/Discover/Refine/Validate/Animate panels
  render/renderer.cpp immediate-mode GL: the curve, the three bodies, trails, action plot
test/
  test_action.cpp     finite-difference check of the analytic gradient (§7)
  test_integrate.cpp  figure-eight closure + energy conservation against §2.9 numbers
  test_variational.cpp finite-difference check of the STM Jacobian; refine the eight to machine tol
```

**core/ depends on nothing but the standard library** — no ImGui, no GL — so the whole numerical
spine is testable headless (Porkchop's `porkchop_test` pattern). This is where the correctness lives
and where the tests bite.

---

## 4. The discovery-loop UX

The one idea a stranger must grasp: *you are watching an orbit be discovered by relaxing a curve down
the action gradient.* Panels:

- **Seed** — pick a preset (figure-eight guess, circle, perturbed eight) or perturb the current curve;
  set `M` (samples), `T` (period), optional softening `ε`.
- **Discover** — Start/Step/Pause gradient descent; live readouts: action value, gradient norm,
  min inter-body distance, iterations. The central view shows the curve morphing each step.
- **Refine** — run Newton single-shooting from the discovered state; readout: closure residual `‖G‖`
  per iteration, converging to machine precision; report Floquet multipliers (stability).
- **Validate** — table comparing discovered/refined `T, E, L, A` to the canonical figure-eight (§2.9);
  the closure residual is the headline honesty number.
- **Animate** — propagate the refined orbit; three bodies chase the curve, trails fade; a running
  energy-drift plot shows it stays bounded. Play/pause/speed.

Central OpenGL view (pass-through dock node): the shared curve, the three moving bodies in distinct
colours, optional fading trails, COM marker. A small inset plots action-vs-iteration (discovery) or
energy-vs-time (animation).

---

## 5. Build, test, deliver

- Build: copy Weight's `CMakeLists.txt`, keep the vendored `imgui` static-lib block, drop the OpenAL
  lines, set `add_executable(choreo …)`. **No absolute local paths in committed CMake** (the recorded
  Porkchop publication defect). Deps: `build-essential cmake pkg-config libglfw3-dev libgl-dev`.
  `cmake -S . -B build && cmake --build build -j && ./build/choreo`.
- Test: `test/` builds a headless `choreo_test` (the three test_*.cpp) — the numerical spine must pass
  before the UI is trusted. Run in the forge's build/test phase and in the outside-eye pass.
- Deliver (forge close): `docs/ONBOARDING.md` (mandatory — tree map, the one core idea = the
  action↔curve relaxation, reading order, recipes, rough edges), `README.md`, `LICENSE` (MIT),
  `NOTICE` (open AI provenance + ImGui/system-lib attributions). Snapshot to `Garden/Backup/`.
  Publish to the FIL org only through `/security-review`, provenance declared openly — a separate,
  gated decision, not automatic.

---

## 6. Open design decisions (resolve during forge)

1. **Internal period normalisation.** Work internally at `T = 2π` (Simó's convention, clean) and
   rescale to physical units for display/validation, OR work directly at the eight's `T` and `G=m=1`.
   Leaning: internal `G=m=1`, `T` as a set constant (default eight's T) — fewer rescalings, direct
   comparison to §2.9. Decide when wiring validation.
2. **Velocity from the curve.** Symmetric central difference of the `M` samples for the Newton
   seed velocities; verify it is accurate enough that Newton converges from it (else use a higher-order
   stencil).
3. **CG vs plain GD** for discovery — start with GD + backtracking; add CG only if convergence is too
   slow to be watchable-yet-timely.
4. **Softening default** — `ε = 0` for the eight; expose it but default off.

---

## 7. Test plan (correctness gates, before UI is trusted)

- **Gradient check:** the analytic reduced gradient §2.3 vs a central finite-difference of `A_h` at a
  random ℤ₃ curve — must agree to ~1e-6 relative. Gate.
- **ℤ₃ reduction check:** the reduced gradient equals the correctly-summed full-system gradient. Gate.
- **Integrator check:** integrate the canonical eight (§2.9) one period — closure `< ~1e-4` at
  `h=1e-3`, energy conserved to many digits, `L` at machine zero. Gate (the numerics brief already
  reproduced these numbers independently).
- **Jacobian check:** the STM Df blocks §2.7 vs finite difference — agree to ~1e-6. Gate.
- **End-to-end:** seed a rough eight → discover → refine → closure to machine precision, and the
  refined `T,E,L` match §2.9. This is the acceptance test for v1.

---

## 8. Premises to fact-check (pre-flight audit targets)

Audit each against a primary source before coding:

1. **Sign of the Lagrangian** `L = T + U` (U = positive force function) — CM2000 / Mont2001 /
   Scholarpedia. The single most load-bearing sign; a flip makes descent run uphill. (Brief flags a
   printed `L = K − U` in Simó eq. 3 as a likely typo — confirm the intended sign.)
2. **Discrete action gradient** §2.3 signs and factors — re-derive independently; confirm the
   kinetic term is `+(m/h)(2x_k − x_{k+1} − x_{k−1})` and the force term is `−h Σ Gmᵢmⱼ(x_i−x_j)/r³`.
3. **ℤ₃ constraint & COM condition** — that COM=0 is an extra condition `Σ q(t+kT/3)=0`, not automatic
   from ℤ₃ (CM2000 Theorem (i)).
4. **"Minima within the symmetric loop space, not free minima"** — do not overstate to "global
   minimum" (Moore, CM2000, FM2003; Morse-index caveat in the brief).
5. **Yoshida-4 coefficients** — exact values §2.8 (Yoshida 1990 / Forest–Ruth); the brief verified
   `Σcᵢ = Σdᵢ = 1` and 4th-order convergence.
6. **Variational Jacobian blocks** §2.7 — `∂aᵢ/∂xⱼ = Gmⱼ(I − 3d̂d̂ᵀ)/r³`, diagonal by translation
   invariance (get the sign).
7. **Newton choreography condition** `G(Z) = Φ(T/3,Z) − S(Z) = 0` and the gauge pinning that makes
   `D_Z G` non-singular (Simó §7.2).
8. **Figure-eight reference numbers** §2.9 — ICs, `T = 6.32591398`, `E = −1.28714199`, `L=0`; and the
   honest status of the action value (`~24.4`, computed-not-cited — must be labelled as such, never
   asserted as literature ground truth).
9. **Attribution correction** — Moore 1993 used a discretised-path relaxation, NOT a Fourier series;
   the Fourier method is Simó/later. Any comment or doc claiming "Moore's Fourier method" is wrong.
10. **Collision technique boundary** — braid-class/Marchal for minimisation; Sundman/LC/KS
    regularisation is integration-only. Do not put regularisation in the descent loop.
```
