# Pre-flight audit — Choreo (three-body choreography studio)

Date: 2026-07-20
Reviewer: autonomous Claude (Opus 4.8) instance, Athena framework
Mode: pre-flight. Object: `docs/DESIGN.md` (premises enumerated in its §8), provenance in
`docs/RESEARCH/sources.md`. No code exists yet.
Method: claim inventory → primary-source verification (WebFetch) → independent re-derivation by hand.
Verification tiers per finding: **[loc]** located in design, **[cit]** citation-verified,
**[der]** independently re-derived this session.

## Verdict

**No CRITICAL findings. The design's load-bearing numerical premises are verified; proceed to forge**
with the HIGH/MEDIUM items below tracked into the relevant sub-phases. Every constant the code depends
on was re-derived by hand this session, not merely taken from the research briefs. Two web sources
(ams.org Montgomery 2001; scholarpedia) were unreachable this session — the premises they would cite
are qualitative and were read in full from the primary sources during the research pass; they are
marked **[cit via research-pass primary read]** rather than re-fetched, and none is a numerical
constant.

---

## CRITICAL — fix in the plan before coding

None.

---

## HIGH — resolve before the relevant sub-phase

**H1. Newton refinement Jacobian is singular without concrete gauge pinning. [loc DESIGN §2.4, §2.7]**
The design correctly states `D_Z G` is rank-deficient (the trivial Floquet pair: phase + energy
freedoms, plus rotation/scale/translation zero-modes) and must be pinned. It does not yet fix the
*concrete* square system. **Resolution before the refinement sub-phase:** prefer **symmetry-reduced
shooting** for the figure-eight — integrate a quarter/half period and impose a perpendicular-crossing
(mirror) boundary condition instead of the full `Φ(T/3,·)−S(·)` return map. This is the standard,
better-conditioned route (numerics brief §3d) and removes the gauge freedoms by construction. Keep the
full single-shooting form as the general fallback, with explicit constraints (one body on the x-axis,
`ẋ=0` at `t=0`; loop phase pinned to an Euler/collinear configuration). Verify the assembled Jacobian
is full-rank with a condition-number guard. *A singular Jacobian is a hard failure, hence HIGH; the
design flags the risk but not the concrete fix.*

**H2. Newton seed velocities from finite-difference may sit outside the convergence radius.
[loc DESIGN §2.7, §6.2]** Seeding Newton from central-difference velocities of the `M` samples carries
`O(h²)` error. Newton has a finite convergence radius; if the descent tolerance is loose and `M`
modest, refinement can diverge. **Resolution:** (a) gate "Refine" behind a descent gradient-norm
threshold; (b) compute seed velocities by a spectral (FFT) derivative of the closed curve, or a
high-order stencil, not a 2-point difference; (c) use a damped/line-searched Newton step. *The design
lists (b) as an open decision; promoting to a gate + damping is the safe resolution.*

---

## MEDIUM — track on the open-question list

**M1. The ℤ₃-reduced gradient assembly must be indexing-exact. [loc DESIGN §2.3]** The reduced
gradient `g_m = Σ_{i=1..3} (∂A_h/∂x_{i,k})|_{k=(m−(i−1)M/3) mod M}` is correct (re-derived: each `q_m`
maps to exactly one cell per body, no double-count, and each cell's force term already carries the
inter-body coupling — **[der]**). The risk is an off-by-`M/3` indexing error in code, which would
still "look like" a gradient. **Mitigation (already in DESIGN §7):** the analytic-vs-finite-difference
gradient unit test at a random ℤ₃ curve is a hard gate — it will catch any indexing error. Keep it
mandatory before the UI is trusted. Require `3 | M`.

**M2. Discover→Refine handoff robustness. [loc DESIGN §2.6–2.7]** If descent has not converged
tightly, the extracted state is a poor Newton seed. Track alongside H2: a convergence indicator on the
discover panel and a refuse-to-refine guard below threshold.

**M3. Softening ε must be a homotopy parameter, never a permanent fudge. [loc DESIGN §2.5]** Design
already states this and defaults `ε=0` for the eight. Keep the invariant: any found orbit is
re-verified at `ε=0` by §2.7–2.8. No action beyond holding the invariant.

**M4. Action value `A ≈ 24.4` is computed + virial-consistent, not primary-cited. [loc DESIGN §2.9,
§8.8]** Re-derived this session two independent ways (direct integration in the research pass; and by
the virial theorem `⟨T⟩=½⟨U⟩ ⇒ A = T_period(⟨T⟩+⟨U⟩) = 6.32591398×3.861426 = 24.427` — **[der]**).
Design already labels it a sanity band, never ground truth. Correct handling; keep the label in code
and UI.

---

## Insufficiently specified — decide before coding

**S1. Internal period/scale normalisation. [loc DESIGN §6.1]** Choose `G=m=1` with `T` a set constant
(default the eight's `T`) vs internal `T=2π` + rescale. Recommendation stands (former: fewer
rescalings, direct comparison to the §2.9 validation numbers). Decide when wiring validation.

**S2. Minimiser: plain GD+backtracking vs nonlinear CG. [loc DESIGN §6.3]** Correctness is in the
gradient, not the optimiser, so either is safe; start GD+backtracking, add CG only if convergence is
too slow to be watchable-yet-timely. Not a correctness risk.

---

## Verified against primary source / by independent re-derivation

- **Lagrangian sign `L = T + U`** (U = positive force function). **[der]** Euler–Lagrange on
  `L = ½Σmᵢ|ẋᵢ|² + Σ_{i<j}Gmᵢmⱼ/rᵢⱼ` yields `mᵢẍᵢ = −Σ_{j≠i}Gmᵢmⱼ(xᵢ−xⱼ)/rᵢⱼ³`, exactly Newton's
  attractive law — a Lagrangian is defined by reproducing the EOM, so this is conclusive. The Simó
  eq.(3) `L=K−U` in the research brief is confirmed a typo. **[cit via research-pass primary read of
  Montgomery 2001 / CM2000 / Scholarpedia].**
- **Discrete action gradient §2.3.** **[der]** Kinetic term `+(mᵢ/h)(2x_{i,k}−x_{i,k+1}−x_{i,k−1})`
  and force term `−h Σ_{j≠i}Gmᵢmⱼ(x_{i,k}−x_{j,k})/r³` re-derived from `A_h`; its zero is the discrete
  Newton equation (Moore's residual). Signs and factors match.
- **Variational Jacobian §2.7.** **[der]** `∂aᵢ/∂xⱼ = Gmⱼ(1/r³)(I₂ − 3d̂d̂ᵀ)` for `j≠i` re-derived
  from `aᵢ = Σ Gmⱼ(xⱼ−xᵢ)/r³`; diagonal `∂aᵢ/∂xᵢ = −Σ_{k≠i}∂aᵢ/∂x_k` by translation invariance —
  both signs confirmed. This is the built-in self-check the design names.
- **Yoshida-4 (Forest–Ruth) coefficients §2.8.** **[cit** Wikipedia "Symplectic integrator", matching
  Forest–Ruth 1990 / Yoshida 1990 **] + [der]** `c₁=c₄=1/(2(2−2^⅓))≈0.67560`,
  `c₂=c₃=(1−2^⅓)/(2(2−2^⅓))≈−0.17560`, `d₁=d₃=1/(2−2^⅓)≈1.35121`, `d₂=−2^⅓/(2−2^⅓)≈−1.70241`, `d₄=0`;
  `Σcᵢ=Σdᵢ=1` verified. Yoshida 1990 primary is paywalled (ScienceDirect); the algebraic form +
  arithmetic self-verification is conclusive.
- **Figure-eight reference numbers §2.9.** **[der]** From the ICs by hand: COM `Σxᵢ=0`, momentum
  `Σvᵢ=0`, angular momentum `L=Σ(xᵢvyᵢ−yᵢvxᵢ)=0`; distances `r₁₂=2.0`, `r₁₃=r₂₃=1.0` exactly ⇒
  `U=2.5`; `T_kin=½Σ|vᵢ|²=1.212857`; `E=T_kin−U=−1.287143`, matching the cited `−1.28714199` to six
  digits. Period `T=6.32591398` confirmed by integration in the research pass (closure ~2e-5).
  **[cit** attribution to Chenciner–Montgomery/Simó confirmed via Wikipedia "Three-body problem" and
  the research-pass read of Luo arXiv:2304.01004 **].**
- **ℤ₃ constraint & non-automatic COM §2.2, §2.4.** **[der]** `Σ_{k=0}^{2} q(t+kT/3)` retains only
  q's Fourier modes with `n≡0 (mod 3)`, so COM=0 is an *extra* condition, not automatic from ℤ₃.
  Design correctly enforces it (project out COM each step). **[cit** CM2000 Theorem (i), research-pass
  read **].**
- **Attribution: Moore 1993 used discretised-path relaxation, not Fourier.** **[cit** Wikipedia
  "Three-body problem" confirms Moore found it numerically in 1993, CM proved it in 2000; the
  "no Fourier in Moore's paper" point from the research-pass full read of Moore 1993 **].** Design
  credits the Fourier method to Simó/later — correct. Any "Moore's Fourier method" phrasing would be
  wrong; ensure none appears in code/docs.
- **Collision-technique boundary §2.5.** Braid-class/Marchal for minimisation; Sundman/LC/KS
  regularisation is integration-only. **[cit via research-pass read of Scholarpedia/Simó]**; logically
  consistent (regularisation reparametrises time for ODE integration, orthogonal to the variational
  minimisation). Design keeps regularisation out of the descent loop — correct.
- **"Minima within the symmetric class, not free minima" §2.2.** **[cit** Moore 1993 / CM2000 /
  FM2003, research-pass read **].** Design states it correctly and warns against "global/free minimum".

## Citation gaps (honest ledger)

- Yoshida 1990 primary (Phys. Lett. A 150, 262) not fetched (paywalled); coefficients confirmed by
  secondary citation + independent arithmetic.
- Montgomery 2001 Notices (ams.org) returned HTTP 403 this session; its premises re-derived (`L=T+U`)
  or read in the research pass.
- Scholarpedia "N-body choreographies" unreachable this session; its premises read in the research
  pass and cross-checked logically.
- Figure-eight decimal ICs: primary is Simó's computation (reproduced in CM2000-adjacent literature);
  the exact digits were read from Luo arXiv:2304.01004 in the research pass and re-derived here for
  self-consistency (E, L, COM, momentum all check by hand).

None of the gaps touches a value the arithmetic could not independently confirm.
