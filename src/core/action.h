#pragma once
#include <vector>
#include "core/vec2.h"
#include "core/integrate.h"   // System (G, m[N], softening), N
#include "core/curve.h"       // ChoreographyCurve

// The discrete gravitational action of a choreography and its EXACT reduced ℤ₃ gradient —
// the correctness heart of Choreo's discovery engine (DESIGN §2.3). Gradient descent on
// this action, with the centre of mass projected out each step, relaxes a rough seed
// curve into a true periodic three-body dance. Everything here is the ℤ₃-reduced
// single-curve form: the full three-body discrete action evaluated with x_{i,k} = the
// phase-shifted samples of q, and its gradient gathered back onto the M free samples.
namespace choreo {

// A_h — the discrete action (DESIGN §2.3), Lagrangian L = T + U: kinetic PLUS the
// positive force function. The sign is load-bearing: L = T − U would make descent climb.
// Softening enters the potential as r = √(|Δ|² + ε²), matching integrate.cpp; ε = 0 is
// the exact potential the figure-eight is validated against. This is the value minimised.
double action(const System& sys, const ChoreographyCurve& c);

// g[m] = ∂A_h/∂q_m, the reduced gradient (g is resized to M). Analytic, not
// finite-differenced — the true gradient of action() above. The gate test pins it against
// a finite difference of action() to ≤ 1e-6 relative; if that fails the engine is wrong.
void gradient(const System& sys, const ChoreographyCurve& c, std::vector<Vec2>& g);

// Subtract the system centre-of-mass drift so Σ_i x_i(t) = 0 at every instant
// (DESIGN §2.4). COM = 0 is NOT automatic from ℤ₃ — it is the extra condition
// q(t) + q(t+T/3) + q(t+2T/3) = 0 — so descent must re-impose it each step or the whole
// dance drifts across the view. For equal masses (which a shared-curve choreography
// requires) the COM drift is ℤ₃-invariant, so this in-place subtraction stays consistent.
void project_out_com(ChoreographyCurve& c);

}  // namespace choreo
