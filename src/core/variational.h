#pragma once
#include "core/integrate.h"

// Newton refinement (DESIGN §2.7): the descent lands *near* the eight but closes only to
// ~5e-2; this corrects it to a true periodic orbit at near machine precision. The condition
// is the choreography's own symmetry — flowing the state forward by T/3 must reproduce it
// with the three bodies cyclically shifted:
//
//     G(Z) = φ_{T/3}(Z) − S(Z) = 0,     S : (b0,b1,b2) ↦ (b2,b0,b1),
//
// solved by Newton on the state-transition matrix Φ(T/3) = ∂φ_{T/3}/∂Z (integrated alongside
// the orbit via the variational equation Φ̇ = Df·Φ). A *bare* Newton step is singular here —
// the orbit's overall rotation and its time-phase are free gauge directions (pre-flight H1) —
// so the step is a *damped* Gauss–Newton (Levenberg–Marquardt) one, which regularises those
// null directions rather than dividing by them, and is robust to the descent's imperfect seed
// (H2). The acceleration Jacobian blocks are the pre-flight-verified
// ∂aᵢ/∂xⱼ = G mⱼ (I − 3 d̂d̂ᵀ)/r³ (diagonal by translation invariance).
namespace choreo {

struct RefineResult {
    int    iters;
    double residual0;   // ‖G‖ at the start (the descent's approximate orbit)
    double residual1;   // ‖G‖ after refinement
    double closure;     // max‖Δ‖ over one full period (Yoshida-4) after refinement
    double energy;      // E of the refined orbit
    double angmom;      // L of the refined orbit
    bool   converged;
};

// Refine the orbit `s` in place; T is the fixed period. Returns the convergence story.
RefineResult refine(const System& sys, State& s, double T,
                    int max_iters = 80, double tol = 1e-11);

}  // namespace choreo
