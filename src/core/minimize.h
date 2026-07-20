#pragma once
#include "core/curve.h"
#include "core/action.h"

// The discovery engine (DESIGN §2.6): relax a rough closed curve down the gradient of the
// discrete action until it is a true choreography. This is the heart of Choreo — the thing
// that makes it a *discovery* instrument and not a museum of canned orbits. Gradient descent
// with an Armijo backtracking line search, staying inside the ℤ₃ class, COM projected out
// each step so the minimiser stays well-posed.
namespace choreo {

// A rough figure-eight-shaped seed — a Gerono lemniscate — in the eight's braid class, so the
// descent relaxes toward the true choreography rather than diving to a collision or a
// different class. `ax`,`ay` set the seed's rough half-extents.
ChoreographyCurve figure_eight_seed(int M, double T, double ax = 0.97, double ay = 0.24);

// One descent step. `alpha` is the trial step size, adapted in place (grown when the step is
// accepted outright, kept shrunk when the line search had to backtrack). Returns the post-step
// action, the gradient's L2 norm, and the accepted step length.
struct StepInfo { double action; double grad_norm; double step_len; };
StepInfo minimize_step(const System& sys, ChoreographyCurve& c, double& alpha);

// Run descent until the gradient norm falls below `tol` or `max_iters` is spent.
struct MinimizeResult { int iters; double action0, action1, grad_norm; bool converged; };
MinimizeResult minimize(const System& sys, ChoreographyCurve& c, int max_iters, double tol);

}  // namespace choreo
