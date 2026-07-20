#include "core/minimize.h"
#include <cmath>
#include <vector>

namespace choreo {

ChoreographyCurve figure_eight_seed(int M, double T, double ax, double ay) {
    // Gerono lemniscate: x = ax·cos θ, y = ay·sin 2θ, θ = 2π m/M. A clean figure-eight in the
    // right braid class — the three T/3-staggered bodies chase it without a simultaneous
    // origin crossing, so the descent relaxes to the true eight rather than to a collision or
    // a different homotopy class. The scale need not be exact: with the period fixed, the
    // action has a finite-scale minimum (Kepler's third law), and the descent finds it.
    ChoreographyCurve c;
    c.T = T;
    c.q.resize(M);
    for (int m = 0; m < M; ++m) {
        double th = 2.0 * M_PI * (double)m / (double)M;
        c.q[m] = { ax * std::cos(th), ay * std::sin(2.0 * th) };
    }
    return c;
}

// A(q − α·g) on a scratch curve, for the line search.
static double action_shifted(const System& sys, const ChoreographyCurve& c,
                             const std::vector<Vec2>& g, double alpha,
                             ChoreographyCurve& scratch) {
    const int M = c.M();
    scratch.T = c.T;
    scratch.q.resize(M);
    for (int m = 0; m < M; ++m) scratch.q[m] = c.q[m] - g[m] * alpha;
    return action(sys, scratch);
}

StepInfo minimize_step(const System& sys, ChoreographyCurve& c, double& alpha) {
    std::vector<Vec2> g;
    gradient(sys, c, g);
    double gnorm2 = 0.0;
    for (const Vec2& v : g) gnorm2 += v.lengthSq();
    const double gnorm = std::sqrt(gnorm2);

    const double A0 = action(sys, c);
    // Armijo backtracking: accept α when A(q − α g) ≤ A0 − c1·α·|g|². Grow α when it is
    // accepted first try, so the step rides up to the stability limit and then holds.
    const double c1 = 1e-4;
    ChoreographyCurve scratch;
    double a = alpha;
    double Anew = action_shifted(sys, c, g, a, scratch);
    int backtracks = 0;
    while (Anew > A0 - c1 * a * gnorm2 && backtracks < 50) {
        a *= 0.5;
        ++backtracks;
        Anew = action_shifted(sys, c, g, a, scratch);
    }

    for (int m = 0; m < c.M(); ++m) c.q[m] -= g[m] * a;
    project_out_com(c);              // keep the system COM at the origin (DESIGN §2.4)
    alpha = (backtracks == 0) ? a * 1.2 : a;
    return { action(sys, c), gnorm, a };
}

MinimizeResult minimize(const System& sys, ChoreographyCurve& c, int max_iters, double tol) {
    project_out_com(c);
    const double A0 = action(sys, c);
    double alpha = 1e-3;             // initial trial step; the line search adapts it
    StepInfo info{A0, 0.0, 0.0};
    int it = 0;
    for (; it < max_iters; ++it) {
        info = minimize_step(sys, c, alpha);
        if (info.grad_norm < tol) { ++it; break; }
    }
    return { it, A0, info.action, info.grad_norm, info.grad_norm < tol };
}

}  // namespace choreo
