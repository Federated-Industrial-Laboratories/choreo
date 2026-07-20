// The refinement check: discover the eight by descent (which closes only to ~5e-2), then
// Newton-refine it via the state-transition matrix and confirm the orbit becomes exact —
// the choreography residual collapses, the orbit closes over a full period to near machine
// precision, and the energy lands on the canonical figure-eight value. This is the "make the
// dance exact" step (DESIGN §2.7), and it also exercises the STM Jacobian: a Newton scheme
// only converges if that Jacobian is right, so convergence is itself the Jacobian's test.
#include <cstdio>
#include <cmath>
#include "core/minimize.h"
#include "core/variational.h"
#include "core/integrate.h"

using namespace choreo;

static double closure_of(const System& sys, State s0, double T) {
    State st = s0; long n = 200000; double h = T / n;
    for (long k = 0; k < n; ++k) yoshida4_step(sys, st, h);
    double c = 0.0;
    for (int i = 0; i < N; ++i) c = std::fmax(c, (st.x[i] - s0.x[i]).length());
    return c;
}

int main() {
    int fails = 0;
    System sys;
    const double T = 6.32591398;

    // 1. Discover an approximate eight by descent.
    ChoreographyCurve c = figure_eight_seed(90, T);
    MinimizeResult m = minimize(sys, c, 60000, 1e-3);
    State s = c.state_at(0);
    printf("discovered by descent: iters=%d  action=%.5f  |grad|=%.2e\n", m.iters, m.action1, m.grad_norm);
    printf("pre-refine:  closure=%.3e  E=%.6f  L=%.3e\n",
           closure_of(sys, s, T), total_energy(sys, s), angular_momentum(sys, s));

    // 2. Newton-refine.
    RefineResult R = refine(sys, s, T);
    printf("refine: iters=%d  residual  %.3e -> %.3e\n", R.iters, R.residual0, R.residual1);
    printf("post-refine: closure=%.3e  E=%.8f  L=%.3e   (eight: E=-1.28714199, L=0)\n",
           R.closure, R.energy, R.angmom);

    // Gates: the residual collapses, the orbit closes tightly, the energy is the eight's.
    if (R.residual1 > R.residual0 * 1e-3) { printf("  RESIDUAL DID NOT COLLAPSE\n");        ++fails; }
    if (R.closure   > 1e-6)               { printf("  CLOSURE NOT TIGHT (>1e-6)\n");         ++fails; }
    if (std::fabs(R.energy + 1.28714199) > 5e-3) { printf("  ENERGY OFF THE CANONICAL EIGHT\n"); ++fails; }

    printf("\n%s (%d failure%s)\n", fails ? "FAIL" : "PASS", fails, fails == 1 ? "" : "s");
    return fails ? 1 : 0;
}
