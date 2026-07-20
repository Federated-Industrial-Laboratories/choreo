// The discovery-engine check: seed a rough figure-eight (a lemniscate that is NOT a solution)
// and relax it down the action gradient. If the engine works, the action falls toward the
// eight's value (~24.4), the gradient shrinks toward a critical point, and the discovered
// curve — expanded to a three-body state and integrated one period — nearly closes: i.e. it
// really is (an approximation to) the figure-eight choreography, found from a wobble.
// This is Moore's 1993 experiment, made a unit test.
#include <cstdio>
#include <cmath>
#include "core/minimize.h"
#include "core/integrate.h"

using namespace choreo;

int main() {
    int fails = 0;
    System sys;                       // G = m = 1, softening 0
    const int    M = 90;
    const double T = 6.32591398;

    ChoreographyCurve c = figure_eight_seed(M, T);
    const double A_seed = action(sys, c);
    printf("seed (lemniscate): M=%d  T=%.5f  action=%.5f\n", M, T, A_seed);

    // Relax, printing the convergence so the descent is legible.
    double alpha = 1e-3;
    project_out_com(c);
    int it = 0;
    StepInfo s{A_seed, 1e9, 0.0};
    for (it = 1; it <= 60000; ++it) {
        s = minimize_step(sys, c, alpha);
        if (it == 1 || it % 5000 == 0)
            printf("  it %6d  action=%.5f  |grad|=%.3e  alpha=%.2e\n",
                   it, s.action, s.grad_norm, alpha);
        if (s.grad_norm < 1e-3) { printf("  converged at it %d\n", it); break; }
    }
    const double A_found = action(sys, c);
    printf("found: action=%.5f  |grad|=%.3e   (figure-eight ~ 24.4)\n", A_found, s.grad_norm);

    // Closure: is the discovered curve actually a periodic three-body orbit? Expand to a state
    // and integrate one period with the symplectic core; a real orbit returns near its start.
    State s0 = c.state_at(0);
    State st = s0;
    const long nsteps = 60000;
    const double h = T / (double)nsteps;
    for (long k = 0; k < nsteps; ++k) yoshida4_step(sys, st, h);
    double dx = 0.0, dv = 0.0;
    for (int i = 0; i < N; ++i) {
        dx = std::fmax(dx, (st.x[i] - s0.x[i]).length());
        dv = std::fmax(dv, (st.v[i] - s0.v[i]).length());
    }
    printf("discovered orbit closure over one period: max|dx|=%.3e  max|dv|=%.3e\n", dx, dv);
    printf("energy of discovered orbit E=%.5f  (figure-eight ~ -1.287)\n", total_energy(sys, s0));

    // Gates (lenient — gradient descent alone lands *near* the eight; Newton refinement, next,
    // tightens it to machine precision).
    if (A_found > A_seed - 0.5)     { printf("  ACTION DID NOT DROP\n");                 ++fails; }
    if (A_found < 18.0 || A_found > 32.0) { printf("  ACTION OUTSIDE EIGHT BAND [18,32]\n"); ++fails; }
    if (s.grad_norm > 5e-2)         { printf("  GRADIENT NOT SMALL (not near critical)\n"); ++fails; }
    if (dx > 0.20)                  { printf("  CLOSURE TOO LOOSE (>0.20)\n");            ++fails; }

    printf("\n%s (%d failure%s)\n", fails ? "FAIL" : "PASS", fails, fails == 1 ? "" : "s");
    return fails ? 1 : 0;
}
