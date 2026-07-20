// Headless check of Choreo's symplectic core, run before any GUI exists. It integrates
// the canonical equal-mass figure-eight (Chenciner–Montgomery / Simó initial conditions)
// for one full period and verifies three things:
//   - the orbit closes (the state returns to where it started),
//   - total energy stays bounded (the payoff of a symplectic integrator), and
//   - angular momentum stays zero.
// The reference numbers (E = −1.28714199…, L = 0, T = 6.32591398) were re-derived by
// hand in docs/AUDIT_choreo_pre-flight_2026-07-20.md, so this test checks the code
// against numbers that were themselves checked against primary sources.
#include <cstdio>
#include <cmath>
#include "core/integrate.h"

using namespace choreo;

int main() {
    int fails = 0;

    System sys;   // G = 1, m = {1,1,1}, softening = 0 (the exact potential)
    State s0;
    // Canonical figure-eight initial conditions (DESIGN §2.9).
    s0.x[0] = {-0.97000436,  0.24308753};
    s0.x[1] = { 0.97000436, -0.24308753};
    s0.x[2] = { 0.0,          0.0        };
    s0.v[0] = { 0.4662036850, 0.4323657300};
    s0.v[1] = { 0.4662036850, 0.4323657300};
    s0.v[2] = {-0.93240737,  -0.86473146 };

    const double T           = 6.32591398;
    const double E0_expected = -1.28714199;

    // --- 0. Invariants at t=0 ---
    printf("== figure-eight invariants at t=0 ==\n");
    Vec2 com = center_of_mass(sys, s0);
    Vec2 mom = total_momentum(sys, s0);
    double L0 = angular_momentum(sys, s0);
    double E0 = total_energy(sys, s0);
    printf("  COM       = (%+.3e, %+.3e)   expect ~0\n", com.x, com.y);
    printf("  momentum  = (%+.3e, %+.3e)   expect ~0\n", mom.x, mom.y);
    printf("  L (z)     = %+.3e              expect ~0\n", L0);
    printf("  E         = %.10f   expect %.8f\n", E0, E0_expected);
    if (com.length() > 1e-9)                 { printf("  COM BAD\n");      ++fails; }
    if (mom.length() > 1e-9)                 { printf("  momentum BAD\n"); ++fails; }
    if (std::fabs(L0) > 1e-9)                { printf("  L BAD\n");        ++fails; }
    if (std::fabs(E0 - E0_expected) > 1e-6)  { printf("  E BAD\n");        ++fails; }

    // --- 1. Integrate one period; watch energy drift and L ---
    const long   nsteps = 200000;
    const double h      = T / (double)nsteps;
    State s = s0;
    double maxdE = 0.0, maxL = 0.0;
    for (long k = 0; k < nsteps; ++k) {
        yoshida4_step(sys, s, h);
        double dE = std::fabs(total_energy(sys, s) - E0);
        if (dE > maxdE) maxdE = dE;
        double Lk = std::fabs(angular_momentum(sys, s));
        if (Lk > maxL) maxL = Lk;
    }
    printf("\n== after one period (Yoshida-4, h = %.3e, %ld steps) ==\n", h, nsteps);
    printf("  max |E(t) − E0| = %.3e   (symplectic: bounded, expect < 1e-6)\n", maxdE);
    printf("  max |L(t)|      = %.3e   (expect < 1e-9)\n", maxL);
    if (maxdE > 1e-6) { printf("  ENERGY DRIFT BAD\n"); ++fails; }
    if (maxL  > 1e-9) { printf("  L DRIFT BAD\n");      ++fails; }

    // --- 2. Closure: the state returns to the start ---
    double dxmax = 0.0, dvmax = 0.0;
    for (int i = 0; i < N; ++i) {
        double dx = (s.x[i] - s0.x[i]).length();
        double dv = (s.v[i] - s0.v[i]).length();
        if (dx > dxmax) dxmax = dx;
        if (dv > dvmax) dvmax = dv;
    }
    printf("\n== closure after one period ==\n");
    printf("  max |Δx| = %.3e   max |Δv| = %.3e   (expect < 1e-3; the ICs are only\n", dxmax, dvmax);
    printf("                                        known to ~1e-8, which caps closure)\n");
    if (dxmax > 1e-3 || dvmax > 1e-3) { printf("  CLOSURE BAD\n"); ++fails; }

    printf("\n%s (%d failure%s)\n", fails ? "FAIL" : "PASS", fails, fails == 1 ? "" : "s");
    return fails ? 1 : 0;
}
