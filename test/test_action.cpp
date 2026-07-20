// Headless correctness gate for Choreo's discovery engine: the discrete action A_h and
// its EXACT reduced ℤ₃ gradient (DESIGN §2.3). If the gradient is wrong the whole studio
// quietly minimises the wrong thing and the curve relaxes to nonsense, so this is the
// load-bearing test — the analytic gradient is pinned against a finite difference of the
// action itself, and cross-checked against a brute-force full-three-body gradient.
// Style mirrors test/test_integrate.cpp: a `fails` counter, expected-vs-actual prints,
// `return fails ? 1 : 0`. Self-contained — links against src/core/action.cpp only.
#include <cstdio>
#include <cmath>
#include <vector>
#include <random>
#include "core/action.h"

using namespace choreo;

// -std=c++17 (strict) does not guarantee M_PI, so spell 2π out.
static const double kTwoPi = 6.283185307179586476925286766559;

// A generic, well-separated ℤ₃ curve to probe the gradient at: a perturbed ellipse. Not a
// critical point (so the gradient is nonzero and a relative-error gate is meaningful), and
// never near collision (an ellipse's phase-shifted thirds stay well apart), so the finite
// difference of the action is trustworthy. Fixed seed ⇒ reproducible.
static ChoreographyCurve make_curve(int M, double T, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> noise(-0.1, 0.1);
    ChoreographyCurve c;
    c.T = T;
    c.q.resize(M);
    for (int k = 0; k < M; ++k) {
        double th = kTwoPi * (double)k / (double)M;
        c.q[k] = { 1.3 * std::cos(th) + noise(rng),
                   0.7 * std::sin(th) + noise(rng) };
    }
    c.check();
    return c;
}

static double min_separation(const ChoreographyCurve& c) {
    double dmin = 1e300;
    for (int k = 0; k < c.M(); ++k)
        for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j) {
                double d = (c.body_pos(i, k) - c.body_pos(j, k)).length();
                if (d < dmin) dmin = d;
            }
    return dmin;
}

// THE GATE: analytic reduced gradient vs a central finite difference of action().
static int test_gradient_matches_fd() {
    printf("== GATE: analytic reduced gradient vs finite difference of action() ==\n");
    int fails = 0;
    System sys;                                   // G=1, m={1,1,1}, softening=0
    const int M = 12;
    ChoreographyCurve c = make_curve(M, 6.32591398, 12345u);
    printf("  M = %d, T = %.6f, min inter-body distance = %.4f (well clear of collision)\n",
           M, c.T, min_separation(c));

    std::vector<Vec2> g;
    gradient(sys, c, g);

    const double delta = 1e-6;                    // central diff: ~1e-12 truncation, ~1e-9 roundoff
    double max_rel = 0.0;
    int    worst_m = -1, worst_c = -1;
    for (int m = 0; m < M; ++m) {
        for (int comp = 0; comp < 2; ++comp) {    // 0 = x, 1 = y
            ChoreographyCurve cp = c, cm = c;
            (comp == 0 ? cp.q[m].x : cp.q[m].y) += delta;
            (comp == 0 ? cm.q[m].x : cm.q[m].y) -= delta;
            double fd  = (action(sys, cp) - action(sys, cm)) / (2.0 * delta);
            double an  = (comp == 0 ? g[m].x : g[m].y);
            double rel = std::fabs(an - fd) / (std::fabs(fd) + 1e-9);
            if (rel > max_rel) { max_rel = rel; worst_m = m; worst_c = comp; }
        }
    }
    printf("  max relative error over %d components = %.3e  (worst: q[%d].%c)  gate: < 1e-6\n",
           2 * M, max_rel, worst_m, worst_c == 0 ? 'x' : 'y');
    if (max_rel > 1e-6) { printf("  GRADIENT BAD\n"); ++fails; }
    return fails;
}

// Descent sanity: action() strictly decreases along −gradient for a small step, and the
// drop tracks the directional derivative α|g|² (a second, independent read on the gradient).
static int test_descent_decreases() {
    printf("\n== descent sanity: action decreases along -gradient ==\n");
    int fails = 0;
    System sys;
    const int M = 12;
    ChoreographyCurve c = make_curve(M, 6.32591398, 777u);

    double A0 = action(sys, c);
    std::vector<Vec2> g;
    gradient(sys, c, g);
    double gnorm2 = 0.0;
    for (const auto& v : g) gnorm2 += v.lengthSq();

    const double alpha = 1e-5;
    ChoreographyCurve cs = c;
    for (int m = 0; m < M; ++m) cs.q[m] -= g[m] * alpha;
    double A1 = action(sys, cs);

    // To leading order A(c − α g) = A0 − α|g|², so the step must strictly lower A and the
    // drop should match α|g|² (ratio → 1 as α → 0).
    double predicted = alpha * gnorm2;
    double ratio     = (A0 - A1) / predicted;
    printf("  A0 = %.10f  A1 = %.10f  actual drop = %.6e\n", A0, A1, A0 - A1);
    printf("  predicted drop a|g|^2 = %.6e   ratio actual/predicted = %.6f (expect ~1)\n",
           predicted, ratio);
    if (!(A1 < A0))                    { printf("  DESCENT BAD (action did not decrease)\n"); ++fails; }
    if (std::fabs(ratio - 1.0) > 1e-2) { printf("  DIRECTIONAL-DERIV BAD (drop != a|g|^2)\n"); ++fails; }
    return fails;
}

// Indexing check: the reduced gradient equals the full three-body gradient (all 3M cells
// treated as independent, DESIGN §2.3) SCATTERED onto the curve. gradient() gathers, this
// scatters — different code path, so an off-by-M/3 in either mapping shows as a mismatch.
static int test_reduced_equals_bruteforce() {
    printf("\n== indexing: reduced gradient == full 3-body gradient scattered onto q ==\n");
    int fails = 0;
    System sys;
    const int M = 12;
    ChoreographyCurve c = make_curve(M, 6.32591398, 2024u);

    std::vector<Vec2> g;
    gradient(sys, c, g);

    std::vector<Vec2> gb(M, Vec2{0.0, 0.0});
    const double h    = c.h();
    const double eps2 = sys.softening * sys.softening;
    for (int i = 0; i < N; ++i)
        for (int k = 0; k < M; ++k) {
            Vec2 xk = c.body_pos(i, k);
            Vec2 fg = (sys.m[i] / h) *
                      (2.0 * xk - c.body_pos(i, k + 1) - c.body_pos(i, k - 1));
            for (int j = 0; j < N; ++j) {
                if (j == i) continue;
                Vec2 d = xk - c.body_pos(j, k);
                double r2     = d.lengthSq() + eps2;
                double inv_r3 = 1.0 / (r2 * std::sqrt(r2));
                fg -= (h * sys.G * sys.m[i] * sys.m[j] * inv_r3) * d;
            }
            gb[c.sample_index(i, k)] += fg;       // SCATTER via the canonical mapping
        }

    double maxdiff = 0.0;
    for (int m = 0; m < M; ++m) {
        double d = (g[m] - gb[m]).length();
        if (d > maxdiff) maxdiff = d;
    }
    printf("  max |reduced - scattered| over %d samples = %.3e  (expect ~machine 0)\n", M, maxdiff);
    if (maxdiff > 1e-12) { printf("  INDEXING BAD\n"); ++fails; }
    return fails;
}

// Bonus check on the gauge helper: after project_out_com, Σ_i x_i(t) = 0 at every sample.
// Cheap, and it guards DESIGN §2.4 directly (COM = 0 is not automatic from ℤ₃).
static int test_com_projection() {
    printf("\n== gauge: project_out_com drives Sum_i x_i(t) to 0 ==\n");
    int fails = 0;
    const int M = 12;
    ChoreographyCurve c = make_curve(M, 6.32591398, 55u);

    double before = 0.0, after = 0.0;
    for (int k = 0; k < M; ++k) {
        Vec2 s{0.0, 0.0};
        for (int i = 0; i < N; ++i) s += c.body_pos(i, k);
        if (s.length() > before) before = s.length();
    }
    project_out_com(c);
    for (int k = 0; k < M; ++k) {
        Vec2 s{0.0, 0.0};
        for (int i = 0; i < N; ++i) s += c.body_pos(i, k);
        if (s.length() > after) after = s.length();
    }
    printf("  max |Sum_i x_i(t)|  before = %.3e   after = %.3e  (expect ~machine 0)\n", before, after);
    if (after > 1e-12) { printf("  COM PROJECTION BAD\n"); ++fails; }
    return fails;
}

int main() {
    int fails = 0;
    fails += test_gradient_matches_fd();
    fails += test_descent_decreases();
    fails += test_reduced_equals_bruteforce();
    fails += test_com_projection();
    printf("\n%s (%d failure%s)\n", fails ? "FAIL" : "PASS", fails, fails == 1 ? "" : "s");
    return fails ? 1 : 0;
}
