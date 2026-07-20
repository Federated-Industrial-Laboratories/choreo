#include "core/integrate.h"
#include <cmath>

namespace choreo {

void accelerations(const System& sys, const Vec2 x[N], Vec2 a[N]) {
    const double eps2 = sys.softening * sys.softening;
    for (int i = 0; i < N; ++i) a[i] = {0.0, 0.0};
    // Pairwise, using Newton's third law: each pair touches both bodies once.
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) {
            Vec2 d = x[j] - x[i];                       // points from i toward j
            double r2 = d.lengthSq() + eps2;
            double inv_r3 = 1.0 / (r2 * std::sqrt(r2)); // 1 / (r² + ε²)^(3/2)
            a[i] += (sys.G * sys.m[j] * inv_r3) * d;    // body i pulled toward j
            a[j] -= (sys.G * sys.m[i] * inv_r3) * d;    // body j pulled toward i
        }
    }
}

void yoshida4_step(const System& sys, State& s, double h) {
    // Forest–Ruth / Yoshida 4th order: a symmetric composition of leapfrog pieces, laid
    // out as four drifts and three kicks (d4 = 0). Coefficients from the exact algebraic
    // form (DESIGN §2.8); verified Σcᵢ = Σdᵢ = 1 in the pre-flight audit.
    static const double cbrt2 = std::cbrt(2.0);
    static const double w1 = 1.0 / (2.0 - cbrt2);
    static const double w0 = -cbrt2 / (2.0 - cbrt2);
    static const double c1 = 0.5 * w1, c2 = 0.5 * (w1 + w0), c3 = c2, c4 = c1;
    static const double d1 = w1, d2 = w0, d3 = w1;   // d4 = 0

    Vec2 a[N];
    for (int i = 0; i < N; ++i) s.x[i] += s.v[i] * (c1 * h);   // drift c1
    accelerations(sys, s.x, a);
    for (int i = 0; i < N; ++i) s.v[i] += a[i] * (d1 * h);     // kick  d1
    for (int i = 0; i < N; ++i) s.x[i] += s.v[i] * (c2 * h);   // drift c2
    accelerations(sys, s.x, a);
    for (int i = 0; i < N; ++i) s.v[i] += a[i] * (d2 * h);     // kick  d2
    for (int i = 0; i < N; ++i) s.x[i] += s.v[i] * (c3 * h);   // drift c3
    accelerations(sys, s.x, a);
    for (int i = 0; i < N; ++i) s.v[i] += a[i] * (d3 * h);     // kick  d3
    for (int i = 0; i < N; ++i) s.x[i] += s.v[i] * (c4 * h);   // drift c4  (kick d4 = 0)
}

void verlet_step(const System& sys, State& s, double h) {
    Vec2 a[N];
    accelerations(sys, s.x, a);
    for (int i = 0; i < N; ++i) s.v[i] += a[i] * (0.5 * h);    // half kick
    for (int i = 0; i < N; ++i) s.x[i] += s.v[i] * h;          // full drift
    accelerations(sys, s.x, a);
    for (int i = 0; i < N; ++i) s.v[i] += a[i] * (0.5 * h);    // half kick
}

double kinetic_energy(const System& sys, const State& s) {
    double T = 0.0;
    for (int i = 0; i < N; ++i) T += 0.5 * sys.m[i] * s.v[i].lengthSq();
    return T;
}

double potential_energy(const System& sys, const State& s) {
    // V = −U = −Σ_{i<j} G mᵢmⱼ / rᵢⱼ  (with the same softening the accelerations use).
    double V = 0.0;
    for (int i = 0; i < N; ++i)
        for (int j = i + 1; j < N; ++j) {
            double r = std::sqrt((s.x[j] - s.x[i]).lengthSq() + sys.softening * sys.softening);
            V -= sys.G * sys.m[i] * sys.m[j] / r;
        }
    return V;
}

double total_energy(const System& sys, const State& s) {
    return kinetic_energy(sys, s) + potential_energy(sys, s);
}

double angular_momentum(const System& sys, const State& s) {
    double L = 0.0;
    for (int i = 0; i < N; ++i) L += sys.m[i] * s.x[i].cross(s.v[i]);
    return L;
}

Vec2 center_of_mass(const System& sys, const State& s) {
    Vec2 c{0.0, 0.0};
    double M = 0.0;
    for (int i = 0; i < N; ++i) { c += sys.m[i] * s.x[i]; M += sys.m[i]; }
    return c * (1.0 / M);
}

Vec2 total_momentum(const System& sys, const State& s) {
    Vec2 p{0.0, 0.0};
    for (int i = 0; i < N; ++i) p += sys.m[i] * s.v[i];
    return p;
}

}  // namespace choreo
