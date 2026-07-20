#include "core/action.h"
#include <cmath>

namespace choreo {

double action(const System& sys, const ChoreographyCurve& c) {
    c.check();
    const int    M    = c.M();
    const double h    = c.h();
    const double eps2 = sys.softening * sys.softening;
    double A = 0.0;

    // Kinetic part: Σ_k (1/2h) Σ_i m_i |x_{i,k+1} − x_{i,k}|². Note (1/2h)|Δx|² =
    // (h/2)|Δx/h|² ≈ (h/2)|v|², so summed over k this is the Riemann sum of ∫ T dt.
    for (int k = 0; k < M; ++k)
        for (int i = 0; i < N; ++i) {
            Vec2 dx = c.body_pos(i, k + 1) - c.body_pos(i, k);
            A += (sys.m[i] / (2.0 * h)) * dx.lengthSq();
        }

    // Force-function part: Σ_k h Σ_{i<j} G m_i m_j / r_{ij,k}. POSITIVE — this is +U (the
    // force function), not the potential energy V = −U; that is the L = T + U sign. The
    // softened distance r = √(|Δ|² + ε²) matches integrate.cpp so the two halves of Choreo
    // agree; ε = 0 recovers the exact §2.3 term.
    for (int k = 0; k < M; ++k)
        for (int i = 0; i < N; ++i)
            for (int j = i + 1; j < N; ++j) {
                Vec2 d = c.body_pos(i, k) - c.body_pos(j, k);
                double r = std::sqrt(d.lengthSq() + eps2);
                A += h * sys.G * sys.m[i] * sys.m[j] / r;
            }

    return A;
}

void gradient(const System& sys, const ChoreographyCurve& c, std::vector<Vec2>& g) {
    c.check();
    const int    M    = c.M();
    const int    s    = M / 3;
    const double h    = c.h();
    const double eps2 = sys.softening * sys.softening;
    g.assign(M, Vec2{0.0, 0.0});

    // The ℤ₃ reduction: g[m] gathers the full-system gradient ∂A_h/∂x_{i,k} over every
    // (body i, time-sample k) that maps to curve sample m — exactly one k per body,
    // k = (m + i·M/3) mod M, the inverse of sample_index's (k − i·M/3). Summing the three
    // bodies is the reduction; no double-count, because distinct bodies never share a
    // sample at the same k (that would need (i−j)·M/3 ≡ 0 mod M, impossible for i≠j in
    // {0,1,2}). Derived and verified in the pre-flight audit (M1).
    for (int m = 0; m < M; ++m) {
        Vec2 gm{0.0, 0.0};
        for (int i = 0; i < N; ++i) {
            const int  k  = (m + i * s) % M;   // 0 ≤ m, i*s < M, so no negative wrap here
            const Vec2 xk = c.body_pos(i, k);  // == q[m] by construction

            // Discrete kinetic term: +(m_i/h)(2 x_{i,k} − x_{i,k+1} − x_{i,k−1}).
            gm += (sys.m[i] / h) *
                  (2.0 * xk - c.body_pos(i, k + 1) - c.body_pos(i, k - 1));

            // Discrete force term: −h Σ_{j≠i} G m_i m_j (x_{i,k} − x_{j,k}) / (r²+ε²)^{3/2}.
            for (int j = 0; j < N; ++j) {
                if (j == i) continue;
                Vec2 d = xk - c.body_pos(j, k);
                double r2     = d.lengthSq() + eps2;
                double inv_r3 = 1.0 / (r2 * std::sqrt(r2));
                gm -= (h * sys.G * sys.m[i] * sys.m[j] * inv_r3) * d;
            }
        }
        g[m] = gm;
    }
}

void project_out_com(ChoreographyCurve& c) {
    c.check();
    const int M = c.M();

    // The COM drift at sample k is c_k = (1/N) Σ_i x_{i,k}. Because the three bodies are
    // one curve staggered by T/3, this drift is ℤ₃-invariant (period M/3), so subtracting
    // c_k from q[k] leaves a consistent single curve whose new COM is exactly zero:
    // (1/N)Σ_i (q'[k−i·M/3]) = c_k − (1/N)·N·c_k = 0. Compute every drift first, THEN
    // subtract — subtracting in place would corrupt the samples later drifts read.
    std::vector<Vec2> drift(M);
    for (int k = 0; k < M; ++k) {
        Vec2 com{0.0, 0.0};
        for (int i = 0; i < N; ++i) com += c.body_pos(i, k);
        drift[k] = com * (1.0 / (double)N);
    }
    for (int k = 0; k < M; ++k) c.q[k] -= drift[k];
}

}  // namespace choreo
