#include "core/variational.h"
#include <cmath>
#include <algorithm>

namespace choreo {

// State/unknown layout: z has NR = 4N doubles — positions first (body i at 2i, 2i+1),
// velocities next (body i at 2N+2i, 2N+2i+1). The Newton unknown adds the period T, so
// NU = NR + 1. Residual dimension is NR (the T/3-shift condition).
static const int NR = 4 * N;   // 12

static void state_to_z(const State& s, double z[NR]) {
    for (int i = 0; i < N; ++i) {
        z[2*i]       = s.x[i].x;  z[2*i+1]       = s.x[i].y;
        z[2*N+2*i]   = s.v[i].x;  z[2*N+2*i+1]   = s.v[i].y;
    }
}
static void z_to_state(const double z[NR], State& s) {
    for (int i = 0; i < N; ++i) {
        s.x[i] = { z[2*i],     z[2*i+1] };
        s.v[i] = { z[2*N+2*i], z[2*N+2*i+1] };
    }
}

// Acceleration Jacobian K (2N×2N): ∂aᵢ/∂xⱼ = G mⱼ (I − 3 d d^T / r²)/r³, d = xⱼ − xᵢ,
// r² = |d|² + ε²; diagonal blocks by translation invariance ∂aᵢ/∂xᵢ = −Σ_{k≠i} ∂aᵢ/∂x_k.
// (Pre-flight-verified blocks.)
static void accel_jacobian(const System& sys, const Vec2 x[N], double K[2*N][2*N]) {
    const double eps2 = sys.softening * sys.softening;
    for (int a = 0; a < 2*N; ++a) for (int b = 0; b < 2*N; ++b) K[a][b] = 0.0;
    for (int i = 0; i < N; ++i)
        for (int j = i+1; j < N; ++j) {
            Vec2 d = x[j] - x[i];
            double r2 = d.lengthSq() + eps2;
            double inv_r3 = 1.0 / (r2 * std::sqrt(r2));
            double bxx = 1.0 - 3.0*d.x*d.x/r2;
            double bxy =     - 3.0*d.x*d.y/r2;
            double byy = 1.0 - 3.0*d.y*d.y/r2;
            double cij = sys.G * sys.m[j] * inv_r3;   // ∂aᵢ/∂xⱼ carries mⱼ
            double cji = sys.G * sys.m[i] * inv_r3;   // ∂aⱼ/∂xᵢ carries mᵢ
            double Bij[2][2] = {{cij*bxx, cij*bxy}, {cij*bxy, cij*byy}};
            double Bji[2][2] = {{cji*bxx, cji*bxy}, {cji*bxy, cji*byy}};
            for (int a = 0; a < 2; ++a) for (int b = 0; b < 2; ++b) {
                K[2*i+a][2*j+b] += Bij[a][b];   K[2*i+a][2*i+b] -= Bij[a][b];
                K[2*j+a][2*i+b] += Bji[a][b];   K[2*j+a][2*j+b] -= Bji[a][b];
            }
        }
}

// Augmented derivative: dz (always) and dPhi = Df·Φ (only if dPhi != null), where
// Df = [[0, I],[K, 0]]. Reuses the verified accelerations() so the force law lives in one place.
static void deriv(const System& sys, const double z[NR], const double* Phi,
                  double dz[NR], double* dPhi) {
    Vec2 x[N], v[N], a[N];
    for (int i = 0; i < N; ++i) { x[i] = {z[2*i], z[2*i+1]}; v[i] = {z[2*N+2*i], z[2*N+2*i+1]}; }
    accelerations(sys, x, a);
    for (int i = 0; i < N; ++i) {
        dz[2*i]     = v[i].x;  dz[2*i+1]     = v[i].y;
        dz[2*N+2*i] = a[i].x;  dz[2*N+2*i+1] = a[i].y;
    }
    if (!dPhi) return;
    double K[2*N][2*N];
    accel_jacobian(sys, x, K);
    for (int c = 0; c < NR; ++c) {
        for (int r = 0; r < 2*N; ++r) dPhi[r*NR + c] = Phi[(2*N+r)*NR + c];   // position rows: I·v-block
        for (int r = 0; r < 2*N; ++r) {
            double s = 0.0;
            for (int aa = 0; aa < 2*N; ++aa) s += K[r][aa] * Phi[aa*NR + c];  // velocity rows: K-block
            dPhi[(2*N+r)*NR + c] = s;
        }
    }
}

// One RK4 step of the augmented system; Phi may be null (state-only).
static void rk4(const System& sys, double z[NR], double* Phi, double h) {
    const bool stm = (Phi != nullptr);
    double k1z[NR],k2z[NR],k3z[NR],k4z[NR], tz[NR];
    double k1P[NR*NR],k2P[NR*NR],k3P[NR*NR],k4P[NR*NR], tP[NR*NR];
    deriv(sys, z, Phi, k1z, stm?k1P:nullptr);
    for (int i=0;i<NR;++i) tz[i]=z[i]+0.5*h*k1z[i];
    if (stm) for (int i=0;i<NR*NR;++i) tP[i]=Phi[i]+0.5*h*k1P[i];
    deriv(sys, tz, stm?tP:nullptr, k2z, stm?k2P:nullptr);
    for (int i=0;i<NR;++i) tz[i]=z[i]+0.5*h*k2z[i];
    if (stm) for (int i=0;i<NR*NR;++i) tP[i]=Phi[i]+0.5*h*k2P[i];
    deriv(sys, tz, stm?tP:nullptr, k3z, stm?k3P:nullptr);
    for (int i=0;i<NR;++i) tz[i]=z[i]+h*k3z[i];
    if (stm) for (int i=0;i<NR*NR;++i) tP[i]=Phi[i]+h*k3P[i];
    deriv(sys, tz, stm?tP:nullptr, k4z, stm?k4P:nullptr);
    for (int i=0;i<NR;++i)    z[i]   += h/6.0*(k1z[i]+2*k2z[i]+2*k3z[i]+k4z[i]);
    if (stm) for (int i=0;i<NR*NR;++i) Phi[i] += h/6.0*(k1P[i]+2*k2P[i]+2*k3P[i]+k4P[i]);
}

// Flow z forward by tau in nsteps; if Phi_out != null, integrate Φ (from identity) too.
static void flow(const System& sys, double z[NR], double tau, int nsteps, double* Phi_out) {
    double h = tau / nsteps;
    double Phi[NR*NR];
    if (Phi_out) for (int i=0;i<NR*NR;++i) Phi[i] = (i/NR == i%NR) ? 1.0 : 0.0;
    for (int s = 0; s < nsteps; ++s) rk4(sys, z, Phi_out?Phi:nullptr, h);
    if (Phi_out) for (int i=0;i<NR*NR;++i) Phi_out[i] = Phi[i];
}

// S: (b0,b1,b2) ↦ (b2,b0,b1), i.e. out body i = in body (i−1) mod N. (Derived from
// x_i(t)=q(t−iT/3) with q periodic: φ_{T/3} shifts the labels this way.)
static void apply_S(const double z[NR], double out[NR]) {
    for (int i = 0; i < N; ++i) {
        int src = (i + N - 1) % N;
        out[2*i]     = z[2*src];       out[2*i+1]     = z[2*src+1];
        out[2*N+2*i] = z[2*N+2*src];   out[2*N+2*i+1] = z[2*N+2*src+1];
    }
}
static void build_P(double* P) {           // matrix form of S, for the Jacobian
    for (int i = 0; i < NR*NR; ++i) P[i] = 0.0;
    for (int i = 0; i < N; ++i) {
        int src = (i + N - 1) % N;
        P[(2*i)*NR       + 2*src]       = 1.0;  P[(2*i+1)*NR     + 2*src+1]     = 1.0;
        P[(2*N+2*i)*NR   + 2*N+2*src]   = 1.0;  P[(2*N+2*i+1)*NR + 2*N+2*src+1] = 1.0;
    }
}

// Dense linear solve A x = b (n×n), Gaussian elimination with partial pivoting. A,b clobbered.
static bool solve(int n, double* A, double* b, double* x) {
    for (int col = 0; col < n; ++col) {
        int piv = col; double mx = std::fabs(A[col*n+col]);
        for (int r = col+1; r < n; ++r) { double v = std::fabs(A[r*n+col]); if (v > mx) { mx = v; piv = r; } }
        if (mx < 1e-300) return false;
        if (piv != col) { for (int k=0;k<n;++k) std::swap(A[col*n+k],A[piv*n+k]); std::swap(b[col],b[piv]); }
        for (int r = col+1; r < n; ++r) {
            double f = A[r*n+col]/A[col*n+col];
            for (int k = col; k < n; ++k) A[r*n+k] -= f*A[col*n+k];
            b[r] -= f*b[col];
        }
    }
    for (int r = n-1; r >= 0; --r) { double s = b[r]; for (int k=r+1;k<n;++k) s -= A[r*n+k]*x[k]; x[r] = s/A[r*n+r]; }
    return true;
}

RefineResult refine(const System& sys, State& s, double T, int max_iters, double tol) {
    const int NU  = NR;        // 12: state only. The period T is fixed at the canonical value,
                               // so the refinement finds the eight AT that period (matching the
                               // literature E), not merely some eight near the descent's scale.
    const int NST = 2500;      // RK4 substeps over T/3 (accuracy floor of the residual)
    double U[NR]; state_to_z(s, U);
    double P[NR*NR]; build_P(P);

    auto residual_and_jac = [&](const double* Uc, double* G, double* J) -> double {
        double z[NR]; for (int i=0;i<NR;++i) z[i]=Uc[i];
        double Phi[NR*NR]; flow(sys, z, T/3.0, NST, Phi);      // z <- φ_{T/3}(Z), period fixed
        double Sz[NR]; apply_S(Uc, Sz);
        double n = 0;
        for (int r=0;r<NR;++r) { G[r] = z[r]-Sz[r]; n += G[r]*G[r]; }
        for (int r=0;r<NR;++r) for (int c=0;c<NR;++c) J[r*NU+c] = Phi[r*NR+c] - P[r*NR+c];
        return std::sqrt(n);
    };
    auto residual_only = [&](const double* Uc, double* G) -> double {
        double z[NR]; for (int i=0;i<NR;++i) z[i]=Uc[i];
        flow(sys, z, T/3.0, NST, nullptr);
        double Sz[NR]; apply_S(Uc, Sz);
        double n = 0; for (int r=0;r<NR;++r) { G[r]=z[r]-Sz[r]; n += G[r]*G[r]; }
        return std::sqrt(n);
    };

    double G[NR], J[NR*(NR+1)];
    double r = residual_and_jac(U, G, J);
    const double res0 = r;
    double lambda = 1e-3;
    int it = 0;
    for (; it < max_iters && r > tol; ++it) {
        double JtJ[(NR+1)*(NR+1)], Jtb[NR+1];
        for (int a=0;a<NU;++a) {
            Jtb[a] = 0.0; for (int rr=0;rr<NR;++rr) Jtb[a] += J[rr*NU+a]*G[rr];
            for (int b=0;b<NU;++b) { double sacc=0; for (int rr=0;rr<NR;++rr) sacc += J[rr*NU+a]*J[rr*NU+b]; JtJ[a*NU+b]=sacc; }
        }
        bool stepped = false;
        for (int tries = 0; tries < 40 && !stepped; ++tries) {
            double A[(NR+1)*(NR+1)], b[NR+1], du[NR+1];
            for (int a=0;a<NU;++a) { for (int bb=0;bb<NU;++bb) A[a*NU+bb]=JtJ[a*NU+bb];
                A[a*NU+a] += lambda*(JtJ[a*NU+a] + 1e-9); b[a] = -Jtb[a]; }
            if (!solve(NU, A, b, du)) { lambda *= 4; continue; }
            double Ut[NR+1]; for (int i=0;i<NU;++i) Ut[i] = U[i]+du[i];
            double Gt[NR]; double rt = residual_only(Ut, Gt);
            if (rt < r) { for (int i=0;i<NU;++i) U[i]=Ut[i]; r = residual_and_jac(U,G,J);
                          lambda = std::max(lambda*0.4, 1e-12); stepped = true; }
            else lambda *= 4.0;
        }
        if (!stepped) break;
    }

    double zf[NR]; for (int i=0;i<NR;++i) zf[i]=U[i]; double Tref = T;
    z_to_state(zf, s);

    // Closure over one full refined period with the animation integrator (Yoshida-4).
    State s0 = s, st = s;
    long nst = 200000; double h = Tref / nst;
    for (long k=0;k<nst;++k) yoshida4_step(sys, st, h);
    double closure = 0.0;
    for (int i=0;i<N;++i) closure = std::max(closure, (st.x[i]-s0.x[i]).length());

    RefineResult R;
    R.iters = it; R.residual0 = res0; R.residual1 = r; R.closure = closure;
    R.energy = total_energy(sys, s0); R.angmom = angular_momentum(sys, s0);
    R.converged = (r < tol * 100.0);
    return R;
}

}  // namespace choreo
