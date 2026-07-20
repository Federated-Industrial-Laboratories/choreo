#pragma once
#include "core/vec2.h"

// Newtonian gravity for three equal point masses in the plane, and the symplectic
// integrators that propagate them. This is the "animation" and "closure test" half of
// Choreo (DESIGN.md §2.8): a found choreography is propagated here so the three bodies
// dance forever with energy staying bounded, and its periodicity is checked by whether
// the state returns to itself after one period.
//
// The integrators are *symplectic* on purpose. A generic Runge-Kutta would let energy
// drift secularly and the dance would slowly fall apart on screen; a symplectic method
// keeps a bounded "shadow" energy, so the orbit stays a closed dance indefinitely.
namespace choreo {

// v1 is the three-body problem. G and the masses are kept explicit rather than baked in,
// so the code reads as the physics and a future N-body extension is a small change.
constexpr int N = 3;

struct State {
    Vec2 x[N];   // positions
    Vec2 v[N];   // velocities
};

struct System {
    double G = 1.0;
    double m[N] = {1.0, 1.0, 1.0};
    // Optional Plummer softening (DESIGN §2.5): a *homotopy* parameter for the discovery
    // step, meant to be driven to 0, never a permanent fudge. 0 = the exact potential,
    // which is what the figure-eight is validated against.
    double softening = 0.0;
};

// Accelerations a_i = Σ_{j≠i} G m_j (x_j − x_i) / (|x_j − x_i|² + ε²)^(3/2).
void accelerations(const System& sys, const Vec2 x[N], Vec2 a[N]);

// One Yoshida 4th-order (Forest–Ruth) symplectic step of size h, in place. The workhorse.
void yoshida4_step(const System& sys, State& s, double h);

// One Störmer–Verlet (kick–drift–kick) 2nd-order symplectic step, in place. The simple
// reference the 4th-order method is built from; kept for cross-checking.
void verlet_step(const System& sys, State& s, double h);

// Diagnostics — the honesty instruments.
double kinetic_energy(const System& sys, const State& s);   // T = ½ Σ mᵢ|vᵢ|²  (≥ 0)
double potential_energy(const System& sys, const State& s); // V = −U = −Σ Gmᵢmⱼ/rᵢⱼ (≤ 0)
double total_energy(const System& sys, const State& s);     // H = T + V
double angular_momentum(const System& sys, const State& s); // z-component about the origin
Vec2   center_of_mass(const System& sys, const State& s);
Vec2   total_momentum(const System& sys, const State& s);

}  // namespace choreo
