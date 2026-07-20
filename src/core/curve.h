#pragma once
#include <vector>
#include <cassert>
#include "core/vec2.h"
#include "core/integrate.h"   // State, N — the full-system types a curve expands into

// A choreography curve: the SINGLE closed planar curve q(t) that all three equal masses
// share, sampled at M points, plus the period T. The three bodies are the same curve
// staggered by T/3 (DESIGN §2.2): body i runs q(t − i·T/3). So the entire three-body
// path is encoded in these M points — that collapse from three curves to one is the
// whole point of the choreography idea, and is what makes the discovery cheap.
namespace choreo {

// Index convention — stated once here, obeyed everywhere, because an off-by-M/3 in this
// mapping is the classic silent bug (it still "looks like" a gradient): the pre-flight
// audit's M1. All position access goes through sample_index / body_pos so the convention
// lives in exactly one place.
//
//   body i ∈ {0,1,2} at time-sample k ∈ {0..M−1} sits at q[(k − i·M/3) mod M].
//
// This is the direct discretisation of DESIGN §2.2 with 0-based body labels:
//   x_0(t)=q(t),   x_1(t)=q(t−T/3),   x_2(t)=q(t−2T/3).
// (DESIGN §2.3 writes the reduced index with the opposite shift sign, q_{(k+(i−1)M/3)};
//  that is a benign relabelling — it just runs the three bodies around the loop in the
//  other cyclic order, giving the same curve and the same action. We follow §2.2, as the
//  build brief directs, and keep the gradient's gather consistent with it.)
struct ChoreographyCurve {
    std::vector<Vec2> q;   // the M shared samples q_0 .. q_{M−1}
    double T = 1.0;        // the period; sample spacing is h = T/M

    int    M() const { return (int)q.size(); }
    double h() const { return T / (double)q.size(); }

    // The curve sample body i occupies at time-sample k, with periodic wraparound.
    int sample_index(int i, int k) const {
        const int m = (int)q.size();
        const int s = m / 3;                 // M/3, exact because 3 | M (see check())
        return ((k - i * s) % m + m) % m;    // floored mod: negative k wraps correctly
    }
    Vec2 body_pos(int i, int k) const { return q[sample_index(i, k)]; }

    // Expand to a full three-body State at time-sample k: positions are the three
    // phase-shifted samples; velocities are a symmetric central difference of the curve,
    // v_i(t_k) ≈ (x_{i,k+1} − x_{i,k−1}) / 2h. This is the seed handed to Newton
    // refinement (DESIGN §2.7); central difference is O(h²), enough to seed from.
    State state_at(int k) const {
        const double inv2h = 1.0 / (2.0 * h());
        State s;
        for (int i = 0; i < N; ++i) {
            s.x[i] = body_pos(i, k);
            s.v[i] = (body_pos(i, k + 1) - body_pos(i, k - 1)) * inv2h;
        }
        return s;
    }

    // The ℤ₃ reduction needs M divisible by 3 (each body's T/3 stagger must land on a
    // sample). Cheap invariant guard; call before any action/gradient work. In a Release
    // build (NDEBUG) asserts vanish, so this costs nothing there.
    void check() const {
        assert((int)q.size() >= 3 && "curve needs at least 3 samples");
        assert((int)q.size() % 3 == 0 && "M must be divisible by 3 for the Z3 stagger");
    }
};

}  // namespace choreo
