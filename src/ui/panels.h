#pragma once
#include <vector>
#include "core/integrate.h"
#include "core/curve.h"        // ChoreographyCurve -- the loop the discovery engine relaxes
#include "core/variational.h"  // RefineResult -- the Newton refinement story

// The Dear ImGui panels and the docking layout that arranges them, plus AppState -- the
// small piece of state the whole studio shares. The central docking node is left
// transparent (pass-through) so the OpenGL view shows through behind the panels.
//
// Choreo has two modes, and AppState holds both:
//   Discovering -- a rough closed curve is relaxed down the action gradient, live, until
//                  it becomes a true choreography (this is the whole point of Choreo).
//   Animating   -- a found orbit is propagated with the symplectic core and the three
//                  bodies dance it forever with energy bounded.
// The bridge between them is one line: setOrbit(app, state, sys, curve.T). A person crosses
// it by pressing "Animate (approximate)" -- which feeds the raw descent state -- or "Refine
// to exact", which feeds the Newton-refined, machine-precision state through the same seam.

enum class Mode { Discovering, Animating };

// Which orbit is loaded for animation -- so the panel can say plainly whether you are
// watching the rough descent result, the exact Newton-refined one, or the canonical eight.
enum class OrbitKind { None, Approx, Refined, Canonical };

struct AppState {
    Mode mode = Mode::Discovering;   // studio opens on the discovery of the eight
    OrbitKind orbitKind = OrbitKind::None;   // what the animator is currently showing

    // ================= Animation side (the symplectic dance) =================
    choreo::System system;   // G, masses, softening (DESIGN §2: default G=m=1, eps=0)
    choreo::State  state;     // current dynamical state, advanced by the integrator
    choreo::State  state0;    // the seed to reset to (set whenever an orbit is loaded)
    double         period = 6.32591398;  // one period of the loaded orbit

    // Bumped whenever a new dance begins (load / animate-discovered / reset). The app
    // loop watches this to clear the renderer's trails and rewind its accumulators, so
    // the panels never need a handle to the renderer.
    unsigned orbitGen = 0;

    bool   playing = true;
    float  speed   = 1.0f;    // simulation-seconds advanced per wall-second
    double simTime = 0.0;     // simulation time since the last reset

    // E0 is the energy of the seed, captured when an orbit is loaded, so the panel can
    // show the *drift* from it -- a symplectic integrator keeps it bounded, and the
    // viewer sees that with their own eyes (the number and the little plot).
    double E0 = 0.0;
    std::vector<float> driftHistory;   // recent E(t)-E0 samples, for the drift sparkline

    // ================= Discovery side (relaxing the curve) =================
    choreo::ChoreographyCurve curve;   // the single shared loop being relaxed
    int    seedM       = 90;           // samples in the seed (snapped to a multiple of 3)
    double seedT       = 6.32591398;   // period of the seed (the eight's T)
    float  seedPerturb = 0.0f;         // extra random wobble added to the seed, 0 = clean
    double alpha       = 1e-3;         // descent trial step, adapted in place each step
    bool   discovering = true;         // is the descent running? (studio opens relaxing)
    bool   converged   = false;        // gradient fell below tolerance
    int    iters       = 0;            // descent steps taken since the last seed
    double action      = 0.0;          // current discrete action A_h (falls as it relaxes)
    double gradNorm    = 1e9;           // current |grad|, shrinks toward a critical point
    double descentRate = 220.0;        // descent steps per wall-second (watchable pacing)

    // ================= Refinement side (Newton snap to exact) =================
    // The story of the last "Refine to exact": a before/after the panel shows so the
    // viewer SEES the orbit go from approximate (closure ~5e-2, E ~-1.2934) to the exact
    // figure-eight (closure ~1e-11, E -1.28714200, L ~0). E/L "before" are captured from
    // the descent orbit just before the Newton solve; the rest come from RefineResult.
    bool                 hasRefine = false;
    choreo::RefineResult lastRefine{};
    double refineEbefore = 0.0;
    double refineLbefore = 0.0;

    // ================= Shared view fit (handed to the renderer) =================
    // Set from the seed curve while discovering, and re-measured from the propagated
    // orbit when one is animated -- so the camera always frames whatever is on screen.
    Vec2 fitCenter{0.0, 0.0};
    Vec2 fitHalf{1.2, 0.5};

    // The open central dock-node rectangle (window points), filled by drawUi from the live
    // dock layout. The app points the GL viewport here so the whole dance stays clear of
    // the panels rather than hiding half the curve behind them.
    Vec2 viewPos{0.0, 0.0};
    Vec2 viewSize{0.0, 0.0};
};

// ---- The animation seam (unchanged): install a found orbit and animate it. ----
// setOrbit is the pure seam: capture E0, rewind the clock, measure the view fit. It does
// NOT touch the mode flag (mode is a UI concern), so a future refinement stage can call
// it freely. loadFigureEight is v1's shortcut to the canonical eight (DESIGN §2.9).
void setOrbit(AppState& app, const choreo::State& seed, const choreo::System& sys,
              double period);
void loadFigureEight(AppState& app);
void resetAnimation(AppState& app);   // rewind to the seed; caller clears renderer trails

// ---- The discovery seam. ----
// seedDiscovery builds a fresh rough loop (figure_eight_seed + optional perturbation),
// projects out its centre of mass, and frames it. animateDiscovered crosses to Animating
// by handing the current curve's *approximate* state to setOrbit.
void seedDiscovery(AppState& app);
void animateDiscovered(AppState& app);

// ---- The refinement seam. ----
// refineAndAnimate takes the discovered curve's state, runs Newton refinement (in place,
// period fixed at curve.T) to snap it to the exact figure-eight, records the before/after
// story, and animates the *refined* orbit through the same setOrbit seam.
void refineAndAnimate(AppState& app);

// Draw the whole UI for one frame. The panels act on AppState directly (seed, relax,
// animate, reset, load-eight are all pure state changes); the app loop only watches
// AppState::orbitGen to clear the renderer's trails when a new dance begins.
void drawUi(AppState& app, float fps);
