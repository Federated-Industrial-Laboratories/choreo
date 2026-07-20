#include "ui/panels.h"
#include "core/minimize.h"     // figure_eight_seed, minimize_step
#include "core/action.h"       // action, project_out_com
#include "core/variational.h"  // refine (Newton single-shooting)
#include "imgui.h"
#include "imgui_internal.h"   // DockBuilder lives here
#include <algorithm>
#include <cmath>
#include <random>

// Bounds for the descent-pace slider (SliderScalar takes addresses, so these are named).
static const double kPaceMin = 10.0;
static const double kPaceMax = 1500.0;

// ============================================================================
//  The animation seam: loading, resetting, and fitting an orbit.
// ============================================================================

// Frame a bounding box (centre + half-extents) into the shared fit fields, with margin.
static void setFit(AppState& app, double minx, double maxx, double miny, double maxy) {
    app.fitCenter = {0.5 * (minx + maxx), 0.5 * (miny + maxy)};
    double hx = std::max(1e-6, 0.5 * (maxx - minx));
    double hy = std::max(1e-6, 0.5 * (maxy - miny));
    const double margin = 1.14;
    app.fitHalf = {hx * margin, hy * margin};
}

void setOrbit(AppState& app, const choreo::State& seed, const choreo::System& sys,
              double period) {
    app.system = sys;
    app.state0 = seed;
    app.state  = seed;
    app.period = period;
    app.simTime = 0.0;
    app.E0 = choreo::total_energy(sys, seed);
    app.driftHistory.clear();
    ++app.orbitGen;   // a new dance begins -- the app will clear the renderer's trails

    // Measure the view-fit box by propagating a throwaway copy one full period and taking
    // the bounding box of every body position along the way. The camera frames whatever
    // orbit is loaded -- the eight now, a discovered orbit later -- with no hardcoded
    // extent. A fine step is fine here: it runs once, per load.
    choreo::State s = seed;
    double minx = 1e30, maxx = -1e30, miny = 1e30, maxy = -1e30;
    auto swallow = [&](const choreo::State& st) {
        for (int i = 0; i < choreo::N; ++i) {
            minx = std::min(minx, st.x[i].x);  maxx = std::max(maxx, st.x[i].x);
            miny = std::min(miny, st.x[i].y);  maxy = std::max(maxy, st.x[i].y);
        }
    };
    swallow(s);
    const int    samples = 2000;
    const double h = period / (double)samples;
    for (int k = 0; k < samples; ++k) { choreo::yoshida4_step(sys, s, h); swallow(s); }
    setFit(app, minx, maxx, miny, maxy);
}

void loadFigureEight(AppState& app) {
    // Canonical equal-mass figure-eight (DESIGN §2.9; Chenciner-Montgomery / Simo). COM at
    // the origin, angular momentum zero, energy ~ -1.28714199. The exact ICs
    // test_integrate.cpp checks the symplectic core against -- the verified reference.
    choreo::State eight;
    eight.x[0] = {-0.97000436,  0.24308753};
    eight.x[1] = { 0.97000436, -0.24308753};
    eight.x[2] = { 0.0,          0.0        };
    eight.v[0] = { 0.4662036850, 0.4323657300};
    eight.v[1] = { 0.4662036850, 0.4323657300};
    eight.v[2] = {-0.93240737,  -0.86473146 };

    choreo::System sys;   // G = 1, m = {1,1,1}, softening = 0 -- the exact potential
    setOrbit(app, eight, sys, 6.32591398);
}

void resetAnimation(AppState& app) {
    app.state = app.state0;
    app.simTime = 0.0;
    app.driftHistory.clear();
    ++app.orbitGen;   // rewind the dance -- trails clear too
    // E0, the loaded orbit, and the fit stay put -- only the clock and the trail rewind.
}

// ============================================================================
//  The discovery seam: seeding a rough loop and crossing to animation.
// ============================================================================

void seedDiscovery(AppState& app) {
    // M must be divisible by 3 for the Z3 stagger (curve.h check()). Snap it.
    int M = app.seedM - (app.seedM % 3);
    if (M < 6) M = 6;
    app.seedM = M;

    app.curve = choreo::figure_eight_seed(M, app.seedT);

    // Optional extra wobble on the seed, so the descent has something visible to clean up.
    // Small, so the loop stays in the eight's braid class (a big kick could leave it).
    if (app.seedPerturb > 0.0f) {
        static std::mt19937 rng(std::random_device{}());
        std::uniform_real_distribution<double> d(-app.seedPerturb, app.seedPerturb);
        for (Vec2& p : app.curve.q) { p.x += d(rng); p.y += d(rng); }
    }

    // COM = 0 is an extra condition, not automatic from Z3 (action.h / DESIGN §2.4): impose
    // it once on the seed so the loop starts centred, matching how test_minimize seeds.
    choreo::project_out_com(app.curve);

    app.mode        = Mode::Discovering;
    app.discovering = true;
    app.converged   = false;
    app.iters       = 0;
    app.alpha       = 1e-3;
    app.action      = choreo::action(app.system, app.curve);
    app.gradNorm    = 1e9;
    app.hasRefine   = false;   // the previous refine belonged to the old orbit

    // Frame the seed from its own sample bounding box; the loop only shrinks toward the
    // eight from here, so this framing holds without jitter as it relaxes.
    double minx = 1e30, maxx = -1e30, miny = 1e30, maxy = -1e30;
    for (const Vec2& p : app.curve.q) {
        minx = std::min(minx, p.x);  maxx = std::max(maxx, p.x);
        miny = std::min(miny, p.y);  maxy = std::max(maxy, p.y);
    }
    setFit(app, minx, maxx, miny, maxy);
}

void animateDiscovered(AppState& app) {
    // The one-line bridge: expand the discovered curve at sample 0 to a full three-body
    // state (positions + central-difference velocities) and hand it to the animator. The
    // curve is only descent-relaxed (closes to ~5e-2), so this is an honest *approximate*
    // eight; "Refine to exact" below tightens it. Same seam.
    setOrbit(app, app.curve.state_at(0), app.system, app.curve.T);
    app.orbitKind = OrbitKind::Approx;
    app.mode = Mode::Animating;
}

void refineAndAnimate(AppState& app) {
    // Take the discovered orbit's state and snap it to the exact figure-eight with Newton
    // single-shooting (STM differential correction, period fixed). Fast (~0.1s), so it runs
    // synchronously right here on the click. Capture E and L *before* the solve so the panel
    // can show the before/after; then animate the *refined* state through the same seam.
    choreo::State s = app.curve.state_at(0);
    app.refineEbefore = choreo::total_energy(app.system, s);
    app.refineLbefore = choreo::angular_momentum(app.system, s);
    app.lastRefine = choreo::refine(app.system, s, app.curve.T);
    app.hasRefine = true;

    setOrbit(app, s, app.system, app.curve.T);   // s is now the refined, exact orbit
    app.orbitKind = OrbitKind::Refined;
    app.mode = Mode::Animating;
}

// Smallest distance between any two bodies, over the whole curve -- a collision-avoidance
// honesty readout for the descent (it should stay comfortably positive).
static double minPairDistance(const choreo::ChoreographyCurve& c) {
    double best = 1e30;
    const int M = c.M();
    for (int k = 0; k < M; ++k)
        for (int i = 0; i < choreo::N; ++i)
            for (int j = i + 1; j < choreo::N; ++j)
                best = std::min(best, (c.body_pos(i, k) - c.body_pos(j, k)).length());
    return best;
}

// ============================================================================
//  The docking layout and the panels.
// ============================================================================

// First-run layout: a slim right column. Discover and Animation share the top node as
// tabs (the two modes of the one workflow); About sits below. The wide centre is left
// open for the curve / dance to show through.
static void buildDefaultLayout(ImGuiID dockId, ImVec2 size) {
    ImGui::DockBuilderRemoveNode(dockId);
    ImGui::DockBuilderAddNode(dockId,
        ImGuiDockNodeFlags_PassthruCentralNode | ImGuiDockNodeFlags_DockSpace);
    ImGui::DockBuilderSetNodeSize(dockId, size);

    ImGuiID center = dockId;
    ImGuiID right  = ImGui::DockBuilderSplitNode(center, ImGuiDir_Right, 0.27f, nullptr, &center);
    ImGuiID rightBottom = ImGui::DockBuilderSplitNode(right, ImGuiDir_Down, 0.34f, nullptr, &right);

    ImGui::DockBuilderDockWindow("Discover",  right);
    ImGui::DockBuilderDockWindow("Animation", right);   // tabbed with Discover
    ImGui::DockBuilderDockWindow("About",     rightBottom);
    ImGui::DockBuilderFinish(dockId);
}

// ---- The Discover panel: seed a rough loop and relax it into the eight. ----
static void drawDiscoverPanel(AppState& app) {
    if (ImGui::Begin("Discover")) {
        ImGui::TextWrapped(
            "Relax a rough closed loop down the gradient of the gravitational action "
            "until it becomes a true choreography. Watch the action fall.");
        ImGui::Spacing();

        ImGui::SeparatorText("Seed");
        ImGui::SliderInt("samples M", &app.seedM, 12, 240);
        app.seedM -= (app.seedM % 3);                 // keep M divisible by 3, live
        ImGui::SliderFloat("wobble", &app.seedPerturb, 0.0f, 0.15f, "%.3f");
        if (ImGui::Button("Seed a fresh loop", ImVec2(-FLT_MIN, 0))) seedDiscovery(app);

        ImGui::Spacing();
        ImGui::SeparatorText("Relax");
        const bool done = app.converged;
        ImGui::BeginDisabled(done);
        if (ImGui::Button(app.discovering ? "Pause" : "Start", ImVec2(84, 0)))
            app.discovering = !app.discovering;
        ImGui::SameLine();
        if (ImGui::Button("Step", ImVec2(84, 0))) {
            choreo::StepInfo si = choreo::minimize_step(app.system, app.curve, app.alpha);
            app.action = si.action; app.gradNorm = si.grad_norm; ++app.iters;
            if (si.grad_norm < 1e-3) { app.converged = true; app.discovering = false; }
        }
        ImGui::EndDisabled();
        ImGui::SliderScalar("pace", ImGuiDataType_Double, &app.descentRate,
                            &kPaceMin, &kPaceMax, "%.0f it/s");

        ImGui::Spacing();
        ImGui::SeparatorText("Convergence");
        ImGui::Text("iteration   %6d", app.iters);
        ImGui::Text("action A    %9.5f", app.action);
        ImGui::TextDisabled("(the figure-eight sits near 24.4)");
        ImGui::Text("grad norm   %9.3e", app.gradNorm);
        ImGui::Text("step alpha  %9.3e", app.alpha);
        if (app.curve.M() >= 3)
            ImGui::Text("min sep     %9.4f", minPairDistance(app.curve));
        if (done)
            ImGui::TextColored(ImVec4(0.45f, 0.9f, 0.5f, 1.0f),
                               "converged - a true choreography");

        ImGui::Spacing();
        ImGui::SeparatorText("Take it to the dance");

        // Two honest choices. Animate the raw descent orbit (approximate: closes to ~5e-2,
        // energy a touch off), or first snap it to the exact eight with Newton refinement.
        // The contrast between the two is the point -- it is why refinement earns its place.
        if (ImGui::Button("Animate (approximate)", ImVec2(-FLT_MIN, 0))) {
            animateDiscovered(app);
            ImGui::SetWindowFocus("Animation");
        }
        ImGui::BeginDisabled(!done);
        if (ImGui::Button("Refine to exact, then animate", ImVec2(-FLT_MIN, 0))) {
            refineAndAnimate(app);
            // Land on the Animation tab: it holds the playback controls, the live energy
            // readout, and (for a refined orbit) the before/after story of the Newton solve.
            // Focusing it is also what makes the central GL view render in Animating mode.
            ImGui::SetWindowFocus("Animation");
        }
        ImGui::EndDisabled();
        if (!done)
            ImGui::TextDisabled("(refine unlocks once the descent converges)");
    }
    ImGui::End();
}

// The before/after of the last Newton solve, shown in the Animation panel when the orbit
// on screen is the refined one -- so the viewer sees it went from approximate to exact.
static void drawRefineReadout(const AppState& app) {
    if (!app.hasRefine || app.orbitKind != OrbitKind::Refined) return;
    const choreo::RefineResult& r = app.lastRefine;
    ImGui::Spacing();
    ImGui::SeparatorText("Newton refinement");
    ImGui::Text("iterations   %d", r.iters);
    ImGui::Text("residual   %8.1e  ->  %8.1e", r.residual0, r.residual1);
    ImGui::Text("closure    %8.1e   (over one period)", r.closure);
    ImGui::Text("energy E   %+.6f  ->  %+.6f", app.refineEbefore, r.energy);
    ImGui::Text("ang.mom L  %+8.1e  ->  %+8.1e", app.refineLbefore, r.angmom);
    if (r.converged)
        ImGui::TextColored(ImVec4(0.45f, 0.9f, 0.5f, 1.0f),
                           "snapped to the exact figure-eight");
    else
        ImGui::TextColored(ImVec4(0.95f, 0.7f, 0.3f, 1.0f),
                           "did not fully converge - try re-seeding");
}

// ---- The Animation panel: play the found orbit, watch energy stay bounded. ----
static void drawAnimationPanel(AppState& app) {
    if (ImGui::Begin("Animation")) {
        // Until an orbit has actually been loaded (orbitGen bumps on the first load),
        // app.state is empty and its energy is meaningless -- show the way in, not a NaN.
        if (app.orbitGen == 0) {
            ImGui::TextWrapped("Nothing is dancing yet.");
            ImGui::Spacing();
            ImGui::TextWrapped("Relax a loop in the Discover tab, then animate it "
                               "(approximate) or refine it to exact -- or just:");
            if (ImGui::Button("Load canonical eight", ImVec2(-FLT_MIN, 0))) {
                loadFigureEight(app);
                app.orbitKind = OrbitKind::Canonical;
                app.mode = Mode::Animating;
            }
            ImGui::End();
            return;
        }

        const double E    = choreo::total_energy(app.system, app.state);
        const double dE   = E - app.E0;
        const double L    = choreo::angular_momentum(app.system, app.state);
        const double phase = app.period > 0.0
            ? std::fmod(app.simTime, app.period) / app.period : 0.0;

        // Rolling history of the energy drift, for the little plot.
        app.driftHistory.push_back((float)dE);
        const size_t kHist = 320;
        if (app.driftHistory.size() > kHist)
            app.driftHistory.erase(app.driftHistory.begin(),
                                   app.driftHistory.begin() + (app.driftHistory.size() - kHist));

        if (ImGui::Button(app.playing ? "Pause" : "Play", ImVec2(72, 0)))
            app.playing = !app.playing;
        ImGui::SameLine();
        if (ImGui::Button("Reset", ImVec2(72, 0))) resetAnimation(app);
        ImGui::SameLine();
        if (ImGui::Button("< Discover", ImVec2(-FLT_MIN, 0))) {
            app.mode = Mode::Discovering;
            ImGui::SetWindowFocus("Discover");
        }

        ImGui::SliderFloat("speed", &app.speed, 0.05f, 4.0f, "%.2f x");
        if (ImGui::Button("Load canonical eight", ImVec2(-FLT_MIN, 0))) {
            loadFigureEight(app);
            app.orbitKind = OrbitKind::Canonical;
            app.mode = Mode::Animating;
        }

        // Say plainly which orbit is on screen -- the honesty that makes the approximate /
        // refined contrast legible (the energy readout below then confirms it in numbers).
        const char* kindStr =
            app.orbitKind == OrbitKind::Refined   ? "refined (Newton-exact)" :
            app.orbitKind == OrbitKind::Canonical ? "canonical eight (reference)" :
            app.orbitKind == OrbitKind::Approx    ? "approximate (descent only)" : "-";
        ImGui::Text("orbit: %s", kindStr);

        drawRefineReadout(app);   // before/after -- prominent, right where you land

        ImGui::Spacing();
        ImGui::SeparatorText("The dance");
        ImGui::Text("sim time   %8.3f", app.simTime);
        ImGui::Text("period     %8.3f", app.period);
        ImGui::Text("laps       %8.2f", app.period > 0.0 ? app.simTime / app.period : 0.0);
        ImGui::ProgressBar((float)phase, ImVec2(-FLT_MIN, 0), "phase");

        ImGui::Spacing();
        ImGui::SeparatorText("Conserved quantities");
        // Yoshida-4 is symplectic: the energy error is *bounded* (it oscillates, it does
        // not drift secularly), which is exactly why the dance is watchable forever. The
        // drift number and the plot make that visible.
        ImGui::Text("energy  E      % .9f", E);
        ImGui::Text("        E0     % .9f", app.E0);
        ImGui::Text("drift E-E0     % .3e", dE);
        ImGui::Text("ang. mom. L    % .3e", L);

        if (!app.driftHistory.empty()) {
            float amax = 1e-12f;
            for (float v : app.driftHistory) amax = std::max(amax, std::fabs(v));
            float scale = amax * 1.3f;
            ImGui::PlotLines("##drift", app.driftHistory.data(),
                             (int)app.driftHistory.size(), 0,
                             "E - E0 (symplectic: bounded)", -scale, scale, ImVec2(-FLT_MIN, 48));
        }
    }
    ImGui::End();
}

void drawUi(AppState& app, float fps) {
    // A full-viewport, invisible host window holds the dockspace. Its central node is
    // pass-through, so the OpenGL view shows through behind the panels.
    ImGuiViewport* vp = ImGui::GetMainViewport();
    ImGui::SetNextWindowPos(vp->WorkPos);
    ImGui::SetNextWindowSize(vp->WorkSize);
    ImGui::SetNextWindowViewport(vp->ID);
    ImGuiWindowFlags host =
        ImGuiWindowFlags_NoTitleBar | ImGuiWindowFlags_NoCollapse |
        ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoMove |
        ImGuiWindowFlags_NoBringToFrontOnFocus | ImGuiWindowFlags_NoNavFocus |
        ImGuiWindowFlags_NoBackground | ImGuiWindowFlags_NoDocking;

    ImGui::PushStyleVar(ImGuiStyleVar_WindowRounding, 0.0f);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0.0f);
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0.0f, 0.0f));
    ImGui::Begin("##ChoreoDockHost", nullptr, host);
    ImGui::PopStyleVar(3);

    ImGuiID dockId = ImGui::GetID("ChoreoDockspace");
    ImGui::DockSpace(dockId, ImVec2(0.0f, 0.0f), ImGuiDockNodeFlags_PassthruCentralNode);

    static bool built = false;
    if (!built) { built = true; buildDefaultLayout(dockId, vp->WorkSize); }

    // The open central node is where the GL view should go, so the dance is never hidden
    // behind a panel. Hand its rectangle (window points) to the app, which aims the GL
    // viewport there. One frame stale on a resize -- imperceptible.
    if (ImGuiDockNode* central = ImGui::DockBuilderGetCentralNode(dockId)) {
        if (central->Size.x > 0.0f && central->Size.y > 0.0f) {
            app.viewPos  = {central->Pos.x,  central->Pos.y};
            app.viewSize = {central->Size.x, central->Size.y};
        }
    }
    ImGui::End();

    drawDiscoverPanel(app);
    drawAnimationPanel(app);

    // ---- About / the one idea ----
    if (ImGui::Begin("About")) {
        ImGui::TextUnformatted("Choreo - three bodies, one curve");
        ImGui::Separator();
        ImGui::TextWrapped(
            "Three equal masses chase each other around a single shared closed curve, "
            "each a third of a period behind the last. That is a choreography, and the "
            "figure-eight is the famous one.");
        ImGui::Spacing();
        ImGui::TextWrapped(
            "Discover relaxes a rough loop down the action gradient until it becomes a "
            "true orbit; Refine snaps that approximate orbit to the exact figure-eight with "
            "Newton single-shooting; Animate propagates it with a symplectic integrator so "
            "the energy stays bounded and the dance never falls apart.");
        ImGui::Spacing();
        ImGui::TextDisabled("drag the panels anywhere - the layout is yours");
        ImGui::Text("%.0f fps", fps);
    }
    ImGui::End();
}
