// Choreo -- an interactive studio for the periodic choreographies of the three-body
// problem. Three equal masses share one closed curve, a third of a period apart; the
// figure-eight is the famous one.
//
// This file is the loop that ties the parts together: the numerical core (src/core -- the
// discovery engine that relaxes a rough loop into a true orbit, and the symplectic
// integrator that then dances it), the OpenGL view (src/render), and the ImGui panels
// (src/ui). Read it top to bottom and you have the whole shape of the studio.
//
// There are two modes, and the loop does one or the other each frame:
//   Discovering -- step the action-gradient descent a few times (paced by wall-clock so
//                  it is watchable), and draw the curve as it tightens toward the eight.
//   Animating   -- advance the found orbit in fixed symplectic steps, record trails, and
//                  draw the three bodies dancing with energy bounded.
// The panels flip app.mode; the app watches app.orbitGen to know when a fresh dance began
// (so it can clear the renderer's trails). Newton refinement docks into this same loop.

#include <cstdio>
#include <GL/gl.h>
#include <GLFW/glfw3.h>

#include "imgui.h"
#include "backends/imgui_impl_glfw.h"
#include "backends/imgui_impl_opengl3.h"

#include "core/integrate.h"
#include "core/minimize.h"
#include "render/renderer.h"
#include "ui/panels.h"

static void onGlfwError(int code, const char* desc) {
    std::fprintf(stderr, "GLFW error %d: %s\n", code, desc);
}

int main() {
    glfwSetErrorCallback(onGlfwError);
    if (!glfwInit()) {
        std::fprintf(stderr, "Choreo: could not initialise GLFW.\n");
        return 1;
    }
    // A 3.0 context: new enough for the ImGui backend, old enough that the small bit of
    // immediate-mode GL the renderer uses still works.
    glfwWindowHint(GLFW_CONTEXT_VERSION_MAJOR, 3);
    glfwWindowHint(GLFW_CONTEXT_VERSION_MINOR, 0);

    GLFWwindow* window = glfwCreateWindow(
        1280, 720, "Choreo - three bodies, one curve", nullptr, nullptr);
    if (!window) {
        std::fprintf(stderr, "Choreo: could not create a window.\n");
        glfwTerminate();
        return 1;
    }
    glfwMakeContextCurrent(window);
    glfwSwapInterval(1);   // vsync

    // Dear ImGui.
    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImGuiIO& io = ImGui::GetIO();
    io.ConfigFlags |= ImGuiConfigFlags_DockingEnable;
    io.IniFilename = nullptr;   // start from our tidy default layout every launch
    ImGui::StyleColorsDark();
    ImGui_ImplGlfw_InitForOpenGL(window, true);
    ImGui_ImplOpenGL3_Init("#version 130");

    // The studio opens *on the discovery of the eight*: seed a rough loop, ready to relax.
    AppState app;
    seedDiscovery(app);
    Renderer renderer;
    unsigned lastOrbitGen = app.orbitGen;   // watch for a fresh dance to clear trails

    // Fixed-timestep integration for the animation: whatever the frame rate, the orbit
    // advances in steady slices of H simulation-seconds. Yoshida-4 at this step keeps the
    // figure-eight's energy bounded to ~1e-12, so the dance never falls apart on screen.
    // The panel "speed" only changes how much simulation-time we ask for each wall-second.
    const double H = 1.0e-3;          // integrator step, in simulation-seconds
    const double trailStride = 0.02;  // record a trail point every this much sim-time
    double accumulator  = 0.0;        // owed simulation-time (animation)
    double trailAccum   = 0.0;        // sim-time since the last trail point
    double descentAccum = 0.0;        // owed descent iterations (discovery)
    double lastTime = glfwGetTime();

    while (!glfwWindowShouldClose(window)) {
        glfwPollEvents();

        double now = glfwGetTime();
        double frameDt = now - lastTime;
        lastTime = now;
        if (frameDt > 0.05) frameDt = 0.05;   // don't let a stall explode the catch-up
        float fps = frameDt > 0.0 ? (float)(1.0 / frameDt) : 0.0f;

        int fbW, fbH, winW, winH;
        glfwGetFramebufferSize(window, &fbW, &fbH);   // pixels: GL viewport + aspect
        glfwGetWindowSize(window, &winW, &winH);        // points: dock rect + mouse mapping
        // Aim the GL viewport at the open central dock area (reported by drawUi last frame,
        // in window points), scaled to framebuffer pixels, so the whole dance stays clear
        // of the panels. Fall back to the full framebuffer before the layout exists.
        float sx = winW > 0 ? (float)fbW / (float)winW : 1.0f;
        float sy = winH > 0 ? (float)fbH / (float)winH : 1.0f;
        int vpw = (int)(app.viewSize.x * sx);
        int vph = (int)(app.viewSize.y * sy);
        int vpx = (int)(app.viewPos.x * sx);
        int vpy = fbH - (int)((app.viewPos.y + app.viewSize.y) * sy);  // GL origin is bottom-left
        if (vpw < 1 || vph < 1) { vpx = 0; vpy = 0; vpw = fbW; vph = fbH; }
        renderer.setViewport(vpx, vpy, vpw, vph, winW, winH, app.fitCenter, app.fitHalf);

        if (app.mode == Mode::Animating) {
            // --- Advance the orbit in fixed H slices ---
            if (app.playing) {
                accumulator += frameDt * (double)app.speed;
                int guard = 0;
                while (accumulator >= H && guard++ < 20000) {
                    choreo::yoshida4_step(app.system, app.state, H);
                    app.simTime += H;
                    accumulator -= H;
                    // Sample the trail on its own cadence, so spacing is even regardless
                    // of frame rate or speed.
                    trailAccum += H;
                    if (trailAccum >= trailStride) {
                        renderer.recordTrail(app.state);
                        trailAccum -= trailStride;
                    }
                }
                if (accumulator > H) accumulator = H;   // drop any leftover backlog
            }
        } else {
            // --- Relax the curve: descent steps paced by wall-clock, so the relaxation
            //     is watchable (not instant) and looks the same on a fast or slow machine.
            if (app.discovering && !app.converged) {
                descentAccum += frameDt * app.descentRate;
                int budget = (int)descentAccum;
                descentAccum -= budget;
                if (budget > 4000) budget = 4000;       // cap a long-stall catch-up
                for (int s = 0; s < budget; ++s) {
                    choreo::StepInfo si = choreo::minimize_step(app.system, app.curve, app.alpha);
                    app.action = si.action;
                    app.gradNorm = si.grad_norm;
                    ++app.iters;
                    if (si.grad_norm < 1e-3) { app.converged = true; app.discovering = false; break; }
                }
            } else {
                descentAccum = 0.0;
            }
        }

        // A fresh dance began (load / animate-discovered / reset): clear the stale trails
        // and rewind the loop's accumulators. One watch covers every path.
        if (app.orbitGen != lastOrbitGen) {
            lastOrbitGen = app.orbitGen;
            renderer.clearTrails();
            accumulator = 0.0;
            trailAccum  = 0.0;
        }

        // --- Draw the view (behind the panels) ---
        glViewport(0, 0, fbW, fbH);
        glClearColor(0.055f, 0.065f, 0.085f, 1.0f);
        glClear(GL_COLOR_BUFFER_BIT);
        if (app.mode == Mode::Animating) renderer.draw(app.state, (float)now);
        else                             renderer.drawCurve(app.curve);

        // --- Draw the UI on top ---
        ImGui_ImplOpenGL3_NewFrame();
        ImGui_ImplGlfw_NewFrame();
        ImGui::NewFrame();
        drawUi(app, fps);
        ImGui::Render();
        ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());

        glfwSwapBuffers(window);
    }

    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplGlfw_Shutdown();
    ImGui::DestroyContext();
    glfwDestroyWindow(window);
    glfwTerminate();
    return 0;
}
