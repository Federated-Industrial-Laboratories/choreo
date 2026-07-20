#pragma once
#include <deque>
#include "core/integrate.h"
#include "core/curve.h"   // ChoreographyCurve -- the loop drawn while discovering

// Draws the choreography with plain, legible immediate-mode OpenGL. Two things it can
// show, one per studio mode:
//   draw(state)     -- Animating: the three bodies as filled discs in distinct colours,
//                      and the shared curve as a fading comet-trail behind each one.
//   drawCurve(curve)-- Discovering: the single shared loop being relaxed, as a closed
//                      polyline, with the three T/3-staggered body positions marked, so
//                      the wobble is visibly becoming the eight.
// Immediate-mode GL is used on purpose -- for a flat 2D picture it is short and clear,
// and it costs nothing worth saving. All the correctness lives in src/core/.
class Renderer {
public:
    // Frame the content into a pixel viewport rectangle -- the open central dock area, so
    // the dance stays clear of the panels. center/half are the content bounding box (from
    // AppState); the rectangle's aspect drives the correction so the picture is never
    // squashed. winWidth/winHeight (window points) are kept for mapping the mouse cursor
    // once a future seed/drag interaction wants it.
    void setViewport(int vpX, int vpY, int vpWidth, int vpHeight,
                     int winWidth, int winHeight, Vec2 center, Vec2 half);

    // --- Animating ---
    // Remember the current body positions as the next point on each trail. Call this as
    // the simulation advances (not once per frame) so the trail spacing is even.
    void recordTrail(const choreo::State& state);
    void clearTrails();
    void draw(const choreo::State& state, float timeNow);

    // --- Discovering ---
    // Draw the loop being relaxed: the M samples as a closed polyline plus the three
    // staggered body markers. No trails -- the curve itself is the thing to watch.
    void drawCurve(const choreo::ChoreographyCurve& curve);

    // Turn a window pixel (top-left origin, as GLFW reports the cursor) into a world
    // coordinate. Unused by the shell today; here for the future Seed panel, where a
    // person will draw a rough loop with the mouse.
    Vec2 screenToWorld(double px, double py) const;

private:
    void applyView();   // set the GL viewport + orthographic camera + blending for a frame

    std::deque<Vec2> trail_[choreo::N];
    static const size_t kTrailMax = 900;   // points kept per body (a bit over one lap)

    // The current orthographic window onto the world, in world units.
    double left_ = -1.4, right_ = 1.4, bottom_ = -0.9, top_ = 0.9;
    // The GL viewport rectangle, in framebuffer pixels (the open central dock area).
    int vpX_ = 0, vpY_ = 0, vpW_ = 1280, vpH_ = 720;
    int winW_ = 1280, winH_ = 720;  // window points -- for mapping the mouse cursor
};
