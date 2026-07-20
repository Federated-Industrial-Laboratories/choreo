#include "render/renderer.h"
#include <GL/gl.h>
#include <algorithm>
#include <cmath>

static const float kTwoPi = 6.28318530718f;

// Distinct, well-separated colours for the three bodies -- warm amber, cool sky, soft
// rose. Chosen to stay legible against the dark background and apart from each other.
static const float kBody[choreo::N][3] = {
    {0.98f, 0.66f, 0.24f},   // body 0 -- amber
    {0.36f, 0.78f, 0.98f},   // body 1 -- sky
    {0.96f, 0.45f, 0.55f},   // body 2 -- rose
};

void Renderer::setViewport(int vpX, int vpY, int vpWidth, int vpHeight,
                           int winWidth, int winHeight, Vec2 center, Vec2 half) {
    vpX_ = vpX;  vpY_ = vpY;
    vpW_ = vpWidth  > 0 ? vpWidth  : 1;
    vpH_ = vpHeight > 0 ? vpHeight : 1;
    winW_ = winWidth  > 0 ? winWidth  : 1;
    winH_ = winHeight > 0 ? winHeight : 1;

    if (half.x < 1e-6) half.x = 1e-6;
    if (half.y < 1e-6) half.y = 1e-6;

    // Expand whichever axis the viewport is "longer" on, so the picture is never squashed
    // and the bodies stay round (widen the visible region rather than stretch the view).
    double windowAspect  = (double)vpW_ / (double)vpH_;
    double contentAspect = half.x / half.y;

    double halfW, halfH;
    if (windowAspect > contentAspect) {   // window wider than the content: show more X
        halfH = half.y;
        halfW = halfH * windowAspect;
    } else {                              // window taller: show more Y
        halfW = half.x;
        halfH = halfW / windowAspect;
    }
    const double m = 1.02;                // a hair of extra margin
    halfW *= m; halfH *= m;
    left_   = center.x - halfW;  right_ = center.x + halfW;
    bottom_ = center.y - halfH;  top_   = center.y + halfH;
}

Vec2 Renderer::screenToWorld(double px, double py) const {
    // The cursor arrives in window coordinates, so normalise by the window size, not the
    // framebuffer size -- they differ whenever the display is scaled (HiDPI).
    double u = px / (double)winW_;               // 0..1 left to right
    double v = py / (double)winH_;               // 0..1 top to bottom
    double x = left_ + u * (right_ - left_);
    double y = top_  - v * (top_ - bottom_);     // window y is flipped from world y
    return {x, y};
}

void Renderer::recordTrail(const choreo::State& state) {
    for (int i = 0; i < choreo::N; ++i) {
        trail_[i].push_back(state.x[i]);
        if (trail_[i].size() > kTrailMax) trail_[i].pop_front();
    }
}

void Renderer::clearTrails() {
    for (int i = 0; i < choreo::N; ++i) trail_[i].clear();
}

// Set the GL viewport, the orthographic camera, and alpha blending for one frame. Shared
// by draw() and drawCurve() so the two modes see exactly the same camera.
void Renderer::applyView() {
    glViewport(vpX_, vpY_, vpW_, vpH_);
    glMatrixMode(GL_PROJECTION);
    glLoadIdentity();
    glOrtho(left_, right_, bottom_, top_, -1.0, 1.0);
    glMatrixMode(GL_MODELVIEW);
    glLoadIdentity();

    glEnable(GL_BLEND);
    glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    glEnable(GL_LINE_SMOOTH);
}

static void fillDisc(Vec2 c, double r, const float col[3], float alpha) {
    const int seg = 32;
    glColor4f(col[0], col[1], col[2], alpha);
    glBegin(GL_TRIANGLE_FAN);
    glVertex2d(c.x, c.y);
    for (int i = 0; i <= seg; ++i) {
        double a = (double)i / seg * kTwoPi;
        glVertex2d(c.x + std::cos(a) * r, c.y + std::sin(a) * r);
    }
    glEnd();
}

// A brighter ring around a body marker.
static void rimDisc(Vec2 c, double r, const float col[3]) {
    glLineWidth(2.0f);
    glColor4f(std::min(1.0f, col[0] + 0.15f),
              std::min(1.0f, col[1] + 0.15f),
              std::min(1.0f, col[2] + 0.15f), 0.9f);
    glBegin(GL_LINE_LOOP);
    for (int s = 0; s < 40; ++s) {
        double a = (double)s / 40 * kTwoPi;
        glVertex2d(c.x + std::cos(a) * r, c.y + std::sin(a) * r);
    }
    glEnd();
}

// A faint crosshair at the origin: the centre of mass of the (COM-centred) system, and
// the point the figure-eight crosses itself. A quiet spatial anchor in both modes.
static void drawOriginMarker(double spanX) {
    double s = 0.02 * spanX;
    glLineWidth(1.0f);
    glColor4f(0.5f, 0.55f, 0.62f, 0.25f);
    glBegin(GL_LINES);
    glVertex2d(-s, 0.0); glVertex2d(s, 0.0);
    glVertex2d(0.0, -s); glVertex2d(0.0, s);
    glEnd();
}

void Renderer::draw(const choreo::State& state, float /*timeNow*/) {
    applyView();
    drawOriginMarker(right_ - left_);

    // The shared curve as a fading trail behind each body. Oldest points are nearly
    // transparent, the head bright -- a comet tail. The three together draw the eight.
    glLineWidth(2.0f);
    for (int i = 0; i < choreo::N; ++i) {
        const std::deque<Vec2>& t = trail_[i];
        const size_t n = t.size();
        if (n < 2) continue;
        glBegin(GL_LINE_STRIP);
        for (size_t k = 0; k < n; ++k) {
            float f = (float)k / (float)(n - 1);        // 0 at the tail, 1 at the head
            glColor4f(kBody[i][0], kBody[i][1], kBody[i][2], f * 0.7f);
            glVertex2d(t[k].x, t[k].y);
        }
        glEnd();
    }

    // The three bodies: a soft halo, a filled disc, a brighter rim.
    const double bodyR = 0.028 * (right_ - left_);   // scale the marker to the view
    for (int i = 0; i < choreo::N; ++i) {
        fillDisc(state.x[i], bodyR * 2.1, kBody[i], 0.14f);   // halo
        fillDisc(state.x[i], bodyR,       kBody[i], 1.0f);    // core
        rimDisc (state.x[i], bodyR,       kBody[i]);
    }

    glDisable(GL_LINE_SMOOTH);
    glDisable(GL_BLEND);
}

void Renderer::drawCurve(const choreo::ChoreographyCurve& curve) {
    applyView();
    drawOriginMarker(right_ - left_);

    const int M = curve.M();

    // The loop being relaxed, as a closed polyline through the M shared samples. As the
    // descent runs, a viewer watches this wobble tighten into the figure-eight.
    if (M >= 2) {
        glLineWidth(2.0f);
        glColor4f(0.78f, 0.84f, 0.96f, 0.85f);
        glBegin(GL_LINE_LOOP);
        for (int k = 0; k < M; ++k) glVertex2d(curve.q[k].x, curve.q[k].y);
        glEnd();

        // Faint dots at the samples, so the discretisation (the M free variables the
        // descent moves) is legible.
        glPointSize(3.0f);
        glColor4f(0.78f, 0.84f, 0.96f, 0.30f);
        glBegin(GL_POINTS);
        for (int k = 0; k < M; ++k) glVertex2d(curve.q[k].x, curve.q[k].y);
        glEnd();
    }

    // The three bodies at time-sample 0 -- the same curve, staggered by M/3 samples
    // (a third of a period). This is what will start dancing when the orbit is animated.
    if (M >= 3) {
        const double bodyR = 0.024 * (right_ - left_);
        for (int i = 0; i < choreo::N; ++i) {
            Vec2 p = curve.body_pos(i, 0);
            fillDisc(p, bodyR * 2.0, kBody[i], 0.14f);
            fillDisc(p, bodyR,       kBody[i], 1.0f);
            rimDisc (p, bodyR,       kBody[i]);
        }
    }

    glDisable(GL_LINE_SMOOTH);
    glDisable(GL_BLEND);
}
