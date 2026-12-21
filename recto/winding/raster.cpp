// Invert a piecewise-linear map of a solid rectangular TIFXYZ. One grid diagonal per cell.
// Geometry only. Keep the row and column of every source sample.
#include <algorithm>
#include <cmath>
#include <vector>

namespace {
struct Pt {
    double x, y;
    Pt operator-(Pt b) const { return {x - b.x, y - b.y}; }
};
double cross(Pt a, Pt b) { return a.x * b.y - a.y * b.x; }
double orient(Pt a, Pt b, Pt c) { return cross(b - a, c - a); }

bool disjoint(double a, double b, double c, double d) {
    return std::max(a, b) < std::min(c, d) || std::max(c, d) < std::min(a, b);
}
bool touches(Pt a, Pt b, Pt c, Pt d) {
    if (disjoint(a.x, b.x, c.x, d.x) || disjoint(a.y, b.y, c.y, d.y))
        return false;
    return orient(a, b, c) * orient(a, b, d) <= 0 && orient(c, d, a) * orient(c, d, b) <= 0;
}

bool simple(int h, int w, const Pt *uv) {
    std::vector<Pt> r;
    for (int j = 0; j < w - 1; ++j)
        r.push_back(uv[j]);
    for (int i = 0; i < h - 1; ++i)
        r.push_back(uv[i * w + w - 1]);
    for (int j = w - 1; j > 0; --j)
        r.push_back(uv[(h - 1) * w + j]);
    for (int i = h - 1; i > 0; --i)
        r.push_back(uv[i * w]);
    const int n = r.size();
    for (int i = 0; i < n; ++i) {
        Pt a = r[i], b = r[(i + 1) % n], c = r[(i + 2) % n];
        if (orient(a, b, c) == 0 && (b.x - a.x) * (c.x - b.x) + (b.y - a.y) * (c.y - b.y) <= 0)
            return false;
        for (int j = i + 2; j < n; ++j) {
            if (i == 0 && j == n - 1)
                continue;
            if (touches(a, b, r[j], r[(j + 1) % n]))
                return false;
        }
    }
    return true;
}
bool paint(int H, int W, Pt *field, Pt a, Pt b, Pt c, int i, int j, int tri) {
    // For ABC, the source offsets are (1,0) and (1,1). For ACD, (1,1) and (0,1).
    Pt u = b - a, v = c - a;
    double det = cross(u, v);
    if (!(det > 1e-12))
        return false;
    constexpr double eps = 1e-9;
    int x0 = std::max(0, int(std::ceil(std::min({a.x, b.x, c.x}) - eps)));
    int x1 = std::min(W - 1, int(std::floor(std::max({a.x, b.x, c.x}) + eps)));
    int y0 = std::max(0, int(std::ceil(std::min({a.y, b.y, c.y}) - eps)));
    int y1 = std::min(H - 1, int(std::floor(std::max({a.y, b.y, c.y}) + eps)));
    for (int y = y0; y <= y1; ++y)
        for (int x = x0; x <= x1; ++x) {
            Pt t{x - a.x, y - a.y};
            double f = cross(t, v) / det, g = cross(u, t) / det;
            if (f < -eps || g < -eps || f + g > 1 + eps)
                continue;
            Pt p{j + std::clamp(tri ? f : f + g, 0., 1.), i + std::clamp(tri ? f + g : g, 0., 1.)};
            Pt &slot = field[y * W + x];
            if (slot.x >= 0 && (std::abs(p.x - slot.x) > 1e-6 || std::abs(p.y - slot.y) > 1e-6))
                return false;
            slot = p;
        }
    return true;
}
} // namespace

extern "C" int invert(int h, int w, const Pt *uv, int H, int W, Pt *field) {
    if (h < 2 || w < 2 || H < 1 || W < 1 || !uv || !field)
        return 1;
    if (!simple(h, w, uv))
        return 2;
    std::fill(field, field + size_t(H) * W, Pt{-1., -1.});
    for (int i = 0; i < h - 1; ++i)
        for (int j = 0; j < w - 1; ++j) {
            int k = i * w + j;
            Pt a = uv[k], b = uv[k + 1], c = uv[k + 1 + w], d = uv[k + w];
            if (!paint(H, W, field, a, b, c, i, j, 0) || !paint(H, W, field, a, c, d, i, j, 1))
                return 3;
        }
    return 0;
}
