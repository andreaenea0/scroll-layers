// Symmetric Dirichlet energy of both triangles of each rectangular grid cell.
// The metric stores sqrt(det G), followed by sqrt(det G) * inverse(G).
#include <algorithm>
#include <cmath>

struct Point {
    double x, y;
    Point operator-(Point b) const { return {x - b.x, y - b.y}; }
    Point operator*(double k) const { return {x * k, y * k}; }
    Point operator+(Point b) const { return {x + b.x, y + b.y}; }
    double dot(Point b) const { return x * b.x + y * b.y; }
};
struct Metric {
    double area, xx, xy, yy;
};
static double term(Point u, Point v, const Metric &m, Point &a, Point &b) {
    // J = [u v], det(F) = det(J) / sqrt(det G), F = J G^(-1/2).
    const double d = u.x * v.y - u.y * v.x;
    if (!(d > .02 * m.area))
        return -1.;
    const double k = m.area / d;
    const Point x = u * m.xx + v * m.xy;
    const Point y = v * m.yy + u * m.xy;
    const double t = u.dot(x) + v.dot(y);
    const double z = k * k * t / d;
    a = x * (1 + k * k) - Point{v.y, -v.x} * z;
    b = y * (1 + k * k) - Point{-u.y, u.x} * z;
    return .5 * (t * (1 + k * k) - 4 * m.area);
}
extern "C" double objective(int h, int w, const Metric *m, const Point *uv, Point *grad) {
    std::fill(grad, grad + size_t(h) * w, Point{0., 0.});
    double sum = 0.;
    const int n = (h - 1) * (w - 1);
    for (int i = 0; i < h - 1; ++i)
        for (int j = 0; j < w - 1; ++j) {
            int k = i * w + j, index = i * (w - 1) + j;
            Point a = uv[k], b = uv[k + 1], c = uv[k + 1 + w], d = uv[k + w];
            Point x1, y1, x2, y2;
            double u = term(b - a, c - b, m[index], x1, y1);
            double v = term(c - d, d - a, m[index + n], x2, y2);
            if (u < -1.e-6 || v < -1.e-6)
                return -1.;
            sum += u + v;
            grad[k] = grad[k] - x1 - y2;
            grad[k + 1] = grad[k + 1] + x1 - y1;
            grad[k + 1 + w] = grad[k + 1 + w] + x2 + y1;
            grad[k + w] = grad[k + w] + y2 - x2;
        }
    return sum;
}
