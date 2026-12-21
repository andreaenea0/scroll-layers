// Largest axis-aligned rectangle of complete quads by 3D triangle area.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

static double area(double a, double b, double c, double d) {
    constexpr double angle = 6.2831853071795864769 / 4096.;
    const double co = std::cos(angle), si = std::sin(angle);
    const auto square = [](double t) { return t * t; };
    const double t =
        std::sqrt(square(2 * b * si) + square(2 * (a - b * co)) + square(a * si * (b - c)));
    const double u =
        std::sqrt(square(2 * c * si) + square(2 * (d - c * co)) + square(c * si * (a - d)));
    return .5 * (t + u);
}
extern "C" int rectangles(int H, int W, const int16_t *f, double *results) {
    if (H < 2 || W < 2 || !f || !results || size_t(H) * W > 100000000)
        return -1;
    try {
        std::vector<double> prefix(size_t(H) * W, 0.);
        std::vector<int> stack, heights(W);
        std::fill(results, results + 3 * 6, 0.);
        for (int i = 1; i < H; ++i) {
            double sum = 0.;
            auto a = f + size_t(i - 1) * W;
            auto b = f + size_t(i) * W;
            for (int j = 1; j < W; ++j) {
                if (std::min({a[j - 1], a[j], b[j], b[j - 1]}) > 0) {
                    sum += area(a[j - 1] * .5, a[j] * .5, b[j] * .5, b[j - 1] * .5);
                    ++heights[j - 1];
                } else
                    heights[j - 1] = 0;
                prefix[size_t(i) * W + j] = prefix[size_t(i - 1) * W + j] + sum;
            }
            stack.clear();
            for (int j = 0; j < W; ++j) {
                while (!stack.empty() && heights[stack.back()] > heights[j]) {
                    const int h = heights[stack.back()];
                    stack.pop_back();
                    const int begin = stack.empty() ? 0 : stack.back() + 1;
                    const double area = prefix[size_t(i) * W + j] - prefix[size_t(i) * W + begin] -
                                        prefix[size_t(i - h) * W + j] +
                                        prefix[size_t(i - h) * W + begin];
                    const double side = 2. * std::min(h, j - begin);
                    auto update = [&](int k, double score) {
                        auto q = results + 6 * k;
                        if (score > q[0]) {
                            q[0] = score;
                            q[1] = area;
                            q[2] = i - h;
                            q[3] = begin;
                            q[4] = h;
                            q[5] = j - begin;
                        }
                    };
                    update(0, area);
                    if (side >= 107.)
                        update(1, area);
                    update(2, side);
                }
                stack.push_back(j);
            }
        }
        return 0;
    } catch (...) {
        return -2;
    }
}
