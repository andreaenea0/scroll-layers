// A seed chooses one path through a local stack of M7 profiles.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <queue>
#include <vector>
namespace {
struct Hit {
    float r, cost;
    int width;
};
struct Pulse {
    float r, dx, dy, priority, barrier;
    int pos, gap;
    bool operator<(const Pulse &b) const {
        if (priority != b.priority)
            return priority > b.priority;
        return pos > b.pos;
    }
};
class Surface {
  public:
    const uint8_t *src;
    int h, w, n;
    float arc, threshold, max_error;
    int span;
    Hit hit(int i, float guess, float tolerance) const {
        const uint8_t *p = src + size_t(i) * n;
        Hit best{guess, 999.f, 0};
        if (guess < -tolerance || guess > (n - 1) + tolerance)
            return best;
        int l = std::clamp(int(guess - tolerance) - 2, 0, n - 1),
            u = std::min(n - 1, int(guess + tolerance) + 2);
        while (l > 0 && p[l] >= threshold)
            --l;
        for (int k = l; k <= u;) {
            if (p[k] < threshold) {
                ++k;
                continue;
            }
            int a = k;
            float mass = 0, center = 0;
            int peak = 0;
            do {
                float z = p[k];
                mass += z;
                center += z * (k - a);
                peak = std::max(peak, int(p[k]));
                ++k;
            } while (k < n && p[k] >= threshold);
            int width = k - a;
            float r = a + center / mass;
            if (width > 14 || std::abs(r - guess) > tolerance || peak < 110)
                continue;
            float err = std::abs(r - guess);
            float cost = err + .27f * std::max(0, width - 5) + .22f * std::max(0, 3 - width) +
                         .004f * (255 - peak);
            if (cost < best.cost)
                best = {r, cost, width};
        }
        return best;
    }
    float derivative(int i, float r, int step, float slope, int first, int last,
                     float blend) const {
        float sum = 0.f, den = 0.f;
        for (int t : {-1, 1}) {
            if (t < 0 ? !first : !last)
                continue;
            Hit s = hit(i + step * t, r + t * slope, 3.f);
            if (!s.width)
                continue;
            float weight = 1.f / (.7f + s.cost);
            sum += (s.r - r) * t * weight;
            den += weight;
        }
        if (!den)
            return slope;
        return std::clamp(slope + blend * (sum / den - slope), -5.f, 5.f);
    }
    int advance(float radius, float *field, uint8_t *support, float *slope, float blend,
                float bottleneck) const {
        int count = h * w;
        std::fill(field, field + count, -1.f);
        std::fill(support, support + count, 0);
        std::fill(slope, slope + 2 * count, 0);
        std::vector<float> costs(count, 1e9f);
        std::priority_queue<Pulse> queue;
        float best = 1e9f;
        Pulse start{};
        for (int y = std::max(0, h / 2 - 9); y <= std::min(h - 1, h / 2 + 9); ++y) {
            for (int x = std::max(0, w / 2 - 14); x <= std::min(w - 1, w / 2 + 14); ++x) {
                int i = y * w + x;
                Hit a = hit(i, radius, 10.f);
                if (!a.width)
                    continue;
                float d = std::hypot(float(y - h / 2) * 2, float(x - w / 2) * arc);
                float diff = std::hypot(a.r - radius, d) + .25f * (a.cost - std::abs(a.r - radius));
                if (diff < best) {
                    best = diff;
                    start = Pulse{a.r, 0.f, 0.f, 0.f, 0.f, i, 0};
                }
            }
        }
        if (best > 13.f)
            return 0;
        queue.push(start);
        costs[start.pos] = 0;
        int valid = 0;
        while (!queue.empty()) {
            Pulse a = queue.top();
            queue.pop();
            int i = a.pos, y = i / w, x = i % w;
            if (a.priority > costs[i] || field[i] >= 0)
                continue;
            ++valid;
            field[i] = a.r;
            support[i] = uint8_t(a.gap + 1);
            if (!a.gap) {
                float alpha = i == start.pos ? 1.f : blend;
                a.dx = derivative(i, a.r, 1, a.dx, x, x + 1 < w, alpha);
                a.dy = derivative(i, a.r, w, a.dy, y, y + 1 < h, alpha);
            }
            slope[2 * i] = a.dx;
            slope[2 * i + 1] = a.dy;
            for (int t : {-1, 1, -2, 2}) {
                int sx = std::abs(t) == 1 ? t : 0, sy = std::abs(t) == 2 ? t / 2 : 0;
                if (x + sx < 0 || x + sx >= w || y + sy < 0 || y + sy >= h)
                    continue;
                int b = i + sx + w * sy;
                if (field[b] >= 0)
                    continue;
                float guess = a.r + a.dx * sx + a.dy * sy;
                if (guess < 2 || guess >= n - 2)
                    continue;
                Hit match = hit(b, guess, max_error + std::min(1.5f, .2f * a.gap));
                if (!match.width && a.gap >= span)
                    continue;
                int gap = match.width ? 0 : a.gap + 1;
                float error = match.r - guess;
                float extra = gap ? 4.f + .65f * gap : match.cost + .12f * std::abs(match.r - a.r);
                float barrier = std::max(a.barrier, extra);
                float path = a.priority - bottleneck * a.barrier;
                float score = path + .025f + .045f * extra + bottleneck * barrier;
                if (score >= costs[b])
                    continue;
                costs[b] = score;
                float tilt = .25f * error;
                queue.push({match.r, a.dx + sx * tilt, a.dy + sy * tilt, score, barrier, b, gap});
            }
        }
        return valid;
    }
};
} // namespace
extern "C" int march(int h, int w, int n, const uint8_t *src, float r, float pitch, int span,
                     float threshold, float max_error, float blend, float barrier, float *field,
                     uint8_t *support, float *slope) {
    if (!src || !field || !support || !slope || !std::isfinite(r) || !std::isfinite(pitch) ||
        !std::isfinite(threshold) || !std::isfinite(max_error) || !std::isfinite(blend) ||
        !std::isfinite(barrier))
        return -1;
    if (r < 0 || r >= n || pitch <= 0 || pitch > 256 || blend < 0 || blend > 1 || barrier < 0 ||
        barrier > 100)
        return -1;
    if (h < 3 || w < 3 || n < 5 || n > 65536 || span < 0 || span > 128 || threshold < 1 ||
        threshold > 255 || max_error < 0 || max_error > 30 || int64_t(h) * w > 20000000)
        return -1;
    try {
        return Surface{src, h, w, n, pitch, threshold, max_error, span}.advance(
            r, field, support, slope, blend, barrier);
    } catch (...) {
        return -2;
    }
}
