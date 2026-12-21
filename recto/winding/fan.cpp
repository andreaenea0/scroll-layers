// Gather bounded surface patches on an open fan of rays through a CT prediction crop.
// CPU, one sample grid in axial position x angle. No winding-number or mesh input.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <set>
#include <utility>
#include <vector>

namespace {
struct Vertex {
    int id, next, tail, n, ray;
    float depth, limit;
    int penalty;
};
struct Edge {
    int a, b;
};
struct Peak {
    float low, high;
};
struct UVR {
    float v, u, r;
};
thread_local std::vector<UVR> result;
thread_local std::vector<int> limits;
struct Fan {
    std::vector<Vertex> nodes;
    std::vector<Edge> costs[256];
    std::vector<int> starts;
    int cols;
    Fan(int width, int height) : starts(width * height + 1, 0), cols(width) {}
    void add(int ray, float r, float limit, int penalty) {
        if (nodes.size() >= 500000000) throw std::length_error("fan too large");
        int i = int(nodes.size());
        nodes.push_back({i, -1, i, 1, ray, r, limit, penalty});
    }
    void neighbors(int now, int past, float maxdiff) {
        int a = starts[now], b = starts[past];
        int i = starts[now + 1], j = starts[past + 1];
        while (a < i && b < j) {
            const Vertex &x = nodes[a];
            const Vertex &y = nodes[b];
            float gap = x.depth - y.depth;
            float d = std::abs(gap);
            if (d <= maxdiff && d < x.limit && d < y.limit) {
                int score = 2 * std::max(x.penalty, y.penalty) + int(std::lrint(d * 24));
                costs[std::min(score, 255)].push_back({a, b});
                ++a;
                ++b;
            } else if (gap > 0)
                ++b;
            else
                ++a;
        }
    }
    // Reject a union if both pieces already occupy one sampling ray.
    bool fits(int a, int b) const {
        for (int p = b; p >= 0; p = nodes[p].next) {
            int k = nodes[p].ray;
            for (int t = starts[k]; t < starts[k + 1]; ++t)
                if (nodes[t].id == a)
                    return false;
        }
        return true;
    }
    void join(int a, int b) {
        nodes[nodes[a].tail].next = b;
        nodes[a].tail = nodes[b].tail;
        nodes[a].n += nodes[b].n;
        for (int p = b; p >= 0; p = nodes[p].next)
            nodes[p].id = a;
    }
    void finish(int min_n) {
        // Once two components conflict they cannot merge while retaining both root IDs.
        std::set<std::pair<int, int>> blocked;
        for (auto &edges : costs) {
            for (const auto &e : edges) {
                int a = nodes[e.a].id, b = nodes[e.b].id;
                if (a == b)
                    continue;
                if (nodes[a].n < nodes[b].n)
                    std::swap(a, b);
                bool large = nodes[b].n >= 32;
                auto pair = std::make_pair(std::min(a, b), std::max(a, b));
                if (large && blocked.count(pair))
                    continue;
                if (fits(a, b))
                    join(a, b);
                else if (large)
                    blocked.insert(pair);
            }
            std::vector<Edge>().swap(edges);
        }
        std::vector<std::pair<int, int>> roots;
        int total = 0;
        for (int p = 0; p < int(nodes.size()); ++p)
            if (nodes[p].id == p && nodes[p].n >= min_n) {
                roots.push_back({-nodes[p].n, p});
                total += nodes[p].n;
            }
        std::sort(roots.begin(), roots.end());
        result.clear();
        limits.clear();
        result.reserve(total);
        limits.push_back(0);
        for (auto pair : roots) {
            for (int p = pair.second; p >= 0; p = nodes[p].next) {
                auto &v = nodes[p];
                result.push_back({float(v.ray / cols), float(v.ray % cols), v.depth});
            }
            limits.push_back(int(result.size()));
        }
    }
};

inline float sample(const uint8_t *src, int W, float x, float y) {
    int a = int(x), b = int(y);
    float i = x - a, j = y - b;
    const auto *p = src + W * b + a;
    return (p[0] + i * (p[1] - p[0])) * (1 - j) + (p[W] + i * (p[W + 1] - p[W])) * j;
}
inline bool clip(float x, float s, int high, float &lo, float &hi) {
    if (std::abs(s) < 1e-8f)
        return x >= 0 && x < float(high - 1);
    float a = (0.01f - x) / s, b = (float(high) - 1.01f - x) / s;
    if (a > b)
        std::swap(a, b);
    lo = std::max(lo, a);
    hi = std::min(hi, b);
    return hi > lo;
}
} // namespace
// Both returned buffers live until the next call on this thread.
extern "C" int patches(const uint8_t *vol, int Z, int H, int W, int stride, int angles,
                       const float *origin, const float *dir, int min_n, float maxwide,
                       float mingap, float maxedge, float threshold, const UVR **out,
                       const int **end, int *count) {
    if (!vol || !dir || !origin || !out || !end || !count || Z < 2 || H < 4 || W < 4 ||
        stride < 1 || angles < 4 || int64_t(H) * W > 1000000000 ||
        int64_t((Z - 1) / stride + 1) * angles > 10000000 || min_n < 4 || maxwide <= 0 ||
        mingap < 0 || maxedge <= 0 || !(threshold > 0 && threshold < 255))
        return -1;
    try {
        int rows = (Z - 1) / stride + 1;
        Fan g(angles, rows);
        std::vector<Peak> runs;
        for (int i = 0; i < rows; ++i) {
            auto *sl = vol + size_t(i * stride) * H * W;
            float ox = origin[2 * i], oy = origin[2 * i + 1];
            if (!(std::abs(ox) < 16000 && std::abs(oy) < 16000))
                return -2;
            for (int j = 0; j < angles; ++j) {
                int k = i * angles + j;
                g.starts[k + 1] = int(g.nodes.size());
                float dx = dir[2 * j], dy = dir[2 * j + 1], lo = 0, hi = 100000;
                if (!std::isfinite(dx) || !std::isfinite(dy) ||
                    std::abs(dx * dx + dy * dy - 1) > 1.e-4)
                    return -2;
                if (!clip(ox, dx, W, lo, hi) || !clip(oy, dy, H, lo, hi))
                    continue;
                int a = int(std::ceil(lo)), b = int(std::floor(hi));
                if (b - a < 5)
                    continue;
                runs.clear();
                float left = float(a);
                float prev = sample(sl, W, ox + a * dx, oy + a * dy);
                for (int r = a + 1; r <= b; ++r) {
                    float val = sample(sl, W, ox + r * dx, oy + r * dy);
                    if ((val >= threshold) != (prev >= threshold)) {
                        float at = float(r - 1) + (threshold - prev) / (val - prev);
                        if (val >= threshold)
                            left = at;
                        else
                            runs.push_back({left, at});
                    }
                    prev = val;
                }
                if (prev >= threshold)
                    runs.push_back({left, float(b)});
                int n = int(runs.size());
                for (int u = 0; u < n; ++u) {
                    auto s = runs[u];
                    float width = s.high - s.low;
                    if (width > maxwide || width < 0.7f)
                        continue;
                    float gl = s.low - (u ? runs[u - 1].high : a);
                    float gr = (u + 1 < n ? runs[u + 1].low : b) - s.high;
                    float gap = std::min(gl, gr);
                    if (gap < mingap)
                        continue;
                    float r = 0.5f * (s.low + s.high);
                    float d1 = u ? r - 0.5f * (runs[u - 1].high + runs[u - 1].low) : 1e5f;
                    float d2 = u + 1 < n ? 0.5f * (runs[u + 1].high + runs[u + 1].low) - r : 1e5f;
                    // Maintain at least four voxels between co-occupied run centers.
                    if (std::min(d1, d2) < 4.0f)
                        continue;
                    float w = 8 * std::max(0.f, width - 5) + 4 * std::max(0.f, 3 - width) +
                              6 * std::max(0.f, 6 - gap);
                    g.add(k, r, std::min(d1, d2) * .5f, int(std::lrint(w)));
                }
                g.starts[k + 1] = int(g.nodes.size());
                if (j)
                    g.neighbors(k, k - 1, maxedge);
                if (i)
                    g.neighbors(k, k - angles, maxedge);
            }
        }
        *count = int(g.nodes.size());
        g.finish(min_n);
        *out = result.data();
        *end = limits.data();
        return int(limits.size()) - 1;
    } catch (...) {
        return -3;
    }
}
