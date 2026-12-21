// Sample a measured CT ridge around an existing mesh and keep the original mask.
// Each surface has XYZ coordinates, the contiguous CT array is indexed Z, Y, X.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace {
struct Pt {
    float x, y, z;
    Pt operator+(Pt b) const { return {x + b.x, y + b.y, z + b.z}; }
    Pt operator-(Pt b) const { return {x - b.x, y - b.y, z - b.z}; }
    Pt operator*(float t) const { return {x * t, y * t, z * t}; }
    float dot(Pt b) const { return x * b.x + y * b.y + z * b.z; }
    Pt cross(Pt b) const { return {y * b.z - z * b.y, z * b.x - x * b.z, x * b.y - y * b.x}; }
    bool live() const { return x > 0 && y > 0 && z > 0; }
};
static_assert(sizeof(Pt) == 3 * sizeof(float), "packed XYZ required");
struct Image {
    int w, h, d;
    const uint8_t *v;
    bool valid(Pt q) const {
        return q.x >= 12 && q.x < w - 13 && q.y >= 12 && q.y < h - 13 && q.z >= 12 && q.z < d - 13;
    }
    float at(Pt q) const {
        int x = int(q.x), y = int(q.y), z = int(q.z);
        int64_t p = x + int64_t(w) * (y + int64_t(h) * z);
        float a = q.x - x, b = q.y - y, c = q.z - z;
        auto pair = [&](int64_t k) { return v[k] + a * (v[k + 1] - v[k]); };
        auto plane = [&](int64_t k) {
            float f = pair(k);
            return f + b * (pair(k + w) - f);
        };
        float f = plane(p);
        return f + c * (plane(p + int64_t(w) * h) - f);
    }
};
float ridge(const Image &im, Pt p, Pt dir, const float *w) {
    float raw[23], sm[23];
    for (int k = 0; k < 23; ++k)
        raw[k] = im.at(p + dir * float(k - 11));
    for (int k = 0; k < 23; ++k) {
        float v = raw[k] * w[0];
        for (int s = 1; s <= 4; ++s)
            v += w[s] * (raw[std::max(0, k - s)] + raw[std::min(22, k + s)]);
        sm[k] = v;
    }
    // Same depth score as recto.stack.ridge.locate at half-voxel intervals.
    auto sample = [&](float x) {
        float t = x + 11.f;
        int j = int(t);
        return sm[j] + (t - j) * (sm[j + 1] - sm[j]);
    };
    float scores[25];
    int peak = 0;
    for (int j = 0; j < 25; ++j) {
        float t = .5f * (j - 12);
        scores[j] = .65f * sample(t + .60f) + .35f * sample(t + 1.3f) - .65f * sample(t - 4.25f) -
                    2.f * t * t;
        if (scores[j] > scores[peak])
            peak = j;
    }
    peak = std::clamp(peak, 1, 23);
    float a = scores[peak - 1], b = scores[peak], c = scores[peak + 1];
    float u = .5f * (c - a) / std::max(.001f, 2 * b - c - a);
    return .5f * (peak - 12 + std::clamp(u, -1.f, 1.f));
}
struct Triangle {
    Pt a, b;
    Triangle(Pt p, Pt q, Pt r, Pt s) : a((q - p).cross(r - p)), b((r - p).cross(s - p)) {}
};
bool positive(Pt a, Pt b, float c) {
    float d = a.dot(b);
    return d > 0 && d * d >= c * c * a.dot(a) * b.dot(b);
}
bool stable(Pt ref, Pt now) {
    float a = ref.dot(ref), b = now.dot(now);
    return b > .1225f * a && b < 6.25f * a && positive(ref, now, .45f);
}
} // namespace
extern "C" int profile_shifts(int n, const Pt *xyz, const Pt *normals, Pt local, int width,
                              int height, int depth, const uint8_t *ct, float *shift,
                              uint8_t *measured) {
    Image im{width, height, depth, ct};
    if (n < 0 || width < 26 || height < 26 || depth < 26)
        return -1;
    float w[5];
    float total = 0;
    for (int i = 0; i < 5; ++i) {
        w[i] = std::exp(-.5f * (i * i) / (.95f * .95f));
        total += (i ? 2.f : 1.f) * w[i];
    }
    for (float &x : w)
        x /= total;
    int count = 0;
    for (int j = 0; j < n; ++j) {
        Pt p = xyz[j] - local;
        Pt dir = normals[j];
        shift[j] = 0;
        measured[j] = 0;
        if (!xyz[j].live() || !im.valid(p) || !(std::abs(dir.dot(dir) - 1.f) < .001f))
            continue;
        shift[j] = ridge(im, p, dir, w);
        measured[j] = 1;
        ++count;
    }
    return count;
}
// Reduce motion around any badly deformed cell, retaining all original faces.
extern "C" int restrict_move(int h, int w, const Pt *q, const Pt *delta, Pt *out, float *factor) {
    if (h < 2 || w < 2 || int64_t(h) * w > 1000000000LL)
        return -1;
    try {
        int n = h * w;
        for (int i = 0; i < n; ++i) {
            out[i] = q[i] + delta[i];
            factor[i] = 1.f;
        }
        std::vector<uint8_t> adjust(n);
        auto bad_cell = [&](int a) {
            int b = a + 1, c = b + w, d = a + w;
            if (!(q[a].live() && q[b].live() && q[c].live() && q[d].live()))
                return false;
            if (factor[a] + factor[b] + factor[c] + factor[d] == 0)
                return false;
            Triangle old(q[a], q[b], q[c], q[d]), now(out[a], out[b], out[c], out[d]);
            return !positive(now.a, now.b, .1f) || !stable(old.a, now.a) || !stable(old.b, now.b);
        };
        for (int k = 0; k < 7; ++k) {
            int bad = 0;
            std::fill(adjust.begin(), adjust.end(), 0);
            for (int i = 0; i < h - 1; ++i)
                for (int j = 0; j < w - 1; ++j) {
                    int a = i * w + j, b = a + 1, c = b + w, d = a + w;
                    if (bad_cell(a)) {
                        ++bad;
                        adjust[a] = adjust[b] = adjust[c] = adjust[d] = 1;
                    }
                }
            if (!bad)
                return k;
            for (int i = 0; i < n; ++i)
                if (adjust[i])
                    factor[i] = k < 6 ? .5f * factor[i] : 0.f;
            // Avoid introducing a step at the edge of a corrected region.
            constexpr float slope = .18f;
            for (int i = 0; i < n; ++i) {
                if (i % w)
                    factor[i] = std::min(factor[i], factor[i - 1] + slope);
                if (i >= w)
                    factor[i] = std::min(factor[i], factor[i - w] + slope);
            }
            for (int i = n - 1; i >= 0; --i) {
                if ((i + 1) % w)
                    factor[i] = std::min(factor[i], factor[i + 1] + slope);
                if (i + w < n)
                    factor[i] = std::min(factor[i], factor[i + w] + slope);
                out[i] = q[i] + delta[i] * factor[i];
            }
        }
        bool done = true;
        for (int i = 0; i < h - 1 && done; ++i)
            for (int j = 0; j < w - 1; ++j)
                if (bad_cell(i * w + j)) {
                    done = false;
                    break;
                }
        if (done)
            return 7;
        // A persistent conflict uses a feasible start. Each accepted update checks
        // every incident triangle. No later update can invalidate its neighbors.
        for (int i = 0; i < n; ++i) {
            out[i] = q[i];
            factor[i] = 0;
        }
        for (float level : {.20f, .40f, .60f, .80f, 1.f, 1.f}) {
            for (int ri = 0; ri < 2; ++ri)
                for (int cj = 0; cj < 2; ++cj) {
                    for (int r = ri; r < h; r += 2)
                        for (int c = cj; c < w; c += 2) {
                            int j = r * w + c;
                            if (!q[j].live() || factor[j] >= level)
                                continue;
                            float a = factor[j], b = level;
                            for (int step = 0; step < 4; ++step) {
                                float m = step == 0 ? b : .5f * (a + b);
                                factor[j] = m;
                                out[j] = q[j] + delta[j] * m;
                                bool fail = (r && c && bad_cell(j - w - 1)) ||
                                            (r && c + 1 < w && bad_cell(j - w)) ||
                                            (r + 1 < h && c && bad_cell(j - 1)) ||
                                            (r + 1 < h && c + 1 < w && bad_cell(j));
                                if (fail)
                                    b = m;
                                else {
                                    a = m;
                                    if (step == 0)
                                        break;
                                }
                            }
                            factor[j] = a;
                            out[j] = q[j] + delta[j] * a;
                        }
                }
        }
        return 13;
    } catch (...) {
        return -2;
    }
}
