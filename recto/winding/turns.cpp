// A periodic surface graph in (axial row, unwrapped angle, radius).
// Build via python -m recto.winding.unroll --build (C++17).
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

namespace {
struct Run {
    int root, site, next, tail, count;
    short radius2, tolerance2, penalty, turn;
};
struct Range { int start, end; };
struct Edge { int a, b; };
struct Interval { int left, right; };

// A root's linked list contains all its runs. The smaller side is scanned
// before joining. Moving an entire list by the same turn preserves order.
class Graph {
    std::vector<Edge> queue[256];
    const float* motion;
    int bins, bin_size, hand;

public:
    std::vector<Run> runs;
    std::vector<Range> sites;

    Graph(int size, const float* field, int n, int span, int sign)
        : motion(field), bins(n), bin_size(span), hand(sign), sites(size) {}

    void add(int site, int r2, int tolerance, int penalty) {
        int i = int(runs.size());
        runs.push_back({i, site, -1, i, 1, short(r2), short(tolerance), short(penalty), 0});
    }

    void link(Range u, Range v, int angle = -1) {
        int a = u.start, b = v.start;
        while (a < u.end && b < v.end) {
            const Run& p = runs[a];
            const Run& q = runs[b];
            int diff = p.radius2 - q.radius2;
            if (motion && angle >= 0) {
                int bin = std::min(bins - 1, (p.radius2 + q.radius2) / (4 * bin_size));
                diff -= int(std::lrint(2.f * motion[angle * bins + bin]));
            }
            int d = std::abs(diff);
            if (d <= 4 && d < p.tolerance2 && d < q.tolerance2) {
                int cost = 3 * std::max(p.penalty, q.penalty) + 7 * d;
                queue[std::min(cost, 255)].push_back({a, b});
                ++a;
                ++b;
            } else if (diff > 0) {
                ++b;
            } else {
                ++a;
            }
        }
    }

    // One point per (z, angle, turn). Repeated visits must be radially
    // ordered and at least six voxels apart per turn. The same test applies
    // to non-consecutive turns when an intervening point is absent.
    bool compatible(int a, int b, int shift) const {
        for (int i = b; i != -1; i = runs[i].next) {
            Range s = sites[runs[i].site];
            int t = runs[i].turn + shift;
            if (t < -32000 || t > 32000) return false;
            for (int j = s.start; j < s.end; ++j) {
                if (runs[j].root != a) continue;
                int dt = t - runs[j].turn;
                int dr = hand * (runs[i].radius2 - runs[j].radius2);
                if (dt == 0 || (dt > 0 ? dr : -dr) < 12 * std::abs(dt)) return false;
            }
        }
        return true;
    }

    void merge(int a, int b, int shift) {
        runs[runs[a].tail].next = b;
        runs[a].tail = runs[b].tail;
        runs[a].count += runs[b].count;
        for (int i = b; i != -1; i = runs[i].next) {
            runs[i].root = a;
            runs[i].turn = short(runs[i].turn + shift);
        }
    }

    void solve() {
        // An existing conflict persists while both root IDs and their
        // relative offset persist. Cache only expensive negative decisions.
        std::set<std::tuple<int, int, int>> blocked;
        for (auto& level : queue) {
            for (Edge e : level) {
                int a = runs[e.a].root, b = runs[e.b].root;
                if (a == b) continue;
                // Only the last-to-first angle edge reverses site order.
                int shift = runs[e.a].turn - runs[e.b].turn -
                            int(runs[e.a].site < runs[e.b].site);
                if (runs[a].count < runs[b].count) {
                    std::swap(a, b);
                    shift = -shift;
                }
                bool memo = runs[b].count >= 48;
                auto key = std::make_tuple(a, b, shift);
                if (memo && blocked.count(key)) continue;
                if (compatible(a, b, shift)) merge(a, b, shift);
                else if (memo) blocked.insert(key);
            }
            std::vector<Edge>().swap(level);
        }
    }
};

int populate(Graph& graph, int depth, int width, int length, const uint8_t* data) {
    std::vector<Interval> rows;
    auto& bank = graph.runs;
    for (int t = 0; t < width; ++t) {
        for (int z = 0; z < depth; ++z) {
            const uint8_t* ray = data + (size_t(z) * width + t) * length;
            rows.clear();
            for (int i = 0; i < length;) {
                if (ray[i] < 128) { ++i; continue; }
                int left = i++;
                while (i < length && ray[i] >= 128) ++i;
                rows.push_back({left, i - 1});
            }
            int u = t * depth + z, first = int(bank.size());
            int n = int(rows.size());
            for (int k = 0; k < n; ++k) {
                Interval p = rows[k];
                int w = p.right - p.left + 1;
                if (w > 9 || p.left < 3 || p.right + 3 >= length) continue;
                int left = k ? p.left - rows[k - 1].right - 1 : p.left;
                int right = k + 1 < n ? rows[k + 1].left - p.right - 1 : length - p.right - 1;
                int gap = std::min(left, right);
                if (gap < 3) continue;
                int r = p.left + p.right;
                int bound = std::min(k ? r - rows[k-1].left - rows[k-1].right : 1000,
                    k + 1 < n ? rows[k+1].left + rows[k+1].right - r : 1000);
                int penalty = 12 * std::max(0, w - 4) + 4 * std::max(0, 3 - w)
                            + 4 * std::max(0, 8 - gap);
                graph.add(u, r, (bound + 1) / 2, penalty);
            }
            Range here{first, int(bank.size())};
            graph.sites[u] = here;
            if (z) graph.link(here, graph.sites[u - 1]);
            if (t) graph.link(here, graph.sites[u - depth], t - 1);
        }
    }
    for (int z = 0; z < depth; ++z)
        graph.link(graph.sites[z], graph.sites[z + (width - 1) * depth], width - 1);
    return int(bank.size());
}

thread_local std::vector<int> result;
} // namespace

// Output memory is valid until the next call on this thread. Stay on
// CPU. No solver decisions depend on a reference mesh.
extern "C" int unfold(int depth, int width, int length, const uint8_t* data,
                      const float* motion, int bins, int bin_size, int hand,
                      const int* pins, int npins, int** out) {
    if (depth < 1 || width < 4 || width > 16384 || length < 7 || length > 8192 ||
        int64_t(depth) * width * length > 2000000000LL || (hand != 1 && hand != -1) ||
        (motion && (bins < 1 || bin_size < 1)) || npins < 0 || (npins && !pins)) return -1;
    try {
        result.clear();
        Graph g(depth * width, motion, bins, bin_size, hand);
        int n = populate(g, depth, width, length, data);
        if (!n) return 0;
        int anchor = -1, first_turn = 0;
        // Exact run centres from a previously accepted chart in the
        // overlap. A disappeared run is never fabricated or filled in.
        for (int k = 0; k < npins; ++k) {
            int z = pins[3*k], t = pins[3*k+1], r = pins[3*k+2];
            if (z < 0 || z >= depth || t < -50000000 || t > 50000000) return -2;
            int j = (t % width + width) % width;
            int turn = (t - j) / width;
            Range s = g.sites[j * depth + z];
            for (int i = s.start; i < s.end; ++i) {
                if (g.runs[i].radius2 != r) continue;
                if (g.runs[i].root != i || i == anchor || std::abs(turn) > 32000) return -2;
                g.runs[i].turn = short(turn);
                if (anchor < 0) { anchor = i; first_turn = turn; }
                else g.merge(anchor, i, 0);
                break;
            }
        }
        if (npins && anchor < 0) return 0;
        g.solve();
        int root = 0, offset = 0;
        if (npins) {
            root = g.runs[anchor].root;
            offset = first_turn - g.runs[anchor].turn;
        } else {
            for (int i = 0; i < n; ++i) {
                if (g.runs[i].root == i && g.runs[i].count >= g.runs[root].count) root = i;
            }
        }
        result.reserve(3 * size_t(g.runs[root].count));
        for (const Run& p : g.runs) {
            if (p.root != root) continue;
            result.push_back(p.site % depth);
            result.push_back(p.site / depth + width * (p.turn + offset));
            result.push_back(p.radius2);
        }
        *out = result.data();
        return int(result.size() / 3);
    } catch (...) {
        return -3;
    }
}

// Read the four neighbors from one XY tile with a one-pixel halo.
extern "C" int project(int n, int depth, int size, int width, const int32_t* ids,
                       const int32_t* k, const float* frac, const uint8_t* src, uint8_t* out) {
    for (int i = 0; i < n; ++i)
        if (ids[i] < 0 || ids[i] >= width || k[i] < 0 || k[i] + size + 1 >= size * size) return -1;
    for (int z = 0; z < depth; ++z) {
        const uint8_t* p = src + size_t(z) * size * size;
        uint8_t* dest = out + size_t(z) * width;
        for (int i = 0; i < n; ++i) {
            int j = k[i];
            float x = frac[2*i], y = frac[2*i+1];
            float lo = (1.f-x)*p[j] + x*p[j+1];
            float hi = (1.f-x)*p[j+size] + x*p[j+size+1];
            dest[ids[i]] = uint8_t(std::lrintf((1.f-y)*lo + y*hi));
        }
    }
    return 0;
}
