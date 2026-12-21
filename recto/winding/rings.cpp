// Produce each connected set in an axial block with its own relative turn origin.
// Build with turns.cpp next to this file.
#include "turns.cpp"
#include <numeric>
namespace {
struct Sample {
    int column;
    int16_t row, radius2;
};
thread_local std::vector<Sample> samples;
thread_local std::vector<int> limits;
} // namespace
extern "C" int clusters(int depth, int width, int length, const uint8_t *src, const float *prior,
                        int bins, int bin_size, int hand, int minimum, const Sample **data,
                        const int **offsets, int *total) {
    if (depth < 1 || depth > 4096 || width < 4 || width > 16384 || length < 7 || length > 8192 ||
        int64_t(depth) * width * length > 2000000000LL || (hand != 1 && hand != -1) ||
        (prior && (bins < 1 || bin_size < 1)) || minimum < 1)
        return -1;
    try {
        std::vector<Sample>().swap(samples);
        limits.clear();
        limits.push_back(0);
        Graph g(depth * width, prior, bins, bin_size, hand);
        int n = populate(g, depth, width, length, src);
        *total = n;
        if (!n)
            return 0;
        g.solve();
        std::vector<int> roots;
        int nout = 0;
        for (int i = 0; i < n; ++i) {
            if (g.runs[i].root == i && g.runs[i].count >= minimum) {
                roots.push_back(i);
                nout += g.runs[i].count;
            }
        }
        std::sort(roots.begin(), roots.end(), [&](int a, int b) {
            if (g.runs[a].count == g.runs[b].count)
                return a < b;
            return g.runs[a].count > g.runs[b].count;
        });
        samples.reserve(nout);
        for (int root : roots) {
            for (int j = root; j != -1; j = g.runs[j].next) {
                auto p = g.runs[j];
                samples.push_back(
                    {p.site / depth + width * p.turn, int16_t(p.site % depth), p.radius2});
            }
            limits.push_back(int(samples.size()));
        }
        if (samples.size() != size_t(nout))
            return -2;
        *data = samples.data();
        *offsets = limits.data();
        return int(roots.size());
    } catch (...) {
        return -3;
    }
}
