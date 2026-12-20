// Classify a zero only after visiting its entire 26-connected component.
// No voxel is changed. All image reads are local, bounded and read-only.
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace py = pybind11;
namespace {
using I = py::ssize_t;
using Bytes = py::array_t<std::uint8_t, py::array::c_style>;
using Positions = py::array_t<double, py::array::c_style | py::array::forcecast>;
using Key = std::array<I, 3>;
constexpr std::uint8_t pending = 255, excluded = 4;
constexpr std::size_t cache_limit = 65536;

struct Components {
    const std::uint8_t* data;
    const Key shape;
    std::unordered_map<I, std::uint8_t> known;
    std::vector<Key> queue;

    explicit Components(const Bytes& block)
        : data(block.data()), shape{block.shape(2), block.shape(1), block.shape(0)} {
        queue.reserve(257);
    }

    I id(const Key& p) const { return (p[2]*shape[1]+p[1])*shape[0]+p[0]; }

    std::uint8_t level(const Key& start) {
        I index = id(start);
        if (data[index] != 0) return 0;
        auto found = known.find(index);
        if (found != known.end()) return found->second;
        if (known.size() >= cache_limit) known.clear();
        queue.clear();
        queue.push_back(start);
        known.emplace(index, pending);
        Key lo = start, hi = start;
        I width = 0;
        bool reject = false;
        for (std::size_t head = 0; head < queue.size() && !reject; ++head) {
            const Key p = queue[head];
            for (int d = 0; d < 3; ++d) {
                if (p[d] == 0 || p[d] == shape[d]-1) reject = true;
                lo[d] = std::min(lo[d], p[d]);
                hi[d] = std::max(hi[d], p[d]);
                width = std::max(width, hi[d]-lo[d]);
            }
            if (width > 12 || reject) {
                reject = true;
                break;
            }
            for (I z = p[2]-1; z <= p[2]+1 && !reject; ++z)
                for (I y = p[1]-1; y <= p[1]+1 && !reject; ++y)
                    for (I x = p[0]-1; x <= p[0]+1; ++x) {
                        Key q{x, y, z};
                        I j = id(q);
                        if (data[j]) continue;
                        const auto entry = known.emplace(j, pending);
                        if (entry.second) {
                            queue.push_back(q);
                            if (queue.size() > 256) { reject = true; break; }
                        } else if (entry.first->second == excluded) {
                            reject = true;
                            break;
                        }
                    }
        }
        auto result = static_cast<std::uint8_t>(reject ? excluded :
            (width <= 4 && queue.size() <= 32) ? 1 :
            (width <= 8 && queue.size() <= 128) ? 2 : 3);
        for (auto& p : queue) known[id(p)] = result;
        return result;
    }

    std::uint8_t observe(const double* xyz) {
        Key lo, hi;
        for (int d = 0; d < 3; ++d) {
            if (!(xyz[d] >= 0. && xyz[d] <= double(shape[d]-1))) return excluded;
            lo[d] = static_cast<I>(std::floor(xyz[d]));
            hi[d] = static_cast<I>(std::ceil(xyz[d]));
        }
        std::uint8_t code = 0;
        for (I z = lo[2]; z <= hi[2]; ++z)
            for (I y = lo[1]; y <= hi[1]; ++y)
                for (I x = lo[0]; x <= hi[0]; ++x) {
                    code = std::max(code, level({x,y,z}));
                    if (code == excluded) return excluded;
                }
        return code;
    }
};

Bytes levels(const Bytes& block, const Positions& points) {
    if (block.ndim() != 3 || points.ndim() != 2 || points.shape(1) != 3)
        throw std::invalid_argument("Expected uint8 ZYX and N by 3 XYZ samples");
    for (int i = 0; i < 3; ++i)
        if (block.shape(i) < 2 || block.shape(i) > 1000000)
            throw std::invalid_argument("Invalid image shape");
    auto n = points.shape(0);
    Bytes out(n);
    auto* response = out.mutable_data();
    const auto* xyz = points.data();
    Components labels(block);
    {
        py::gil_scoped_release release;
        for (I i = 0; i < n; ++i) response[i] = labels.observe(xyz+3*i);
    }
    return out;
}
}  // namespace

PYBIND11_MODULE(_enclosure, m) {
    m.def("levels", &levels, py::arg("volume").noconvert(), py::arg("xyz"),
          "Largest connected-zero class at any contributing trilinear corner.");
}
