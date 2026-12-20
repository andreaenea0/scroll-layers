// CPU kernels for native-resolution grayscale tomography. All buffers are
// contiguous and checked before releasing the GIL. Coordinates are XYZ,
// image indices are ZYX. Samples outside the window have the mask value 0.
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace py = pybind11;
namespace {
using Float = py::array_t<float, py::array::c_style | py::array::forcecast>;
using Bytes = py::array_t<uint8_t, py::array::c_style>;
using Index = py::ssize_t;

void require(bool check, const char* message) {
    if (!check) throw std::invalid_argument(message);
}

void same_shape(const Float& a, const Float& b) {
    require(a.ndim() == b.ndim(), "Array ranks differ");
    for (Index d = 0; d < a.ndim(); ++d)
        require(a.shape(d) == b.shape(d), "Array shapes differ");
}

struct Image {
    const uint8_t* v;
    Index nx, ny, nz;
    explicit Image(const Bytes& data) : v(data.data()) {
        require(data.ndim() == 3, "Expected a 3D uint8 image");
        nx = data.shape(2);
        ny = data.shape(1);
        nz = data.shape(0);
        require(std::min({nx, ny, nz}) > 1, "Image dimensions must exceed one");
    }
    inline float at(float x, float y, float z) const {
        if (!(x >= 0.f && x < nx - 1 && y >= 0.f && y < ny - 1 && z >= 0.f && z < nz - 1))
            return 0.f;
        Index i = Index(x), j = Index(y), k = Index(z);
        x -= float(i);
        y -= float(j);
        z -= float(k);
        const uint8_t* p = v + (k*ny + j)*nx + i;
        const uint8_t* q = p + nx*ny;
        return (1-z)*((1-y)*((1-x)*p[0] + x*p[1]) + y*((1-x)*p[nx] + x*p[nx+1]))
                 + z*((1-y)*((1-x)*q[0] + x*q[1]) + y*((1-x)*q[nx] + x*q[nx+1]));
    }
};

// For each proposed heading, compare the two ends of parallel chords
// across a stack of normal offsets. Both endpoints rotate symmetrically.
// The saturated photometric penalty bounds the influence of a bright grain.
Float chords(const Bytes& block, const Float& center, const Float& normal,
             const Float& direction, const Float& cosine, const Float& sine,
             const Float& weight, float half, float inv, float blur, float derivative) {
    Image image(block);
    require(center.ndim() == 2 && center.shape(1) == 3, "Expected N x 3 points");
    same_shape(center, normal);
    same_shape(center, direction);
    same_shape(cosine, sine);
    require(cosine.ndim() == 1 && cosine.size() > 0 && cosine.size() <= 128,
            "Expected 1 to 128 angles");
    require(weight.ndim() == 1 && weight.size() >= 3 && weight.size() <= 123 &&
            weight.size() % 2, "Expected 3 to 123 odd profile weights");
    require(half > 0 && inv > 0 && derivative >= 0, "Invalid chord settings");
    const Index width = center.shape(0), bins = cosine.size();
    Float result({width, bins});
    float* out = result.mutable_data();
    const float* ct = cosine.data();
    const float* st = sine.data();
    const float* weights = weight.data();
    const int radius = int(weight.size()/2);
    const int end = radius + 1;
    {
        py::gil_scoped_release release;
        for (Index i = 0; i < width; ++i) {
            const auto o = center.data() + 3*i;
            const auto n = normal.data() + 3*i;
            const auto v = direction.data() + 3*i;
            std::array<float, 128> residual;
            for (Index j = 0; j < bins; ++j) {
                float dx = half*(v[0]*ct[j] + n[0]*st[j]);
                float dy = half*(v[1]*ct[j] + n[1]*st[j]);
                float dz = half*(v[2]*ct[j] + n[2]*st[j]);
                for (int d = -end; d <= end; ++d) {
                    const float p = image.at(o[0]-dx+n[0]*d, o[1]-dy+n[1]*d, o[2]-dz+n[2]*d);
                    const float q = image.at(o[0]+dx+n[0]*d, o[1]+dy+n[1]*d, o[2]+dz+n[2]*d);
                    residual[d+end] = p-q;
                }
                float total = 0;
                for (int m = 1; m < 2*end; ++m) {
                    float a = residual[m], b = residual[m-1], c = residual[m+1];
                    float intensity = a + blur*(.5f*(b+c)-a);
                    float gradient = .5f*(c-b);
                    float error = (intensity*intensity + derivative*gradient*gradient)*inv;
                    total += weights[m-1]*(error/(1.f+error));
                }
                out[i*bins+j] = total;
            }
        }
    }
    return result;
}

// Opposite tangent samples expose the change from horizontal to vertical
// fiber texture. First and second differences are retained at two radii.
Float profiles(const Bytes& block, const Float& xyz, const Float& normals,
               const Float& horizontal, const Float& vertical, int radius) {
    Image image(block);
    require(xyz.ndim() == 3 && xyz.shape(2) == 3, "Expected rows x columns x 3");
    same_shape(xyz, normals);
    same_shape(xyz, horizontal);
    same_shape(xyz, vertical);
    require(radius >= 1 && radius <= 128, "Expected a radius between 1 and 128");
    const Index nodes = xyz.size()/3, depth = 2*radius+1, stride = nodes*depth;
    Float result({Index(11), xyz.shape(0), xyz.shape(1), depth});
    float* output = result.mutable_data();
    {
        py::gil_scoped_release release;
        for (Index i = 0; i < nodes; ++i) {
            auto p = xyz.data() + 3*i, o = normals.data() + 3*i;
            auto h = horizontal.data() + 3*i, v = vertical.data() + 3*i;
            for (int j = -radius; j <= radius; ++j) {
                float x = p[0]+j*o[0], y = p[1]+j*o[1], z = p[2]+j*o[2];
                float* out = output + (i*depth+j+radius);
                const float val = image.at(x,y,z);
                *out = val;
                auto sample = [&](const float* a, float length) {
                    return image.at(x+length*a[0], y+length*a[1], z+length*a[2]);
                };
                for (int t = 0; t < 2; ++t) {
                    const float* a = t == 0 ? h : v;
                    float p0 = sample(a,1.65f), p1 = sample(a,-1.65f);
                    float p2 = sample(a,3.8f), p3 = sample(a,-3.8f);
                    out[stride*(1+t)] = std::abs(p0-p1);
                    out[stride*(3+t)] = std::abs(p2-p3);
                    out[stride*(5+t)] = std::abs(.5f*(p0+p1)-val);
                    out[stride*(7+t)] = std::abs(.5f*(p2+p3)-val);
                    out[stride*(9+t)] = .5f*(p2+p3);
                }
            }
        }
    }
    return result;
}

// Min-sum messages on a lattice of signed normal offsets. Each edge has
// a stiffness and a signed preferred tilt for every label at its lower
// row-major endpoint. Use precisely that same energy in either direction.
// The update is approximate. No global optimum is assumed.
Float propagate(const Float& cost, const Float& tilt, const Float& rigidity,
                int iterations, int limit) {
    require(cost.ndim() == 3 && cost.shape(0) && cost.shape(1) && cost.shape(2),
            "Expected nonempty costs on a rows x columns x offsets grid");
    require(tilt.ndim() == 4 && tilt.shape(0) == 2, "Expected two edge fields");
    for (int d = 0; d < 3; ++d)
        require(tilt.shape(d+1) == cost.shape(d), "Edge field and cost shapes differ");
    same_shape(tilt, rigidity);
    require(iterations >= 0 && iterations <= 100 && limit >= 0 && limit < cost.shape(2),
            "Invalid propagation range");
    const Index nr = cost.shape(0), nc = cost.shape(1), k = cost.shape(2);
    const Index nodes = nr*nc, stride = nodes*k;
    Float result({nr,nc,k});
    float* belief = result.mutable_data();
    const float* slope = tilt.data();
    const float* stiffness = rigidity.data();
    {
        py::gil_scoped_release release;
        std::vector<float> msg(2*stride, 0.f), in(k), out(k), snapshot(k);
        std::copy(cost.data(), cost.data()+stride, belief);
        // Keep only one message per undirected edge. A last half-sweep
        // leaves both past and future context in every node's readout.
        for (int pass = 0; pass <= 2*iterations; ++pass) {
            const bool final_readout = pass == 2*iterations;
            const bool reverse = pass%2;
            const int direction = reverse ? -1 : 1;
            for (Index p = 0; p < nodes; ++p) {
                Index src = reverse ? nodes-1-p : p;
                float* b = belief+src*k;
                // Both outgoing updates must see the same incoming messages.
                std::copy(b, b+k, snapshot.begin());
                for (int axis = 0; axis < 2; ++axis) {
                    const Index a = axis == 0 ? src/nc : src%nc;
                    const Index extent = axis == 0 ? nr : nc;
                    if (a+direction < 0 || a+direction >= extent) continue;
                    const Index dst = src + (axis == 0 ? nc : 1)*direction;
                    const Index offset = (reverse ? dst : src)*k + axis*stride;
                    const float* s = slope + offset;
                    const float* w = stiffness + offset;
                    float* m = msg.data() + offset;
                    float* d = belief + dst*k;
                    for (Index u = 0; u < k; ++u) {
                        in[u] = .5f*snapshot[u]-m[u];
                        out[u] = 1.e30f;
                    }
                    // Pair cost at labels (u,u+j) is w[u]*j^2/2 - j*s[u].
                    for (Index j = -limit; j <= limit; ++j) {
                        Index lo = std::max<Index>(0,-j), hi = std::min(k,k-j);
                        float jj = .5f*j*j;
                        if (!reverse) {
                            for (Index u = lo; u < hi; ++u)
                                out[u+j] = std::min(out[u+j], in[u] + jj*w[u] - float(j)*s[u]);
                        } else {
                            for (Index u = lo; u < hi; ++u)
                                out[u] = std::min(out[u], in[u+j] + jj*w[u] - float(j)*s[u]);
                        }
                    }
                    const float low = *std::min_element(out.begin(), out.end());
                    for (Index u = 0; u < k; ++u) {
                        if (!final_readout) {
                            b[u] -= m[u];
                            m[u] = out[u]-low;
                        }
                        d[u] += out[u]-low;
                    }
                }
            }
        }
    }
    return result;
}

} // namespace

PYBIND11_MODULE(_kernels, m) {
    m.doc() = "Native CPU operations for papyrus surface extension.";
    m.def("chords", &chords, "Robust disagreement across local paired chords.");
    m.def("profiles", &profiles, "Normal and tangent samples, in XYZ voxel units.");
    m.def("propagate", &propagate, "Approximate normal-offset costs after paired sweeps.");
}
