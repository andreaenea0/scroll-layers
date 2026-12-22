// Three kernels used by the axis-free solver.
//   find_patches   medial surface of a binary sheet field, cut into oriented patches about CELL voxels wide
//   sample_normal  mean value of a volume along the normal of every patch
//   contract       greedy contraction of the patch graph; every pair of clusters keeps one sum of links and one of
//                  conflicts per relative turn, and a conflict blocks every link hypothesis within WINDOW radians
#include <omp.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <queue>
#include <unordered_map>
#include <vector>

using std::max;
using std::min;
using std::vector;
typedef int64_t Long;

// ---------------------------------------------------------------- patches

static vector<float> gaussian(float sigma) {
  int r = std::ceil(3 * sigma);
  vector<float> k(2 * r + 1);
  float sum = 0;
  for (int i = -r; i <= r; i++) sum += k[i + r] = std::exp(-i * i / (2 * sigma * sigma));
  for (float &x : k) x /= sum;
  return k;
}

// Separable blur of an n*n*n block with clamped borders. `tmp` has the size of `a`.
static void blur(vector<float> &a, vector<float> &tmp, int n, const vector<float> &k) {
  const int r = k.size() / 2;
  const Long plane = (Long)n * n;
  vector<float> line(n + 2 * r);
  for (Long row = 0; row < plane; row++) {
    float *p = &a[row * n];
    for (int x = 0; x < n + 2 * r; x++) line[x] = p[min(max(x - r, 0), n - 1)];
    for (int x = 0; x < n; x++) p[x] = line[x + r] * k[r];
    for (int j = 1; j <= r; j++)
      for (int x = 0; x < n; x++) p[x] += k[r + j] * (line[x + r - j] + line[x + r + j]);
  }
  for (int z = 0; z < n; z++) {
    float *s = &a[z * plane], *o = &tmp[0];
    for (int y = 0; y < n; y++) {
      float *q = o + y * n;
      for (int x = 0; x < n; x++) q[x] = s[y * n + x] * k[r];
      for (int j = 1; j <= r; j++) {
        const float *u = s + max(y - j, 0) * n, *v = s + min(y + j, n - 1) * n;
        for (int x = 0; x < n; x++) q[x] += k[r + j] * (u[x] + v[x]);
      }
    }
    std::memcpy(s, o, sizeof(float) * plane);
  }
  for (int z = 0; z < n; z++) {
    float *q = &tmp[z * plane], *s = &a[z * plane];
    for (Long i = 0; i < plane; i++) q[i] = s[i] * k[r];
    for (int j = 1; j <= r; j++) {
      const float *u = &a[max(z - j, 0) * plane], *v = &a[min(z + j, n - 1) * plane];
      for (Long i = 0; i < plane; i++) q[i] += k[r + j] * (u[i] + v[i]);
    }
  }
  a.swap(tmp);
}

struct Voxel {
  int z, y, x;
  float n[3];
  int patch;
};

// Largest eigenvector of a symmetric 3x3 matrix by power iteration. Returns the eigenvalue.
static float principal(float zz, float yy, float xx, float zy, float zx, float yx, float *v) {
  v[0] = zz >= yy && zz >= xx ? 1.f : .1f;
  v[1] = yy > zz && yy >= xx ? 1.f : .1f;
  v[2] = xx > zz && xx > yy ? 1.f : .1f;
  if (zy < 0) v[1] = -v[1];
  if ((zz >= yy || zz >= xx) && zx < 0) v[2] = -v[2];
  float l = 0;
  for (int it = 0; it < 14; it++) {
    float w[3] = {zz * v[0] + zy * v[1] + zx * v[2], zy * v[0] + yy * v[1] + yx * v[2],
                  zx * v[0] + yx * v[1] + xx * v[2]};
    l = std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]);
    if (l < 1e-12) break;
    for (int c = 0; c < 3; c++) v[c] = w[c] / l;
  }
  return l;
}

extern "C" {

// vol: nz*ny*nx bytes, nonzero on the sheet, with `margin` extra slices on both ends of z.
// nodes: 8 doubles per patch (z, y, x, normal z, y, x, voxels, agreement of the voxel normals).
// pairs: 3 integers per pair of touching patches (a, b, contacts).
// facing: nearest patch met along minus and plus the normal, -1 if none within `reach`; gap: its distance.
int find_patches(const uint8_t *vol, Long nz, Long ny, Long nx, int margin, float sigma1, float sigma2,
                 float coherence, int cell, int min_voxels, float reach, double **nodes, Long *n_nodes, Long **pairs,
                 Long *n_pairs, int **facing, float **gap) {
  const int B = 64, G = 12, E = B + 2 * G;  // block, border, block with border
  const Long plane = (Long)E * E;
  const vector<float> k1 = gaussian(sigma1), k2 = gaussian(sigma2);
  const Long Z = nz - 2 * margin;
  vector<std::array<int, 3>> blocks;
  for (int z = 0; z < Z; z += B)
    for (int y = 0; y < ny; y += B)
      for (int x = 0; x < nx; x += B) blocks.push_back({z, y, x});
  vector<vector<Voxel>> found(blocks.size());
  vector<int> count(blocks.size(), 0);

#pragma omp parallel
  {
    vector<float> a, tmp, q[6];
#pragma omp for schedule(dynamic, 4)
    for (size_t b = 0; b < blocks.size(); b++) {
      const int z0 = blocks[b][0] + margin, y0 = blocks[b][1], x0 = blocks[b][2];
      const int bz = min<Long>(B, nz - margin - z0), by = min<Long>(B, ny - y0), bx = min<Long>(B, nx - x0);
      bool any = false;
      for (int z = 0; z < bz && !any; z++)
        for (int y = 0; y < by && !any; y++) {
          const uint8_t *p = vol + ((z0 + z) * ny + y0 + y) * nx + x0;
          any = std::any_of(p, p + bx, [](uint8_t v) { return v != 0; });
        }
      if (!any) continue;

      a.resize(E * plane);
      tmp.resize(E * plane);
      auto clamp = [](Long v, Long n) { return min(max(v, (Long)0), n - 1); };
      for (int z = 0; z < E; z++)
        for (int y = 0; y < E; y++) {
          const uint8_t *p = vol + (clamp(z0 + z - G, nz) * ny + clamp(y0 + y - G, ny)) * nx;
          float *o = &a[z * plane + y * E];
          for (int x = 0; x < E; x++) o[x] = p[clamp(x0 + x - G, nx)] ? 1 : 0;
        }
      blur(a, tmp, E, k1);
      for (auto &v : q) v.assign(E * plane, 0);
      for (int z = 1; z < E - 1; z++)
        for (int y = 1; y < E - 1; y++)
          for (int x = 1; x < E - 1; x++) {
            const Long i = z * plane + y * E + x;
            const float gz = a[i + plane] - a[i - plane], gy = a[i + E] - a[i - E], gx = a[i + 1] - a[i - 1];
            q[0][i] = gz * gz;
            q[1][i] = gy * gy;
            q[2][i] = gx * gx;
            q[3][i] = gz * gy;
            q[4][i] = gz * gx;
            q[5][i] = gy * gx;
          }
      for (auto &v : q) blur(v, tmp, E, k2);
      auto value = [&](float z, float y, float x) {
        const int iz = std::floor(z), iy = std::floor(y), ix = std::floor(x);
        const float dz = z - iz, dy = y - iy, dx = x - ix;
        const Long i = iz * plane + iy * E + ix;
        auto row = [&](Long i) { return a[i] * (1 - dx) + a[i + 1] * dx; };
        return (row(i) * (1 - dy) + row(i + E) * dy) * (1 - dz) +
               (row(i + plane) * (1 - dy) + row(i + plane + E) * dy) * dz;
      };

      // Keep voxels that are a ridge across the sheet.
      auto &out = found[b];
      for (int z = G; z < G + bz; z++)
        for (int y = G; y < G + by; y++)
          for (int x = G; x < G + bx; x++) {
            if (!vol[((Long)(z0 + z - G) * ny + y0 + y - G) * nx + x0 + x - G]) continue;
            const Long i = z * plane + y * E + x;
            float v[3];
            const float l = principal(q[0][i], q[1][i], q[2][i], q[3][i], q[4][i], q[5][i], v);
            if (l < coherence * (q[0][i] + q[1][i] + q[2][i]) || l < 1e-12) continue;
            if (a[i] > value(z + v[0], y + v[1], x + v[2]) && a[i] >= value(z - v[0], y - v[1], x - v[2]))
              out.push_back({z0 + z - G - margin, y0 + y - G, x0 + x - G, {v[0], v[1], v[2]}, -1});
          }
      if (out.empty()) continue;

      // Join neighbouring ridge voxels of one cell when their normals agree.
      vector<int> at(B * B * B, -1), parent(out.size());
      for (size_t i = 0; i < out.size(); i++) {
        parent[i] = i;
        at[((out[i].z - (z0 - margin)) * B + out[i].y - y0) * B + out[i].x - x0] = i;
      }
      auto root = [&](int i) {
        while (parent[i] != i) i = parent[i] = parent[parent[i]];
        return i;
      };
      for (size_t i = 0; i < out.size(); i++) {
        const int z = out[i].z - (z0 - margin), y = out[i].y - y0, x = out[i].x - x0;
        for (int c = 14; c < 27; c++) {  // half of the 26 neighbours
          const int zz = z + c / 9 - 1, yy = y + c / 3 % 3 - 1, xx = x + c % 3 - 1;
          if (zz < 0 || yy < 0 || xx < 0 || zz >= B || yy >= B || xx >= B) continue;
          if (zz / cell != z / cell || yy / cell != y / cell || xx / cell != x / cell) continue;
          const int j = at[(zz * B + yy) * B + xx];
          if (j < 0) continue;
          float dot = 0;
          for (int e = 0; e < 3; e++) dot += out[i].n[e] * out[j].n[e];
          if (std::fabs(dot) > .8) parent[root(j)] = root(i);
        }
      }
      vector<int> size(out.size(), 0), id(out.size(), -1);
      for (size_t i = 0; i < out.size(); i++) size[root(i)]++;
      for (size_t i = 0; i < out.size(); i++) {
        const int r = root(i);
        if (size[r] < min_voxels) continue;
        if (id[r] < 0) id[r] = count[b]++;
        out[i].patch = id[r];
      }
    }
  }

  // Mean position and normal of every patch.
  vector<Long> first(blocks.size() + 1, 0);
  for (size_t b = 0; b < blocks.size(); b++) first[b + 1] = first[b] + count[b];
  const Long N = first.back();
  vector<double> S(N * 8, 0);
  const Long by = (ny + B - 1) / B, bx = (nx + B - 1) / B;
  vector<vector<int>> brick(blocks.size());
#pragma omp parallel for schedule(dynamic, 8)
  for (size_t b = 0; b < blocks.size(); b++) {
    if (found[b].empty()) continue;
    brick[b].assign(B * B * B, -1);
    vector<float> ref(count[b] * 3, 0);
    for (auto &o : found[b]) {
      if (o.patch < 0) continue;
      const Long i = first[b] + o.patch;
      brick[b][((o.z % B) * B + o.y % B) * B + o.x % B] = i;
      float *r = &ref[o.patch * 3];
      if (!r[0] && !r[1] && !r[2]) std::copy(o.n, o.n + 3, r);
      const float s = r[0] * o.n[0] + r[1] * o.n[1] + r[2] * o.n[2] < 0 ? -1 : 1;
      double *q = &S[i * 8];
      q[0] += o.z;
      q[1] += o.y;
      q[2] += o.x;
      for (int e = 0; e < 3; e++) q[3 + e] += s * o.n[e];
      q[6] += 1;
    }
  }
  for (Long i = 0; i < N; i++) {
    double *q = &S[i * 8];
    for (int e = 0; e < 3; e++) q[e] /= q[6];
    const double l = std::sqrt(q[3] * q[3] + q[4] * q[4] + q[5] * q[5]) + 1e-9;
    for (int e = 3; e < 6; e++) q[e] /= l;
    q[7] = l / q[6];
  }
  auto patch_at = [&](Long z, Long y, Long x) -> int {
    if (z < 0 || y < 0 || x < 0 || z >= Z || y >= ny || x >= nx) return -1;
    const auto &w = brick[((z / B) * by + y / B) * bx + x / B];
    return w.empty() ? -1 : w[((z % B) * B + y % B) * B + x % B];
  };

  // Pairs of patches that touch, with the number of touching voxels.
  vector<vector<Long>> local(omp_get_max_threads());
#pragma omp parallel for schedule(dynamic, 8)
  for (size_t b = 0; b < blocks.size(); b++)
    for (auto &o : found[b]) {
      if (o.patch < 0) continue;
      const Long i = first[b] + o.patch;
      for (int c = 14; c < 27; c++) {
        const int j = patch_at(o.z + c / 9 - 1, o.y + c / 3 % 3 - 1, o.x + c % 3 - 1);
        if (j >= 0 && j != i) local[omp_get_thread_num()].push_back((min<Long>(i, j) << 31) + max<Long>(i, j));
      }
    }
  vector<Long> keys, touching;
  for (auto &p : local) {
    keys.insert(keys.end(), p.begin(), p.end());
    vector<Long>().swap(p);
  }
  std::sort(keys.begin(), keys.end());
  for (size_t i = 0; i < keys.size();) {
    size_t j = i;
    while (j < keys.size() && keys[j] == keys[i]) j++;
    touching.insert(touching.end(), {keys[i] >> 31, keys[i] & ((1LL << 31) - 1), (Long)(j - i)});
    i = j;
  }

  // The nearest other sheet on both sides of every patch.
  int *face = (int *)std::malloc(sizeof(int) * 2 * max<Long>(N, 1));
  float *dist = (float *)std::malloc(sizeof(float) * 2 * max<Long>(N, 1));
#pragma omp parallel for schedule(dynamic, 512)
  for (Long i = 0; i < N; i++)
    for (int s = 0; s < 2; s++) {
      static const int around[7][3] = {{0, 0, 0}, {1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
      const double *q = &S[i * 8], g = s ? 1 : -1;
      face[2 * i + s] = -1;
      dist[2 * i + s] = reach;
      for (float r = 3.5; r < reach && face[2 * i + s] < 0; r += .5) {
        const Long z = std::lround(q[0] + g * r * q[3]), y = std::lround(q[1] + g * r * q[4]),
                   x = std::lround(q[2] + g * r * q[5]);
        for (auto &d : around) {
          const int j = patch_at(z + d[0], y + d[1], x + d[2]);
          if (j < 0 || j == i) continue;
          const double *p = &S[(Long)j * 8];
          const double dot = std::fabs(q[3] * p[3] + q[4] * p[4] + q[5] * p[5]);
          const double h = std::fabs((p[0] - q[0]) * q[3] + (p[1] - q[1]) * q[4] + (p[2] - q[2]) * q[5]);
          if (dot > .75 && h > 3.5) {
            face[2 * i + s] = j;
            dist[2 * i + s] = r;
            break;
          }
        }
      }
    }

  *facing = face;
  *gap = dist;
  *nodes = (double *)std::malloc(sizeof(double) * 8 * max<Long>(N, 1));
  std::memcpy(*nodes, S.data(), sizeof(double) * 8 * N);
  *n_nodes = N;
  *pairs = (Long *)std::malloc(sizeof(Long) * max<size_t>(touching.size(), 1));
  std::memcpy(*pairs, touching.data(), sizeof(Long) * touching.size());
  *n_pairs = touching.size() / 3;
  return 0;
}

void release(void *p) { std::free(p); }

// ---------------------------------------------------------------- profiles

// out[i][t] is the mean of vol at p + t*n over a disc of the given radius in the plane of patch i, t = -reach..reach.
void sample_normal(const uint8_t *vol, Long nz, Long ny, Long nx, Long N, const float *points, const float *normals,
                   int reach, int radius, int step, float *out) {
#pragma omp parallel for schedule(dynamic, 512)
  for (Long i = 0; i < N; i++) {
    const float *p = points + 3 * i, *n = normals + 3 * i;
    int k = 0;
    for (int j = 1; j < 3; j++)
      if (std::fabs(n[j]) < std::fabs(n[k])) k = j;
    float e[3] = {0, 0, 0};
    e[k] = 1;
    float a[3] = {n[1] * e[2] - n[2] * e[1], n[2] * e[0] - n[0] * e[2], n[0] * e[1] - n[1] * e[0]};
    const float l = std::sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
    for (float &x : a) x /= l;
    const float b[3] = {n[1] * a[2] - n[2] * a[1], n[2] * a[0] - n[0] * a[2], n[0] * a[1] - n[1] * a[0]};
    float *o = out + i * (2 * reach + 1);
    std::fill(o, o + 2 * reach + 1, 0.f);
    int c = 0;
    for (int u = -radius; u <= radius; u += step)
      for (int w = -radius; w <= radius; w += step) {
        if (u * u + w * w > (radius + 1) * (radius + 1)) continue;
        c++;
        for (int t = -reach; t <= reach; t++) {
          const float z = min(max(p[0] + u * a[0] + w * b[0] + t * n[0], 0.f), nz - 1.001f);
          const float y = min(max(p[1] + u * a[1] + w * b[1] + t * n[1], 0.f), ny - 1.001f);
          const float x = min(max(p[2] + u * a[2] + w * b[2] + t * n[2], 0.f), nx - 1.001f);
          const Long iz = z, iy = y, ix = x;
          const float dz = z - iz, dy = y - iy, dx = x - ix;
          const uint8_t *q = vol + (iz * ny + iy) * nx + ix;
          auto row = [&](const uint8_t *q) { return q[0] * (1 - dx) + q[1] * dx; };
          o[t + reach] += (row(q) * (1 - dy) + row(q + nx) * dy) * (1 - dz) +
                          (row(q + ny * nx) * (1 - dy) + row(q + ny * nx + nx) * dy) * dz;
        }
      }
    for (int t = 0; t <= 2 * reach; t++) o[t] /= c;
  }
}

// ---------------------------------------------------------------- contraction

struct Hypothesis {
  float turn, link, conflict;
};
struct Candidate {
  float gain;
  int a, b;
  float turn;
  bool operator<(const Candidate &o) const { return gain < o.gain; }
};
typedef std::unordered_map<int, vector<Hypothesis>> Neighbours;
static const float BIN = 1.5708f;  // hypotheses closer than a quarter turn are one

static Hypothesis *closest(vector<Hypothesis> &v, float turn) {
  Hypothesis *best = nullptr;
  float d = BIN;
  for (auto &h : v)
    if (std::fabs(h.turn - turn) < d) {
      d = std::fabs(h.turn - turn);
      best = &h;
    }
  return best;
}

static void add(vector<Hypothesis> &v, float turn, float link, float conflict) {
  Hypothesis *h = closest(v, turn);
  if (!h) {
    v.push_back({turn, link, conflict});
    return;
  }
  const float old = h->link + h->conflict, now = link + conflict;
  h->turn = (h->turn * old + turn * now) / (old + now + 1e-12f);
  h->link += link;
  h->conflict += conflict;
}

// Edges u-v with the turn from u to v in radians; weight > 0 attracts, < 0 repels.
// label: cluster of every node; turn_of: its turn inside the cluster. Returns the number of joins.
int contract(int n, Long m, const int *u, const int *v, const float *turn, const float *weight, float window,
             float stop, int *label, float *turn_of) {
  vector<Neighbours> adj(n);
  vector<vector<int>> members(n);
  for (int i = 0; i < n; i++) {
    label[i] = i;
    turn_of[i] = 0;
    members[i] = {i};
  }
  for (Long e = 0; e < m; e++) {
    if (u[e] == v[e]) continue;
    const float link = max(weight[e], 0.f), conflict = max(-weight[e], 0.f);
    add(adj[u[e]][v[e]], turn[e], link, conflict);
    add(adj[v[e]][u[e]], -turn[e], link, conflict);
  }
  auto gain = [&](const vector<Hypothesis> &all, const Hypothesis &h) {
    float g = h.link;
    for (auto &o : all)
      if (std::fabs(o.turn - h.turn) < window) g -= o.conflict;
    return g;
  };
  std::priority_queue<Candidate> queue;
  auto push = [&](int a, int b, const vector<Hypothesis> &all) {
    for (auto &h : all)
      if (h.link > stop) {
        const float g = gain(all, h);
        if (g > stop) queue.push({g, a, b, h.turn});
      }
  };
  for (int a = 0; a < n; a++)
    for (auto &x : adj[a])
      if (a < x.first) push(a, x.first, x.second);

  int joins = 0;
  while (!queue.empty()) {
    const Candidate t = queue.top();
    queue.pop();
    int a = t.a, b = t.b;
    if (label[a] != a || label[b] != b) continue;
    auto it = adj[a].find(b);
    if (it == adj[a].end()) continue;
    const Hypothesis *h = closest(it->second, t.turn);
    if (!h) continue;
    const float g = gain(it->second, *h);
    if (g <= stop) continue;
    if (g < t.gain - 1e-4f * (1 + std::fabs(t.gain))) {  // outdated entry: put it back with its present value
      queue.push({g, a, b, h->turn});
      continue;
    }
    float s = h->turn;
    if (adj[a].size() + members[a].size() < adj[b].size() + members[b].size()) {
      std::swap(a, b);
      s = -s;
    }
    adj[a].erase(b);
    adj[b].erase(a);
    for (auto &x : adj[b]) {
      auto &mine = adj[a][x.first];
      for (auto &o : x.second) add(mine, o.turn + s, o.link, o.conflict);
      auto &theirs = adj[x.first];
      theirs.erase(b);
      vector<Hypothesis> back;
      for (auto &o : mine) back.push_back({-o.turn, o.link, o.conflict});
      theirs[a] = back;
      push(a, x.first, mine);
    }
    Neighbours().swap(adj[b]);
    for (int i : members[b]) {
      label[i] = a;
      turn_of[i] += s;
      members[a].push_back(i);
    }
    vector<int>().swap(members[b]);
    joins++;
  }
  return joins;
}
}
