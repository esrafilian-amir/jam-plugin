/* -------------------------------------------------------------------------- *
 *                    OpenSim:  Esrafilian2027DistanceField.cpp                    *
 * -------------------------------------------------------------------------- */

#include "Esrafilian2027DistanceField.h"

#include <OpenSim/Common/Exception.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <cstdio>
#include <cstring>

using SimTK::Vec3;

namespace OpenSim {

namespace {

// relative tolerance of equal distances (field_grid_snap)
const double kTie = 1e-12;

enum Region { FACE = 0, VERT_A, VERT_B, VERT_C, EDGE_AB, EDGE_BC, EDGE_CA };

// Closest point on triangle abc to p (Ericson, Real-Time Collision Detection)
// and the feature (face, vertex or edge) it lies on.
Vec3 closestPointOnTriangle(const Vec3& p, const Vec3& a, const Vec3& b,
    const Vec3& c, Region& region)
{
    const Vec3 ab = b - a, ac = c - a, ap = p - a;
    const double d1 = SimTK::dot(ab, ap), d2 = SimTK::dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) { region = VERT_A; return a; }

    const Vec3 bp = p - b;
    const double d3 = SimTK::dot(ab, bp), d4 = SimTK::dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) { region = VERT_B; return b; }

    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) {
        region = EDGE_AB;
        return a + ab * (d1 / (d1 - d3));
    }

    const Vec3 cp = p - c;
    const double d5 = SimTK::dot(ab, cp), d6 = SimTK::dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) { region = VERT_C; return c; }

    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) {
        region = EDGE_CA;
        return a + ac * (d2 / (d2 - d6));
    }

    const double va = d3 * d6 - d5 * d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0) {
        region = EDGE_BC;
        return b + (c - b) * ((d4 - d3) / ((d4 - d3) + (d5 - d6)));
    }

    const double denom = 1.0 / (va + vb + vc);
    region = FACE;
    return a + ab * (vb * denom) + ac * (vc * denom);
}

inline std::uint64_t edgeKey(int a, int b)
{
    if (a > b) { std::swap(a, b); }
    return (std::uint64_t(a) << 32) | std::uint32_t(b);
}

inline double boxDist2(const Vec3& p, const Vec3& lo, const Vec3& hi)
{
    double d2 = 0;
    for (int d = 0; d < 3; ++d) {
        const double e = std::max(std::max(lo[d] - p[d], p[d] - hi[d]), 0.0);
        d2 += e * e;
    }
    return d2;
}

} // namespace

Esrafilian2027DistanceField::Esrafilian2027DistanceField(
    const SimTK::Vector_<Vec3>& vertices,
    const std::vector<std::vector<int>>& faces,
    double voxel_size, double negative_band, double edge_taper_width,
    bool snap_to_lattice, double positive_band)
    : _h(voxel_size), _band(negative_band), _pos_band(positive_band),
      _taper(edge_taper_width)
{
    OPENSIM_THROW_IF(!(voxel_size > 0.0), Exception,
        "Esrafilian2027DistanceField: the voxel size must be positive.");
    OPENSIM_THROW_IF(faces.empty() || vertices.size() == 0, Exception,
        "Esrafilian2027DistanceField: the mesh is empty.");

    const int nv = (int)vertices.size();
    const int nf = (int)faces.size();
    _v.resize(nv);
    for (int i = 0; i < nv; ++i) { _v[i] = vertices[i]; }
    _f.resize(nf);
    for (int f = 0; f < nf; ++f) {
        _f[f] = {faces[f][0], faces[f][1], faces[f][2]};
    }

    // Face normals, edge and vertex pseudo-normals ------------------------
    _face_normal.assign(nf, Vec3(0));
    _vert_normal.assign(nv, Vec3(0));
    _vert_rim.assign(nv, 0);
    _edges.reserve(size_t(nf) * 2);

    for (int f = 0; f < nf; ++f) {
        const int* v = _f[f].data();
        Vec3 n = (_v[v[1]] - _v[v[0]]) % (_v[v[2]] - _v[v[0]]);
        const double len = n.norm();
        n = (len > 0) ? Vec3(n / len) : Vec3(0);
        _face_normal[f] = n;

        for (int k = 0; k < 3; ++k) {
            const int i0 = v[k], i1 = v[(k + 1) % 3], i2 = v[(k + 2) % 3];
            const Vec3 e1 = _v[i1] - _v[i0];
            const Vec3 e2 = _v[i2] - _v[i0];
            const double l1 = e1.norm(), l2 = e2.norm();
            double angle = 0;
            if (l1 > 0 && l2 > 0) {
                angle = std::acos(std::max(-1.0,
                    std::min(1.0, SimTK::dot(e1, e2) / (l1 * l2))));
            }
            _vert_normal[i0] += n * angle;

            EdgeInfo& e = _edges[edgeKey(i0, i1)];
            e.normal_sum += n;
            e.count++;
        }
    }
    for (const auto& kv : _edges) {
        if (kv.second.count == 1) {
            _num_boundary_edges++;
            _vert_rim[int(kv.first >> 32)] = 1;
            _vert_rim[int(kv.first & 0xffffffffu)] = 1;
            _boundary_edges.push_back({_v[int(kv.first >> 32)],
                                       _v[int(kv.first & 0xffffffffu)]});
        }
    }

    if (!_boundary_edges.empty()) {
        _edge_order.resize(_boundary_edges.size());
        for (int e = 0; e < (int)_edge_order.size(); ++e) { _edge_order[e] = e; }
        _edge_bvh.reserve(_boundary_edges.size());
        buildEdgeBvh(0, (int)_edge_order.size());
    }

    // Bounding volume hierarchy ---------------------------------------------
    _bvh_tri.resize(nf);
    for (int f = 0; f < nf; ++f) { _bvh_tri[f] = f; }
    _bvh.reserve(size_t(2) * nf);
    buildBvh(0, nf);

    // Grid (the nodes are computed when they are needed) -----------------------
    Vec3 lo(std::numeric_limits<double>::max());
    Vec3 hi(-std::numeric_limits<double>::max());
    for (int i = 0; i < nv; ++i) {
        for (int d = 0; d < 3; ++d) {
            lo[d] = std::min(lo[d], _v[i][d]);
            hi[d] = std::max(hi[d], _v[i][d]);
        }
    }
    const double margin = std::max(negative_band, positive_band)
        + 2.0 * voxel_size;
    _snap = snap_to_lattice;
    if (_snap) {
        // nodes at integer multiples of the voxel size in the frame of the
        // mesh (so a mirrored mesh has its nodes on the mirrored nodes)
        for (int d = 0; d < 3; ++d) {
            _ofs[d] = (long long)std::floor((lo[d] - margin) / voxel_size);
            _origin[d] = double(_ofs[d]) * voxel_size;
        }
    } else {
        _origin = lo - Vec3(margin);
        _ofs[0] = _ofs[1] = _ofs[2] = 0;
    }
    long long nblocks = 1;
    for (int d = 0; d < 3; ++d) {
        _n[d] = _snap ?
            (int)std::ceil((hi[d] + margin - _origin[d]) / voxel_size) + 2 :
            (int)std::ceil((hi[d] - lo[d] + 2 * margin) / voxel_size) + 2;
        _nb[d] = (_n[d] + B - 1) / B;
        nblocks *= _nb[d];
    }
    OPENSIM_THROW_IF(nblocks > 200000000LL, Exception,
        "Esrafilian2027DistanceField: the grid would have " +
        std::to_string(nblocks) + " blocks. Increase the voxel size or reduce "
        "max_proximity.");
    _blocks.resize((size_t)nblocks);
    _block_ready = std::vector<std::atomic<unsigned char>>((size_t)nblocks);
    for (auto& r : _block_ready) { r.store(0); }
}

int Esrafilian2027DistanceField::buildEdgeBvh(int start, int count)
{
    const int id = (int)_edge_bvh.size();
    _edge_bvh.emplace_back();
    Vec3 lo(std::numeric_limits<double>::max());
    Vec3 hi(-std::numeric_limits<double>::max());
    Vec3 clo = lo, chi = hi;
    for (int t = start; t < start + count; ++t) {
        const std::array<Vec3, 2>& e = _boundary_edges[_edge_order[t]];
        for (int d = 0; d < 3; ++d) {
            lo[d] = std::min(lo[d], std::min(e[0][d], e[1][d]));
            hi[d] = std::max(hi[d], std::max(e[0][d], e[1][d]));
            const double c = e[0][d] + e[1][d];
            clo[d] = std::min(clo[d], c);
            chi[d] = std::max(chi[d], c);
        }
    }
    _edge_bvh[id].lo = lo;
    _edge_bvh[id].hi = hi;
    if (count <= 4) {
        _edge_bvh[id].start = start;
        _edge_bvh[id].count = count;
        return id;
    }
    int axis = 0;
    for (int d = 1; d < 3; ++d) {
        if (chi[d] - clo[d] > chi[axis] - clo[axis]) { axis = d; }
    }
    const int mid = count / 2;
    auto centre = [&](int e) {
        return _boundary_edges[e][0][axis] + _boundary_edges[e][1][axis];
    };
    std::nth_element(_edge_order.begin() + start,
        _edge_order.begin() + start + mid, _edge_order.begin() + start + count,
        [&](int a, int b) { return centre(a) < centre(b); });
    const int l = buildEdgeBvh(start, mid);
    const int r = buildEdgeBvh(start + mid, count - mid);
    _edge_bvh[id].left = l;
    _edge_bvh[id].right = r;
    return id;
}

bool Esrafilian2027DistanceField::matches(
    const SimTK::Vector_<Vec3>& vertices,
    const std::vector<std::vector<int>>& faces,
    double voxel_size, double negative_band, double edge_taper_width,
    bool snap_to_lattice) const
{
    if (_h != voxel_size || _band != negative_band ||
        _taper != edge_taper_width || _snap != snap_to_lattice ||
        (int)_v.size() != vertices.size() || _f.size() != faces.size()) {
        return false;
    }
    for (int i = 0; i < (int)_v.size(); ++i) {
        if (std::memcmp(&_v[i], &vertices[i], sizeof(Vec3)) != 0) {
            return false;
        }
    }
    for (size_t f = 0; f < _f.size(); ++f) {
        if (faces[f].size() < 3 || _f[f][0] != faces[f][0] ||
            _f[f][1] != faces[f][1] || _f[f][2] != faces[f][2]) {
            return false;
        }
    }
    return true;
}

std::shared_ptr<Esrafilian2027DistanceField> Esrafilian2027DistanceField::getShared(
    const SimTK::Vector_<Vec3>& vertices,
    const std::vector<std::vector<int>>& faces,
    double voxel_size, double negative_band, double edge_taper_width,
    bool snap_to_lattice)
{
    static std::mutex registry_mutex;
    static std::unordered_multimap<std::uint64_t,
        std::weak_ptr<Esrafilian2027DistanceField>> registry;

    std::uint64_t hash = 1469598103934665603ULL;
    auto mix = [&hash](const void* data, size_t n) {
        const unsigned char* b = static_cast<const unsigned char*>(data);
        for (size_t i = 0; i < n; ++i) {
            hash = (hash ^ b[i]) * 1099511628211ULL;
        }
    };
    for (int i = 0; i < vertices.size(); ++i) {
        mix(&vertices[i], sizeof(Vec3));
    }
    for (const std::vector<int>& f : faces) {
        mix(f.data(), f.size() * sizeof(int));
    }
    const double settings[3] = {voxel_size, negative_band, edge_taper_width};
    mix(settings, sizeof(settings));
    const unsigned char snap = snap_to_lattice ? 1 : 0;
    mix(&snap, 1);

    std::lock_guard<std::mutex> lock(registry_mutex);
    auto range = registry.equal_range(hash);
    for (auto it = range.first; it != range.second;) {
        std::shared_ptr<Esrafilian2027DistanceField> field = it->second.lock();
        if (!field) { it = registry.erase(it); continue; }
        if (field->matches(vertices, faces, voxel_size, negative_band,
                edge_taper_width, snap_to_lattice)) {
            return field;
        }
        ++it;
    }
    std::shared_ptr<Esrafilian2027DistanceField> field =
        std::make_shared<Esrafilian2027DistanceField>(vertices, faces, voxel_size,
            negative_band, edge_taper_width, snap_to_lattice);
    registry.emplace(hash, field);
    return field;
}

int Esrafilian2027DistanceField::buildBvh(int start, int count)
{
    const int id = (int)_bvh.size();
    _bvh.emplace_back();
    Vec3 lo(std::numeric_limits<double>::max());
    Vec3 hi(-std::numeric_limits<double>::max());
    Vec3 clo = lo, chi = hi;
    for (int t = start; t < start + count; ++t) {
        const std::array<int, 3>& tri = _f[_bvh_tri[t]];
        const Vec3 c = (_v[tri[0]] + _v[tri[1]] + _v[tri[2]]) / 3.0;
        for (int k = 0; k < 3; ++k) {
            const Vec3& p = _v[tri[k]];
            for (int d = 0; d < 3; ++d) {
                lo[d] = std::min(lo[d], p[d]);
                hi[d] = std::max(hi[d], p[d]);
            }
        }
        for (int d = 0; d < 3; ++d) {
            clo[d] = std::min(clo[d], c[d]);
            chi[d] = std::max(chi[d], c[d]);
        }
    }
    _bvh[id].lo = lo;
    _bvh[id].hi = hi;
    if (count <= 4) {
        _bvh[id].start = start;
        _bvh[id].count = count;
        return id;
    }
    int axis = 0;
    for (int d = 1; d < 3; ++d) {
        if (chi[d] - clo[d] > chi[axis] - clo[axis]) { axis = d; }
    }
    const int mid = count / 2;
    auto centroid = [&](int tri) {
        return _v[_f[tri][0]][axis] + _v[_f[tri][1]][axis] +
               _v[_f[tri][2]][axis];
    };
    std::nth_element(_bvh_tri.begin() + start, _bvh_tri.begin() + start + mid,
        _bvh_tri.begin() + start + count,
        [&](int a, int b) { return centroid(a) < centroid(b); });
    const int l = buildBvh(start, mid);
    const int r = buildBvh(start + mid, count - mid);
    _bvh[id].left = l;
    _bvh[id].right = r;
    return id;
}

Esrafilian2027DistanceField::Sample Esrafilian2027DistanceField::sample(
    const Vec3& p) const
{
    double best = std::numeric_limits<double>::max();
    int best_tri = -1;
    Region best_region = FACE;
    Vec3 best_cp(0);

    int stack[128];
    int sp = 0;
    stack[sp++] = 0;
    while (sp > 0) {
        const BvhNode& nd = _bvh[stack[--sp]];
        if (_snap ? (boxDist2(p, nd.lo, nd.hi) > best * (1.0 + kTie))
                  : (boxDist2(p, nd.lo, nd.hi) >= best)) { continue; }
        if (nd.left < 0) {
            for (int t = nd.start; t < nd.start + nd.count; ++t) {
                const int f = _bvh_tri[t];
                Region region;
                const Vec3 cp = closestPointOnTriangle(p, _v[_f[f][0]],
                    _v[_f[f][1]], _v[_f[f][2]], region);
                const Vec3 r = p - cp;
                const double d2 = SimTK::dot(r, r);
                if (_snap) {
                    // equal distances (the closest point is a vertex or on an
                    // edge shared by triangles) go to the triangle with the
                    // lowest index, whatever the order of the hierarchy, so
                    // that a mirrored mesh finds the same triangles
                    if (d2 < best * (1.0 - kTie) ||
                        (d2 <= best * (1.0 + kTie) && f < best_tri)) {
                        best = d2; best_tri = f; best_region = region;
                        best_cp = cp;
                    }
                }
                else if (d2 < best) {
                    best = d2; best_tri = f; best_region = region; best_cp = cp;
                }
            }
        }
        else {
            // the nearer child is visited first (pushed last)
            const double dl = boxDist2(p, _bvh[nd.left].lo, _bvh[nd.left].hi);
            const double dr = boxDist2(p, _bvh[nd.right].lo, _bvh[nd.right].hi);
            if (dl <= dr) { stack[sp++] = nd.right; stack[sp++] = nd.left; }
            else { stack[sp++] = nd.left; stack[sp++] = nd.right; }
        }
    }

    const int* v = _f[best_tri].data();
    Vec3 pn;
    bool rim = false;
    switch (best_region) {
    case FACE: pn = _face_normal[best_tri]; break;
    case VERT_A: pn = _vert_normal[v[0]]; rim = _vert_rim[v[0]] != 0; break;
    case VERT_B: pn = _vert_normal[v[1]]; rim = _vert_rim[v[1]] != 0; break;
    case VERT_C: pn = _vert_normal[v[2]]; rim = _vert_rim[v[2]] != 0; break;
    default: {
        const int e0 = (best_region == EDGE_AB) ? v[0] :
                       (best_region == EDGE_BC) ? v[1] : v[2];
        const int e1 = (best_region == EDGE_AB) ? v[1] :
                       (best_region == EDGE_BC) ? v[2] : v[0];
        const EdgeInfo& e = _edges.find(edgeKey(e0, e1))->second;
        pn = e.normal_sum;
        rim = (e.count == 1);
    }
    }
    const double dist = std::sqrt(best);
    // a point on the surface itself counts as outside
    const bool inside = SimTK::dot(p - best_cp, pn) < 0.0;
    Sample s;
    s.phi = inside ? -dist : dist;
    s.tri = best_tri;
    s.rim = rim;
    s.closest = best_cp;
    return s;
}

// 0 on a free edge of the mesh, 1 at the taper width or further away, smooth
// (smoothstep) in between.
double Esrafilian2027DistanceField::edgeWeight(const Vec3& c) const
{
    if (!(_taper > 0.0) || _boundary_edges.empty()) { return 1.0; }
    // The nearest free edge, from the hierarchy of the free edges. An edge at
    // the taper width or further gives the weight 1, so the search starts
    // from (a little more than) that distance; the distance found is the
    // same number as a search over all edges gives.
    const double cap = _taper * _taper * (1.0 + 1e-9);
    double best = cap;
    bool found = false;
    int stack[128];
    int sp = 0;
    stack[sp++] = 0;
    while (sp > 0) {
        const BvhNode& nd = _edge_bvh[stack[--sp]];
        if (boxDist2(c, nd.lo, nd.hi) > best * (1.0 + 1e-9)) { continue; }
        if (nd.left < 0) {
            for (int k = nd.start; k < nd.start + nd.count; ++k) {
                const std::array<Vec3, 2>& e = _boundary_edges[_edge_order[k]];
                const Vec3 ab = e[1] - e[0];
                const double len2 = SimTK::dot(ab, ab);
                double t = (len2 > 0) ? SimTK::dot(c - e[0], ab) / len2 : 0.0;
                t = std::max(0.0, std::min(1.0, t));
                const Vec3 r = c - (e[0] + ab * t);
                const double d2 = SimTK::dot(r, r);
                if (d2 < best) { best = d2; found = true; }
            }
        }
        else {
            stack[sp++] = nd.left;
            stack[sp++] = nd.right;
        }
    }
    if (!found) { return 1.0; }
    const double s = std::min(1.0, std::sqrt(best) / _taper);
    return s * s * (3.0 - 2.0 * s);
}

const Esrafilian2027DistanceField::Block& Esrafilian2027DistanceField::getBlock(
    int bi, int bj, int bk) const
{
    const size_t b = ((size_t)bk * _nb[1] + bj) * _nb[0] + bi;
    if (_block_ready[b].load(std::memory_order_acquire)) { return *_blocks[b]; }

    std::lock_guard<std::mutex> lock(_mutex);
    if (_block_ready[b].load(std::memory_order_acquire)) { return *_blocks[b]; }

    std::unique_ptr<Block> blk(new Block);
    // the nodes of the block first: the gradient of a node needs the distance
    // at its neighbours, which are nodes of this block for most of them
    std::vector<Vec3> node(B * B * B);
    std::vector<Sample> node_sample(B * B * B);
    for (int k = 0; k < B; ++k)
    for (int j = 0; j < B; ++j)
    for (int i = 0; i < B; ++i) {
        const int n = (k * B + j) * B + i;
        node[n] = _snap ?
            Vec3(double(_ofs[0] + bi * B + i) * _h,
                 double(_ofs[1] + bj * B + j) * _h,
                 double(_ofs[2] + bk * B + k) * _h) :
            _origin + Vec3((bi * B + i) * _h, (bj * B + j) * _h,
                           (bk * B + k) * _h);
        node_sample[n] = sample(node[n]);
    }
    // The distance at a point beside a node: that of the neighbour node if
    // the point is exactly that node (the usual case), else computed.
    const int stride[3] = {1, B, B * B};
    auto phi_at = [&](const Vec3& q, int n, int index, int d, int step) {
        const int other = index + step;
        if (other >= 0 && other < B) {
            const int m = n + step * stride[d];
            if (node[m][0] == q[0] && node[m][1] == q[1] &&
                node[m][2] == q[2]) {
                return node_sample[m].phi;
            }
        }
        return sample(q).phi;
    };
    for (int k = 0; k < B; ++k)
    for (int j = 0; j < B; ++j)
    for (int i = 0; i < B; ++i) {
        const int n = (k * B + j) * B + i;
        const int index[3] = {i, j, k};
        const Vec3& p = node[n];
        const Sample& s = node_sample[n];
        blk->phi[n] = (float)s.phi;
        // without a taper, a node whose nearest point is on a free edge has
        // no contact (like a ray that misses the mesh)
        blk->weight[n] = (_taper > 0.0) ? (float)edgeWeight(s.closest) :
                                          (s.rim ? 0.0f : 1.0f);
        blk->tri[n] = s.tri;
        blk->rim[n] = s.rim ? 1 : 0;
        for (int d = 0; d < 3; ++d) {
            Vec3 dp(0);
            dp[d] = _h;
            blk->grad[n * 3 + d] = (float)((phi_at(p + dp, n, index[d], d, 1) -
                phi_at(p - dp, n, index[d], d, -1)) / (2 * _h));
        }
    }
    _num_computed += B * B * B;
    _blocks[b] = std::move(blk);
    _block_ready[b].store(1, std::memory_order_release);
    return *_blocks[b];
}

bool Esrafilian2027DistanceField::evaluate(const Vec3& p, Query& q) const
{
    const Vec3 g = _snap ?
        Vec3(p[0] / _h - double(_ofs[0]), p[1] / _h - double(_ofs[1]),
             p[2] / _h - double(_ofs[2])) :
        (p - _origin) / _h;
    int i0[3];
    double t[3];
    for (int d = 0; d < 3; ++d) {
        // range check in double before the int conversion (also rejects NaN)
        if (!(g[d] >= 0.0 && g[d] < double(_n[d] - 1))) { return false; }
        const double fl = std::floor(g[d]);
        i0[d] = (int)fl;
        t[d] = g[d] - fl;
    }

    double phi = 0.0;
    Vec3 grad(0);
    int nearest = -1;
    double edge_weight = 0.0;
    double nearest_node_weight = 0.0;
    double nearest_w = -1.0;
    for (int c = 0; c < 8; ++c) {
        const int di = c & 1, dj = (c >> 1) & 1, dk = (c >> 2) & 1;
        const int i = i0[0] + di, j = i0[1] + dj, k = i0[2] + dk;
        const Block& blk = getBlock(i / B, j / B, k / B);
        const int n = ((k % B) * B + (j % B)) * B + (i % B);
        const double w = (di ? t[0] : 1 - t[0]) * (dj ? t[1] : 1 - t[1]) *
                         (dk ? t[2] : 1 - t[2]);
        phi += w * blk.phi[n];
        grad += Vec3(blk.grad[n * 3], blk.grad[n * 3 + 1],
                     blk.grad[n * 3 + 2]) * w;
        edge_weight += w * blk.weight[n];
        q.node_triangle[c] = blk.tri[n];
        q.node_weight[c] = w;
        if (w > nearest_w) {
            nearest_w = w; nearest = blk.tri[n]; nearest_node_weight = blk.weight[n];
        }
    }
    if (!(_taper > 0.0)) { edge_weight = nearest_node_weight; }

    if (!(phi < _pos_band) || phi < -_band) { return false; }
    const double gn = grad.norm();
    if (!(gn > 1e-9)) { return false; }

    q.depth = -phi;
    q.outward = grad / gn;
    q.triangle = nearest;
    q.weight = edge_weight;
    return true;
}

} // namespace OpenSim
