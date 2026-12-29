/* -------------------------------------------------------------------------- *
 *                    Esrafilian2027BeamMeniscus.cpp                          *
 * -------------------------------------------------------------------------- *
 * Licensed under the Apache License, Version 2.0 (the "License"); you may    *
 * not use this file except in compliance with the License. You may obtain a  *
 * copy of the License at http://www.apache.org/licenses/LICENSE-2.0.         *
 *                                                                            *
 * Unless required by applicable law or agreed to in writing, software        *
 * distributed under the License is distributed on an "AS IS" BASIS,          *
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.   *
 * See the License for the specific language governing permissions and        *
 * limitations under the License.                                             *
 * -------------------------------------------------------------------------- */

#include <atomic>
#include <cstdlib>
#include <iostream>
#include "Esrafilian2027BeamMeniscus.h"
#include "Esrafilian2027ArticularContactForce.h"
#include <OpenSim/Simulation/Model/Blankevoort1991Ligament.h>
#include <OpenSim/Simulation/Model/GeometryPath.h>
#include <OpenSim/Simulation/Model/PathPoint.h>
#include <OpenSim/Simulation/Model/Model.h>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <map>
#include <numeric>
#include <set>

using namespace OpenSim;
using SimTK::Vec3;

//=============================================================================
// Small dense linear algebra (row major std::vector<double>)
//=============================================================================
namespace {

typedef std::vector<double> Mat;

// Eigenvalues and eigenvectors of a symmetric matrix (cyclic Jacobi).
// A is destroyed. V(i, j) = component i of eigenvector j. Sorted ascending.
void symmetricEigen(Mat A, int n, std::vector<double>& w, Mat& V)
{
    V.assign(n * n, 0.0);
    for (int i = 0; i < n; ++i) V[i * n + i] = 1.0;
    for (int sweep = 0; sweep < 200; ++sweep) {
        double off = 0, diag = 0;
        for (int i = 0; i < n; ++i) {
            diag += A[i * n + i] * A[i * n + i];
            for (int j = i + 1; j < n; ++j) off += A[i * n + j] * A[i * n + j];
        }
        if (off <= 1e-30 * diag || off == 0.0) break;
        for (int p = 0; p < n - 1; ++p) {
            for (int q = p + 1; q < n; ++q) {
                const double apq = A[p * n + q];
                if (std::abs(apq) < 1e-300) continue;
                const double theta = (A[q * n + q] - A[p * n + p]) / (2 * apq);
                const double t = ((theta >= 0) ? 1.0 : -1.0) /
                    (std::abs(theta) + std::sqrt(theta * theta + 1.0));
                const double c = 1.0 / std::sqrt(t * t + 1.0), s = t * c;
                for (int k = 0; k < n; ++k) {
                    const double akp = A[k * n + p], akq = A[k * n + q];
                    A[k * n + p] = c * akp - s * akq;
                    A[k * n + q] = s * akp + c * akq;
                }
                for (int k = 0; k < n; ++k) {
                    const double apk = A[p * n + k], aqk = A[q * n + k];
                    A[p * n + k] = c * apk - s * aqk;
                    A[q * n + k] = s * apk + c * aqk;
                }
                for (int k = 0; k < n; ++k) {
                    const double vkp = V[k * n + p], vkq = V[k * n + q];
                    V[k * n + p] = c * vkp - s * vkq;
                    V[k * n + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(),
        [&](int a, int b) { return A[a * n + a] < A[b * n + b]; });
    w.resize(n);
    Mat Vs(n * n);
    for (int j = 0; j < n; ++j) {
        w[j] = A[order[j] * n + order[j]];
        for (int i = 0; i < n; ++i) Vs[i * n + j] = V[i * n + order[j]];
    }
    V.swap(Vs);
}

// Solve the dense system A x = b (Gauss elimination with pivoting).
bool solveDense(Mat A, std::vector<double> b, int n, std::vector<double>& x)
{
    for (int c = 0; c < n; ++c) {
        int piv = c;
        for (int r = c + 1; r < n; ++r) {
            if (std::abs(A[r * n + c]) > std::abs(A[piv * n + c])) piv = r;
        }
        if (std::abs(A[piv * n + c]) < 1e-300) return false;
        if (piv != c) {
            for (int k = 0; k < n; ++k) std::swap(A[c * n + k], A[piv * n + k]);
            std::swap(b[c], b[piv]);
        }
        for (int r = c + 1; r < n; ++r) {
            const double f = A[r * n + c] / A[c * n + c];
            if (f == 0.0) continue;
            for (int k = c; k < n; ++k) A[r * n + k] -= f * A[c * n + k];
            b[r] -= f * b[c];
        }
    }
    x.assign(n, 0.0);
    for (int r = n - 1; r >= 0; --r) {
        double v = b[r];
        for (int k = r + 1; k < n; ++k) v -= A[r * n + k] * x[k];
        x[r] = v / A[r * n + r];
    }
    return true;
}

// 12 x 12 stiffness of a shear-flexible beam element, dofs (u, v, w, rx, ry,
// rz) at each end, x along the beam; Iz = int y^2 dA, Iy = int z^2 dA.
void beamStiffness(double E, double G, double Ar, double Iy, double Iz,
    double J, double L, double k[12][12], double fOut = 1.0, double fTor = 1.0,
    double fShear = 1.0)
{
    for (int i = 0; i < 12; ++i) for (int j = 0; j < 12; ++j) k[i][j] = 0.0;
    const double kap = 5.0 / 6.0;
    const double a = E * Ar / L, g = fTor * G * J / L;
    k[0][0] = a; k[0][6] = k[6][0] = -a; k[6][6] = a;
    k[3][3] = g; k[3][9] = k[9][3] = -g; k[9][9] = g;
    const int ixz[4] = {1, 5, 7, 11}, ixy[4] = {2, 4, 8, 10};
    for (int pass = 0; pass < 2; ++pass) {
        const double I = (pass == 0) ? Iz : Iy;
        const int* ix = (pass == 0) ? ixz : ixy;
        const double sg = (pass == 0) ? 1.0 : -1.0;
        const double Eb = (pass == 0) ? E : fOut * E;  // pass 1: along the thin direction
        const double ph = 12 * Eb * I / (kap * fShear * G * Ar * L * L);
        const double c = Eb * I / ((1 + ph) * L * L * L);
        const double m[4][4] = {
            {12, 6 * L * sg, -12, 6 * L * sg},
            {6 * L * sg, (4 + ph) * L * L, -6 * L * sg, (2 - ph) * L * L},
            {-12, -6 * L * sg, 12, -6 * L * sg},
            {6 * L * sg, (2 - ph) * L * L, -6 * L * sg, (4 + ph) * L * L}};
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) k[ix[i]][ix[j]] += c * m[i][j];
        }
    }
}

// Ray (origin o, direction d) against a triangle. Returns the ray parameter.
bool rayTriangle(const Vec3& o, const Vec3& d, const Vec3& v0, const Vec3& v1,
    const Vec3& v2, double& t)
{
    const Vec3 e1 = v1 - v0, e2 = v2 - v0;
    const Vec3 pv = d % e2;
    const double det = ~e1 * pv;
    if (std::abs(det) < 1e-300) return false;
    const double inv = 1.0 / det;
    const Vec3 tv = o - v0;
    const double u = (~tv * pv) * inv;
    if (u < -1e-9 || u > 1 + 1e-9) return false;
    const Vec3 qv = tv % e1;
    const double v = (~d * qv) * inv;
    if (v < -1e-9 || u + v > 1 + 1e-9) return false;
    t = (~e2 * qv) * inv;
    return true;
}

std::string lowercase(std::string s)
{
    std::transform(s.begin(), s.end(), s.begin(),
        [](unsigned char c) { return (char)std::tolower(c); });
    return s;
}

} // namespace

//=============================================================================
// Esrafilian2027MeniscusRing
//=============================================================================
double Esrafilian2027MeniscusRing::angle(const Vec3& p) const
{
    const double two_pi = 2.0 * SimTK::Pi;
    const double t = std::atan2(~(p - _center) * _e2, ~(p - _center) * _e1);
    double x = std::fmod(t - _start + 0.3, two_pi);
    if (x < 0) x += two_pi;
    return x - 0.3;
}

void Esrafilian2027MeniscusRing::buildFromSurfaces(
    const std::vector<Vec3>& sv, const std::vector<std::array<int, 3>>& st,
    const std::vector<Vec3>& iv, const std::vector<std::array<int, 3>>& it,
    int number_of_sections, double hoop_modulus, double shear_modulus,
    int number_of_shapes)
{
    std::vector<Vec3> nodes(sv);
    nodes.insert(nodes.end(), iv.begin(), iv.end());
    OPENSIM_THROW_IF(sv.size() < 3 || iv.size() < 3 || st.empty() ||
        it.empty(), Exception,
        "Esrafilian2027MeniscusRing: the meniscus surfaces are empty.");

    // thin direction of the meniscus
    Vec3 mean(0);
    for (const Vec3& p : nodes) mean += p;
    mean /= (double)nodes.size();
    Mat cov(9, 0.0);
    for (const Vec3& p : nodes) {
        const Vec3 d = p - mean;
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
            cov[a * 3 + b] += d[a] * d[b];
        }
    }
    std::vector<double> w;
    Mat V;
    symmetricEigen(cov, 3, w, V);
    const Vec3 axis(V[0], V[3], V[6]);            // smallest variance
    const Vec3 p1(V[2], V[5], V[8]), p2(V[1], V[4], V[7]);

    Vec3 ms(0), mi(0);
    for (const Vec3& p : sv) ms += p;
    for (const Vec3& p : iv) mi += p;
    const double side = (~(ms / (double)sv.size() - mi / (double)iv.size())
        * axis >= 0) ? 1.0 : -1.0;
    const Vec3 dir = -side * axis; // from the first surface to the second

    // bounding boxes of the second surface in the plane of the meniscus
    const int ni = (int)it.size();
    std::vector<double> box(4 * ni);
    for (int k = 0; k < ni; ++k) {
        double lo1 = SimTK::Infinity, hi1 = -SimTK::Infinity;
        double lo2 = SimTK::Infinity, hi2 = -SimTK::Infinity;
        for (int c = 0; c < 3; ++c) {
            const Vec3& p = iv[it[k][c]];
            lo1 = std::min(lo1, ~p * p1); hi1 = std::max(hi1, ~p * p1);
            lo2 = std::min(lo2, ~p * p2); hi2 = std::max(hi2, ~p * p2);
        }
        box[4 * k] = lo1; box[4 * k + 1] = hi1;
        box[4 * k + 2] = lo2; box[4 * k + 3] = hi2;
    }

    // columns between the surfaces, each cut into cells
    const int ncell = 4;
    std::vector<Vec3> centers;
    std::vector<double> volumes;
    for (const std::array<int, 3>& tri : st) {
        const Vec3& a = sv[tri[0]];
        const Vec3& b = sv[tri[1]];
        const Vec3& c = sv[tri[2]];
        const Vec3 cen = (a + b + c) / 3.0;
        const Vec3 nrm = (b - a) % (c - a);
        const double projected_area = 0.5 * std::abs(~nrm * axis);
        const double c1 = ~cen * p1, c2 = ~cen * p2;
        double best = SimTK::Infinity;
        for (int k = 0; k < ni; ++k) {
            if (c1 < box[4 * k] || c1 > box[4 * k + 1] ||
                c2 < box[4 * k + 2] || c2 > box[4 * k + 3]) continue;
            double t;
            if (rayTriangle(cen, dir, iv[it[k][0]], iv[it[k][1]],
                    iv[it[k][2]], t) && t > 0 && t < best) { best = t; }
        }
        if (!(best < SimTK::Infinity) || projected_area <= 0) continue;
        for (int k = 0; k < ncell; ++k) {
            centers.push_back(cen + dir * (best * (k + 0.5) / ncell));
            volumes.push_back(projected_area * best / ncell);
        }
    }
    OPENSIM_THROW_IF(centers.size() < 100, Exception,
        "Esrafilian2027MeniscusRing: the two contact surfaces of the "
        "meniscus do not face each other (no volume between them).");

    build(nodes, centers, volumes, number_of_sections, hoop_modulus,
        shear_modulus, number_of_shapes);
}

void Esrafilian2027MeniscusRing::build(const std::vector<Vec3>& X,
    const std::vector<Vec3>& ec, const std::vector<double>& ev,
    int Ns, double E, double G, int number_of_shapes)
{
    const int ne = (int)ec.size(), nn = (int)X.size();
    OPENSIM_THROW_IF(Ns < 4 || number_of_shapes < 1 ||
        number_of_shapes > 6 * Ns - 6, Exception,
        "Esrafilian2027MeniscusRing: number_of_sections must be at least 4 "
        "and number_of_shapes between 1 and 6 * number_of_sections - 6.");
    _ns = Ns;
    _nshapes = number_of_shapes;

    // volume centroid and principal axes of the nodes
    Vec3 c0(0);
    _volume = 0;
    for (int e = 0; e < ne; ++e) { c0 += ec[e] * ev[e]; _volume += ev[e]; }
    c0 /= _volume;
    Vec3 mean(0);
    for (const Vec3& p : X) mean += p;
    mean /= (double)nn;
    Mat cov(9, 0.0);
    for (const Vec3& p : X) {
        const Vec3 d = p - mean;
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
            cov[a * 3 + b] += d[a] * d[b];
        }
    }
    std::vector<double> w;
    Mat V;
    symmetricEigen(cov, 3, w, V);
    _e1 = Vec3(V[2], V[5], V[8]);
    _e2 = Vec3(V[1], V[4], V[7]);
    _axis = Vec3(V[0], V[3], V[6]);

    // circle fit in the plane of the meniscus
    {
        Mat N(9, 0.0);
        std::vector<double> rhs(3, 0.0), sol;
        for (int e = 0; e < ne; ++e) {
            const double q1 = ~(ec[e] - c0) * _e1, q2 = ~(ec[e] - c0) * _e2;
            const double row[3] = {2 * q1, 2 * q2, 1.0};
            const double y = q1 * q1 + q2 * q2;
            for (int a = 0; a < 3; ++a) {
                rhs[a] += row[a] * y;
                for (int b = 0; b < 3; ++b) N[a * 3 + b] += row[a] * row[b];
            }
        }
        OPENSIM_THROW_IF(!solveDense(N, rhs, 3, sol), Exception,
            "Esrafilian2027MeniscusRing: circle fit of the meniscus failed.");
        _center = c0 + sol[0] * _e1 + sol[1] * _e2;
    }

    // arc angle from one horn to the other
    std::vector<double> th(ne);
    for (int e = 0; e < ne; ++e) {
        th[e] = std::atan2(~(ec[e] - _center) * _e2, ~(ec[e] - _center) * _e1);
    }
    {
        std::vector<double> s(th);
        std::sort(s.begin(), s.end());
        double gap = -1;
        int at = 0;
        for (int k = 0; k < ne; ++k) {
            const double g = (k + 1 < ne) ? s[k + 1] - s[k] :
                s[0] + 2 * SimTK::Pi - s[k];
            if (g > gap) { gap = g; at = k; }
        }
        _start = s[(at + 1) % ne];
    }
    double tmin = SimTK::Infinity, tmax = -SimTK::Infinity;
    for (int e = 0; e < ne; ++e) {
        th[e] = angle(ec[e]);
        tmin = std::min(tmin, th[e]);
        tmax = std::max(tmax, th[e]);
    }

    // sections
    std::vector<int> bin(ne);
    std::vector<double> vol(Ns, 0.0);
    _r.assign(Ns, Vec3(0));
    _thc.assign(Ns, 0.0);
    for (int e = 0; e < ne; ++e) {
        int b = (int)std::floor((th[e] - tmin) / (tmax + 1e-9 - tmin) * Ns);
        b = std::min(std::max(b, 0), Ns - 1);
        bin[e] = b;
        vol[b] += ev[e];
        _r[b] += ec[e] * ev[e];
        _thc[b] += th[e] * ev[e];
    }
    for (int i = 0; i < Ns; ++i) {
        OPENSIM_THROW_IF(!(vol[i] > 0), Exception,
            "Esrafilian2027MeniscusRing: a cross-section of the meniscus is "
            "empty. Use fewer sections (number_of_sections) or a finer mesh.");
        _r[i] /= vol[i];
        _thc[i] /= vol[i];
    }
    _tan.assign(Ns, Vec3(0));
    std::vector<double> ds(Ns);
    _area.assign(Ns, 0.0);
    for (int i = 0; i < Ns; ++i) {
        _tan[i] = (i == 0) ? _r[1] - _r[0] : (i == Ns - 1) ?
            _r[Ns - 1] - _r[Ns - 2] : (_r[i + 1] - _r[i - 1]) / 2.0;
        ds[i] = _tan[i].norm();
        _tan[i] /= ds[i];
        _area[i] = vol[i] / ds[i];
    }
    _n1.assign(Ns, Vec3(0));
    _i1.assign(Ns, 0.0);
    _i2.assign(Ns, 0.0);
    {
        std::vector<Mat> sec(Ns, Mat(9, 0.0));
        for (int e = 0; e < ne; ++e) {
            const int i = bin[e];
            Vec3 d = ec[e] - _r[i];
            d -= (~d * _tan[i]) * _tan[i];
            for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
                sec[i][a * 3 + b] += ev[e] * d[a] * d[b] / ds[i];
            }
        }
        for (int i = 0; i < Ns; ++i) {
            symmetricEigen(sec[i], 3, w, V);
            _n1[i] = Vec3(V[2], V[5], V[8]);
            _i1[i] = w[2];
            _i2[i] = w[1];
            if (i > 0 && ~_n1[i] * _n1[i - 1] < 0) _n1[i] = -_n1[i];
        }
    }

    // beam assembly
    const int nd = 6 * Ns;
    Mat K(nd * nd, 0.0);
    for (int i = 0; i < Ns - 1; ++i) {
        Vec3 x = _r[i + 1] - _r[i];
        const double L = x.norm();
        x /= L;
        Vec3 y = _n1[i] + _n1[i + 1];
        y -= (~y * x) * x;
        y /= y.norm();
        const Vec3 z = x % y;
        const Vec3 lam[3] = {x, y, z};
        const double a = (_area[i] + _area[i + 1]) / 2;
        const double iz = (_i1[i] + _i1[i + 1]) / 2;
        const double iy = (_i2[i] + _i2[i + 1]) / 2;
        const double J = a * a * a * a /
            (4 * SimTK::Pi * SimTK::Pi * (iy + iz));
        double k[12][12];
        beamStiffness(E, G, a, iy, iz, J, L, k, _fOut, _fTor, _fShear);
        // T = blockdiag(lam x 4): local = T global
        double T[12][12];
        for (int r = 0; r < 12; ++r) for (int c = 0; c < 12; ++c) {
            T[r][c] = (r / 3 == c / 3) ? lam[r % 3][c % 3] : 0.0;
        }
        double kT[12][12];
        for (int r = 0; r < 12; ++r) for (int c = 0; c < 12; ++c) {
            double v = 0;
            for (int m = 0; m < 12; ++m) v += k[r][m] * T[m][c];
            kT[r][c] = v;
        }
        for (int r = 0; r < 12; ++r) for (int c = 0; c < 12; ++c) {
            double v = 0;
            for (int m = 0; m < 12; ++m) v += T[m][r] * kT[m][c];
            K[(6 * i + r) * nd + (6 * i + c)] += v;
        }
    }

    // mass-like matrix of the node displacements: M = S^T S / number of nodes
    Mat M(nd * nd, 0.0);
    for (const Vec3& p : X) {
        const double t = angle(p);
        int j = (int)(std::lower_bound(_thc.begin(), _thc.end(), t) -
            _thc.begin()) - 1;
        j = std::min(std::max(j, 0), Ns - 2);
        double wt = (t - _thc[j]) / (_thc[j + 1] - _thc[j]);
        wt = std::min(std::max(wt, 0.0), 1.0);
        // u = sum_i w_i (t_i + theta_i x (p - r_i))
        double S[3][12];
        for (int side = 0; side < 2; ++side) {
            const int i = j + side;
            const double wi = side ? wt : 1 - wt;
            const Vec3 d = p - _r[i];
            const double sk[3][3] = {
                {0, -d[2], d[1]}, {d[2], 0, -d[0]}, {-d[1], d[0], 0}};
            for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) {
                S[r][6 * side + c] = (r == c) ? wi : 0.0;
                S[r][6 * side + 3 + c] = -wi * sk[r][c];
            }
        }
        for (int a = 0; a < 12; ++a) for (int b = 0; b < 12; ++b) {
            double v = 0;
            for (int r = 0; r < 3; ++r) v += S[r][a] * S[r][b];
            M[(6 * j + a) * nd + (6 * j + b)] += v / nn;
        }
    }

    // softest shapes: (K + eps M) phi = lambda M phi
    double trK = 0, trM = 0;
    for (int i = 0; i < nd; ++i) { trK += K[i * nd + i]; trM += M[i * nd + i]; }
    for (int i = 0; i < nd * nd; ++i) K[i] += 1e-9 * trK / nd * M[i];
    for (int i = 0; i < nd; ++i) M[i * nd + i] += 1e-12 * trM / nd;
    Mat Lc(nd * nd, 0.0); // Cholesky M = L L^T
    for (int i = 0; i < nd; ++i) {
        for (int j = 0; j <= i; ++j) {
            double v = M[i * nd + j];
            for (int k = 0; k < j; ++k) v -= Lc[i * nd + k] * Lc[j * nd + k];
            if (i == j) {
                OPENSIM_THROW_IF(!(v > 0), Exception,
                    "Esrafilian2027MeniscusRing: the surface nodes do not "
                    "define the motion of all sections. Use fewer sections "
                    "(number_of_sections) or a finer mesh.");
                Lc[i * nd + i] = std::sqrt(v);
            }
            else { Lc[i * nd + j] = v / Lc[j * nd + j]; }
        }
    }
    // C = L^-1 K L^-T
    Mat Y(nd * nd); // Y = L^-1 K
    for (int c = 0; c < nd; ++c) {
        for (int i = 0; i < nd; ++i) {
            double v = K[i * nd + c];
            for (int k = 0; k < i; ++k) v -= Lc[i * nd + k] * Y[k * nd + c];
            Y[i * nd + c] = v / Lc[i * nd + i];
        }
    }
    Mat C(nd * nd); // C^T = L^-1 Y^T
    for (int c = 0; c < nd; ++c) {
        for (int i = 0; i < nd; ++i) {
            double v = Y[c * nd + i];
            for (int k = 0; k < i; ++k) v -= Lc[i * nd + k] * C[c * nd + k];
            C[c * nd + i] = v / Lc[i * nd + i];
        }
    }
    for (int i = 0; i < nd; ++i) for (int j = i + 1; j < nd; ++j) {
        const double v = 0.5 * (C[i * nd + j] + C[j * nd + i]);
        C[i * nd + j] = C[j * nd + i] = v;
    }
    std::vector<double> lam;
    Mat Yv;
    symmetricEigen(C, nd, lam, Yv);
    _lambda.assign(_nshapes, 0.0);
    _phi.assign(nd * _nshapes, 0.0);
    for (int k = 0; k < _nshapes; ++k) {
        const int m = 6 + k; // after the six rigid motions
        _lambda[k] = lam[m];
        for (int i = nd - 1; i >= 0; --i) { // phi = L^-T y
            double v = Yv[i * nd + m];
            for (int q = i + 1; q < nd; ++q) {
                v -= Lc[q * nd + i] * _phi[q * _nshapes + k];
            }
            _phi[i * _nshapes + k] = v / Lc[i * nd + i];
        }
    }
}

void Esrafilian2027MeniscusRing::basis(const Vec3& p,
    std::vector<double>& B) const
{
    B.assign(3 * _nshapes, 0.0);
    const double t = angle(p);
    int j = (int)(std::lower_bound(_thc.begin(), _thc.end(), t) -
        _thc.begin()) - 1;
    j = std::min(std::max(j, 0), _ns - 2);
    double wt = (t - _thc[j]) / (_thc[j + 1] - _thc[j]);
    wt = std::min(std::max(wt, 0.0), 1.0);
    for (int side = 0; side < 2; ++side) {
        const int i = j + side;
        const double wi = side ? wt : 1 - wt;
        const Vec3 d = p - _r[i];
        for (int k = 0; k < _nshapes; ++k) {
            const double* q = &_phi[(6 * i) * _nshapes + k];
            const Vec3 tr(q[0], q[_nshapes], q[2 * _nshapes]);
            const Vec3 rot(q[3 * _nshapes], q[4 * _nshapes], q[5 * _nshapes]);
            const Vec3 u = (tr + rot % d) * wi;
            for (int c = 0; c < 3; ++c) B[3 * k + c] += u[c];
        }
    }
}

//=============================================================================
// Esrafilian2027BeamMeniscus
//=============================================================================
Esrafilian2027BeamMeniscus::Esrafilian2027BeamMeniscus()
{
    constructProperties();
}

void Esrafilian2027BeamMeniscus::constructProperties()
{
    constructProperty_meniscus_model("beam");
    constructProperty_contact_forces();
    constructProperty_ligaments();
    constructProperty_number_of_sections(32);
    constructProperty_number_of_shapes(10);
    constructProperty_hoop_modulus(30.0e6);
    constructProperty_shear_modulus(300.0e6);
    constructProperty_out_of_plane_bending_scale(1.0);
    constructProperty_torsion_scale(1.0);
    constructProperty_transverse_shear_scale(1.0);
}

void Esrafilian2027BeamMeniscus::extendFinalizeFromProperties()
{
    Super::extendFinalizeFromProperties();
}

int Esrafilian2027BeamMeniscus::setMeniscusModel(Model& model,
    const std::string& meniscus_model)
{
    OPENSIM_THROW_IF(meniscus_model != "rigid" && meniscus_model != "beam",
        Exception, "meniscus_model must be 'rigid' or 'beam', but it is '" +
        meniscus_model + "'.");
    model.finalizeFromProperties();
    model.finalizeConnections();

    // menisci that have a component already
    std::set<std::string> covered;
    int count = 0;
    for (Esrafilian2027BeamMeniscus& m :
            model.updComponentList<Esrafilian2027BeamMeniscus>()) {
        m.set_meniscus_model(meniscus_model);
        for (int i = 0; i < m.getProperty_contact_forces().size(); ++i) {
            covered.insert(m.get_contact_forces(i));
        }
        ++count;
    }
    if (meniscus_model == "rigid") { return count; }

    // contacts whose casting mesh is on a meniscus, by body
    std::map<std::string, std::vector<std::string>> by_body;
    std::map<std::string, std::string> body_name;
    for (const Esrafilian2027ArticularContactForce& c :
            model.getComponentList<Esrafilian2027ArticularContactForce>()) {
        const std::string path = c.getAbsolutePathString();
        if (covered.count(path) || covered.count(c.getName())) continue;
        const Esrafilian2027ContactMesh& mesh =
            c.getConnectee<Esrafilian2027ContactMesh>("casting_mesh");
        const Frame& base = mesh.getFrame().findBaseFrame();
        if (lowercase(mesh.getName()).find("menisc") == std::string::npos &&
            lowercase(base.getName()).find("menisc") == std::string::npos) {
            continue;
        }
        by_body[base.getAbsolutePathString()].push_back(path);
        body_name[base.getAbsolutePathString()] = base.getName();
    }
    for (const auto& item : by_body) {
        Esrafilian2027BeamMeniscus* m = new Esrafilian2027BeamMeniscus();
        m->setName(body_name[item.first] + "_beam");
        m->set_meniscus_model(meniscus_model);
        for (const std::string& path : item.second) {
            m->append_contact_forces(path);
        }
        model.addComponent(m);
        ++count;
    }
    model.finalizeConnections();
    return count;
}

void Esrafilian2027BeamMeniscus::extendAddToSystem(
    SimTK::MultibodySystem& system) const
{
    Super::extendAddToSystem(system);

    const int ns = get_number_of_shapes();
    OPENSIM_THROW_IF_FRMOBJ(ns < 1 || ns > 64, InvalidPropertyValue,
        getProperty_number_of_shapes().getName(),
        "number_of_shapes must be between 1 and 64.");
    _amplitudesCV = addCacheVariable("amplitudes",
        SimTK::Vector(ns, 0.0), SimTK::Stage::Position);
    // start of the next solution; it is kept when the pose changes
    _last_amplitudesCV = addCacheVariable("last_amplitudes",
        SimTK::Vector(ns, 0.0), SimTK::Stage::Model);

    OPENSIM_THROW_IF_FRMOBJ(get_meniscus_model() != "rigid" &&
        get_meniscus_model() != "beam", InvalidPropertyValue,
        getProperty_meniscus_model().getName(),
        "meniscus_model must be 'rigid' or 'beam', but it is '" +
        get_meniscus_model() + "'.");

    _contacts.clear();
    _ligaments.clear();
    _body.reset();
    const Model& model = getModel();

    std::vector<const Esrafilian2027ArticularContactForce*> contacts;
    for (int i = 0; i < getProperty_contact_forces().size(); ++i) {
        const std::string& path = get_contact_forces(i);
        const Esrafilian2027ArticularContactForce* found = nullptr;
        for (const Esrafilian2027ArticularContactForce& c : model
                .getComponentList<Esrafilian2027ArticularContactForce>()) {
            if (c.getAbsolutePathString() == path || c.getName() == path) {
                found = &c;
                break;
            }
        }
        if (!found) {
            // e.g. a tool removed the contacts of this meniscus from the
            // model (a COMAK worker keeps the forces of its own joints only)
            log_info("{}: contact '{}' is not in the model; the meniscus "
                "stays rigid.", getName(), path);
            for (auto* c : contacts) c->setCastingMeshDeformer(nullptr);
            return;
        }
        contacts.push_back(found);
    }

    if (!isBeam()) {
        for (auto* c : contacts) c->setCastingMeshDeformer(nullptr);
        return;
    }

    OPENSIM_THROW_IF_FRMOBJ(contacts.size() != 2, Exception,
        "A beam meniscus needs two contact_forces (its superior and its "
        "inferior surface as casting meshes), but " +
        std::to_string(contacts.size()) + " are listed.");

    // surfaces in the frame of the meniscus body
    std::vector<std::vector<Vec3>> verts(2), centers(2);
    std::vector<ContactInfo> infos; // (kept only if everything below worked)
    std::vector<std::vector<std::array<int, 3>>> tris(2);
    for (int k = 0; k < 2; ++k) {
        const Esrafilian2027ArticularContactForce& c = *contacts[k];
        OPENSIM_THROW_IF_FRMOBJ(c.get_contact_method() != "distance_field",
            Exception, "The beam meniscus model is not supported with ray "
            "casting. Set <contact_method>distance_field</contact_method> on "
            "contact '" + c.getName() + "' to use meniscus_model 'beam' (or "
            "use meniscus_model 'rigid' with ray_cast).");
        const Esrafilian2027ContactMesh& mesh =
            c.getConnectee<Esrafilian2027ContactMesh>("casting_mesh");
        const PhysicalFrame& frame = mesh.getMeshFrame();
        const Frame& base = frame.findBaseFrame();
        const PhysicalFrame* body = dynamic_cast<const PhysicalFrame*>(&base);
        OPENSIM_THROW_IF_FRMOBJ(!body, Exception, "The casting mesh of '" +
            c.getName() + "' is not on a body.");
        if (k == 0) { _body.reset(body); }
        OPENSIM_THROW_IF_FRMOBJ(body != _body.get(), Exception,
            "The casting meshes of the contact_forces are not on the same "
            "body (the meniscus).");
        const SimTK::Transform X_BM = frame.findTransformInBaseFrame();

        ContactInfo info;
        info.force = &c;
        info.R_BM = X_BM.R();
        infos.push_back(info);

        const SimTK::Vector_<Vec3>& v = mesh.getVertexLocations();
        for (int i = 0; i < v.size(); ++i) verts[k].push_back(X_BM * v[i]);
        for (const std::vector<int>& t : mesh.getTriangleConnectivity()) {
            tris[k].push_back({t[0], t[1], t[2]});
        }
        const SimTK::Vector_<Vec3>& cen = mesh.getTriangleCenters();
        for (int i = 0; i < cen.size(); ++i) centers[k].push_back(X_BM * cen[i]);
    }
    OPENSIM_THROW_IF_FRMOBJ(&contacts[0]->getConnectee<
        Esrafilian2027ContactMesh>("casting_mesh") == &contacts[1]->
        getConnectee<Esrafilian2027ContactMesh>("casting_mesh"), Exception,
        "The two contact_forces have the same casting mesh; the superior and "
        "the inferior surface of the meniscus are needed.");

    _ring.setStiffnessScales(get_out_of_plane_bending_scale(), get_torsion_scale(),
        get_transverse_shear_scale());
    _ring.buildFromSurfaces(verts[0], tris[0], verts[1], tris[1],
        get_number_of_sections(), get_hoop_modulus(), get_shear_modulus(), ns);

    std::vector<double> B;
    for (int k = 0; k < 2; ++k) {
        infos[k].basis.resize(centers[k].size() * 3 * ns);
        for (size_t i = 0; i < centers[k].size(); ++i) {
            _ring.basis(centers[k][i], B);
            std::copy(B.begin(), B.end(),
                infos[k].basis.begin() + i * 3 * ns);
        }
    }
    // (only now: an exception above leaves the meniscus without contacts,
    // which getAmplitudes() treats as rigid, and the contacts undeformed)
    _contacts = std::move(infos);
    for (int k = 0; k < 2; ++k) { contacts[k]->setCastingMeshDeformer(this); }

    // ligaments attached to the meniscus
    std::vector<const Blankevoort1991Ligament*> ligs;
    for (const Blankevoort1991Ligament& lig :
            model.getComponentList<Blankevoort1991Ligament>()) {
        bool listed = getProperty_ligaments().size() == 0;
        for (int i = 0; i < getProperty_ligaments().size(); ++i) {
            if (get_ligaments(i) == lig.getAbsolutePathString() ||
                get_ligaments(i) == lig.getName()) { listed = true; }
        }
        if (listed) ligs.push_back(&lig);
    }
    for (const Blankevoort1991Ligament* lig : ligs) {
        const GeometryPath* path =
            dynamic_cast<const GeometryPath*>(&lig->getPath());
        if (!path) continue;
        const PathPointSet& points = path->getPathPointSet();
        for (int i = 0; i < points.getSize(); ++i) {
            const PathPoint* pp = dynamic_cast<const PathPoint*>(&points[i]);
            if (!pp) {
                // (a moving or conditional point has no fixed location on the
                // meniscus: it does not load the shape)
                if (&points[i].getParentFrame().findBaseFrame() ==
                        _body.get()) {
                    log_warn("{}: point '{}' of ligament '{}' is on the "
                        "meniscus but is not a fixed PathPoint ({}); it is "
                        "not used for the shape of the beam meniscus.",
                        getName(), points[i].getName(), lig->getName(),
                        points[i].getConcreteClassName());
                }
                continue;
            }
            const PhysicalFrame& parent = pp->getParentFrame();
            if (&parent.findBaseFrame() != _body.get()) continue;
            LigamentInfo info;
            info.ligament = lig;
            info.point = pp;
            _ring.basis(parent.findTransformInBaseFrame() *
                pp->get_location(), info.basis);
            _ligaments.push_back(info);
        }
    }

    const std::vector<double>& lam = _ring.getShapeStiffness();
    log_info("{}: beam meniscus on '{}': {} sections, volume {:.0f} mm3, {} "
        "shapes with stiffness {:.3g} to {:.3g} N/mm, {} ligament points.",
        getName(), _body->getName(), _ring.getNumSections(),
        _ring.getVolume() * 1e9, ns, lam.front() * 1e-3, lam.back() * 1e-3,
        _ligaments.size());
}

SimTK::Vector Esrafilian2027BeamMeniscus::getAmplitudes(
    const SimTK::State& state) const
{
    if (!isBeam() || _contacts.empty()) {
        return SimTK::Vector(get_number_of_shapes(), 0.0);
    }
    if (isCacheVariableValid(state, _amplitudesCV)) {
        return getCacheVariableValue(state, _amplitudesCV);
    }
    SimTK::Vector a;
    solveAmplitudes(state, a);
    setCacheVariableValue(state, _amplitudesCV, a);
    setCacheVariableValue(state, _last_amplitudesCV, a);
    return a;
}

double Esrafilian2027BeamMeniscus::getMaxDisplacement(
    const SimTK::State& state) const
{
    if (!isBeam() || _contacts.empty()) return 0.0;
    const SimTK::Vector a = getAmplitudes(state);
    const int ns = a.size();
    double worst = 0;
    for (const ContactInfo& c : _contacts) {
        const int n = (int)c.basis.size() / (3 * ns);
        for (int i = 0; i < n; ++i) {
            Vec3 u(0);
            const double* B = &c.basis[i * 3 * ns];
            for (int k = 0; k < ns; ++k) {
                for (int d = 0; d < 3; ++d) u[d] += B[3 * k + d] * a[k];
            }
            worst = std::max(worst, u.norm());
        }
    }
    return worst;
}

SimTK::Vec3 Esrafilian2027BeamMeniscus::getDisplacementAt(
    const SimTK::State& state, const SimTK::Vec3& point) const
{
    Vec3 u(0);
    if (!isBeam() || _contacts.empty()) return u;
    const SimTK::Vector a = getAmplitudes(state);
    std::vector<double> B;
    _ring.basis(point, B);
    for (int k = 0; k < a.size(); ++k) {
        for (int d = 0; d < 3; ++d) u[d] += B[3 * k + d] * a[k];
    }
    return u;
}

void Esrafilian2027BeamMeniscus::addTriangleDisplacements(
    const SimTK::State& state,
    const Esrafilian2027ArticularContactForce& contact,
    SimTK::Vector_<Vec3>& centers) const
{
    if (!isBeam()) return;
    for (const ContactInfo& c : _contacts) {
        if (c.force != &contact) continue;
        const SimTK::Vector a = getAmplitudes(state);
        const int ns = a.size();
        for (int i = 0; i < centers.size(); ++i) {
            Vec3 u(0);
            const double* B = &c.basis[i * 3 * ns];
            for (int k = 0; k < ns; ++k) {
                for (int d = 0; d < 3; ++d) u[d] += B[3 * k + d] * a[k];
            }
            centers[i] += ~c.R_BM * u;
        }
        return;
    }
}

namespace {
// counters of the shape solves (OPENSIM_BEAM_MENISCUS_DEBUG); cost in thread CPU
// time, which does not depend on the load of the computer
struct ShapeSolveStats {
    std::atomic<long> solves{0}, failures{0}, restarts{0}, with_differences{0},
        with_damped{0}, evals_plain{0}, evals_tangent{0}, evals_difference{0},
        iterations{0}, first_step_ok{0}, warm{0};
    std::atomic<long long> ns_solve{0}, ns_plain{0}, ns_tangent{0};
};
inline long long threadCpuNs() {
    timespec t; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t);
    return (long long)t.tv_sec * 1000000000LL + t.tv_nsec;
}
ShapeSolveStats& shapeStats() { static ShapeSolveStats s; return s; }
}

void Esrafilian2027BeamMeniscus::solveAmplitudes(const SimTK::State& state,
    SimTK::Vector& a) const
{
    const int ns = get_number_of_shapes();
    const std::vector<double>& lam = _ring.getShapeStiffness();
    static const bool debug_stats =
        std::getenv("OPENSIM_BEAM_MENISCUS_DEBUG") != nullptr;
    const long long t_solve0 = debug_stats ? threadCpuNs() : 0;
    long n_plain = 0, n_tangent = 0, n_fd = 0, n_restart = 0;
    bool first_ok = false, was_warm = false;

    // start from the last solution of this state (the result does not
    // depend on the start: the iteration runs to convergence)
    a.resize(ns);
    a = 0;
    if (isCacheVariableValid(state, _last_amplitudesCV)) {
        a = getCacheVariableValue(state, _last_amplitudesCV);
        was_warm = true;
    }

    // ligaments: force on the meniscus at the attachment, and its change
    // when the attachment moves (first order), in the frame of the body
    const SimTK::Transform X_GB = _body->getTransformInGround(state);
    std::vector<double> lig_load(ns, 0.0);     // sum B^T f
    Mat lig_stiffness(ns * ns, 0.0);           // sum kt (B^T n)(B^T n)^T
    for (const LigamentInfo& info : _ligaments) {
        const Blankevoort1991Ligament& lig = *info.ligament;
        const double L0 = lig.get_slack_length();
        const double strain = lig.getLength(state) / L0 - 1.0;
        if (strain <= 0) continue;
        const double k = lig.get_linear_stiffness();
        const double et = lig.get_transition_strain();
        const double tension = (strain < et) ?
            0.5 * k / et * strain * strain : k * (strain - et / 2);
        const double kt = ((strain < et) ? k * strain / et : k) / L0;

        const GeometryPath& path = lig.getGeometryPath();
        const Array<AbstractPathPoint*>& current = path.getCurrentPath(state);
        int at = -1;
        for (int i = 0; i < current.getSize(); ++i) {
            if (current[i] == info.point) at = i;
        }
        if (at < 0) continue;
        const Vec3 here = current[at]->getLocationInGround(state);
        for (int side = -1; side <= 1; side += 2) {
            const int other = at + side;
            if (other < 0 || other >= current.getSize()) continue;
            Vec3 n = current[other]->getLocationInGround(state) - here;
            const double len = n.norm();
            if (!(len > 1e-9)) continue;
            n = ~X_GB.R() * (n / len);
            std::vector<double> v(ns);
            for (int q = 0; q < ns; ++q) {
                v[q] = info.basis[3 * q] * n[0] + info.basis[3 * q + 1] * n[1]
                    + info.basis[3 * q + 2] * n[2];
                lig_load[q] += tension * v[q];
            }
            for (int p = 0; p < ns; ++p) for (int q = 0; q < ns; ++q) {
                lig_stiffness[p * ns + q] += kt * v[p] * v[q];
            }
        }
    }

    SimTK::Vector proximity, pressure;
    SimTK::Vector_<Vec3> force, centers;
    // residual r = (lambda + K_lig) x - Q_contact(x) - Q_lig and its
    // (approximate) derivative J; returns the norm of r
    // With tangent = true, J is the derivative with the exact tangent of the
    // 'frpve' pressure solve (computeCastingContactAtCenters()); otherwise,
    // and for another formulation, its main part only (the stiffness of
    // every triangle along its force).
    std::vector<SimTK::Vector_<Vec3>> d_center(ns), d_force;
    auto evaluate = [&](const std::vector<double>& x, std::vector<double>& r,
            Mat& J, bool tangent) -> double {
        const long long t_eval0 = debug_stats ? threadCpuNs() : 0;
        struct Count {
            bool on; bool tangent; long long t0; long& plain; long& tan;
            ~Count() {
                if (!on) return;
                const long long dt = threadCpuNs() - t0;
                if (tangent) { ++tan; shapeStats().ns_tangent += dt; }
                else { ++plain; shapeStats().ns_plain += dt; }
            }
        } count{debug_stats, tangent, t_eval0, n_plain, n_tangent};
        // residual r = (lambda + K_lig) a - Q_contact(a) - Q_lig
        std::fill(J.begin(), J.end(), 0.0);
        for (int p = 0; p < ns; ++p) {
            r[p] = lam[p] * x[p] - lig_load[p];
            J[p * ns + p] = lam[p];
            for (int q = 0; q < ns; ++q) {
                r[p] += lig_stiffness[p * ns + q] * x[q];
                J[p * ns + q] += lig_stiffness[p * ns + q];
            }
        }
        for (const ContactInfo& c : _contacts) {
            const Esrafilian2027ContactMesh& mesh = c.force->getConnectee<
                Esrafilian2027ContactMesh>("casting_mesh");
            centers = mesh.getTriangleCenters();
            const int n = centers.size();
            for (int i = 0; i < n; ++i) {
                Vec3 u(0);
                const double* B = &c.basis[i * 3 * ns];
                for (int k = 0; k < ns; ++k) {
                    for (int d = 0; d < 3; ++d) u[d] += B[3 * k + d] * x[k];
                }
                centers[i] += ~c.R_BM * u;
            }
            if (tangent) {
                for (int k = 0; k < ns; ++k) {
                    d_center[k].resize(n);
                    for (int i = 0; i < n; ++i) {
                        const double* B = &c.basis[i * 3 * ns];
                        d_center[k][i] = ~c.R_BM * Vec3(B[3 * k],
                            B[3 * k + 1], B[3 * k + 2]);
                    }
                }
                c.force->computeCastingContactAtCenters(state, centers,
                    proximity, pressure, force, &d_center, &d_force);
            }
            else {
                d_force.clear();
                c.force->computeCastingContactAtCenters(state, centers,
                    proximity, pressure, force);
            }
            const bool exact = tangent && (int)d_force.size() == ns;
            for (int i = 0; i < n; ++i) {
                if (pressure[i] <= 0 || proximity[i] <= 0) continue;
                const Vec3 f = c.R_BM * force[i];
                const double fn = f.norm();
                if (!(fn > 0)) continue;
                const double* B = &c.basis[i * 3 * ns];
                if (exact) {
                    for (int k = 0; k < ns; ++k) {
                        r[k] -= B[3 * k] * f[0] + B[3 * k + 1] * f[1] +
                            B[3 * k + 2] * f[2];
                    }
                    for (int q = 0; q < ns; ++q) {
                        const Vec3 df = c.R_BM * d_force[q][i];
                        for (int p = 0; p < ns; ++p) {
                            J[p * ns + q] -= B[3 * p] * df[0] +
                                B[3 * p + 1] * df[1] + B[3 * p + 2] * df[2];
                        }
                    }
                    continue;
                }
                // local stiffness of the triangle along its force
                const double kn = fn / proximity[i];
                double v[64];
                for (int k = 0; k < ns; ++k) {
                    const double bf = B[3 * k] * f[0] + B[3 * k + 1] * f[1] +
                        B[3 * k + 2] * f[2];
                    r[k] -= bf;
                    v[k] = bf / fn;
                }
                for (int p = 0; p < ns; ++p) {
                    const double kv = kn * v[p];
                    for (int q = 0; q < ns; ++q) J[p * ns + q] += kv * v[q];
                }
            }
        }
        double norm = 0;
        for (int p = 0; p < ns; ++p) norm += r[p] * r[p];
        return std::sqrt(norm);
    };

    // Newton iteration with the tangent of the contact (the derivative of
    // the pressure solve; only the changes of the contact normals and of the
    // fade-out at a free edge are left out of it). A backtracking line
    // search on the norm of the residual keeps the iteration safe:
    // triangles enter and leave the contact, so the residual is only
    // piecewise smooth.
    // The shape must be a smooth function of the pose to near machine
    // precision: the integrators and COMAK take finite differences of the
    // contact force with changes of about 1e-5 N, and a shape that is only
    // converged to 1e-11 m already leaves about 1e-6 N of noise in it (the
    // settle and sweep simulations then crawl with tiny steps).
    //
    // The iteration must not give up early: a shape that is not converged
    // is a jump of the contact force for the integrator, and the settle
    // simulation then stalls. So when the Newton step does not decrease the
    // residual (a kink of the residual, or the parts left out of the
    // tangent matter), a damped step (Levenberg-Marquardt) is tried, then
    // the derivative by finite differences. The first trial step is limited
    // to max_step: longer steps of the shape leave the range in which the
    // derivative means anything.
    const double tolerance = 1e-15; // m
    const double max_step = 5e-4;   // m, largest change of a shape per step
    static const bool debug =
        std::getenv("OPENSIM_BEAM_MENISCUS_DEBUG") != nullptr;
    std::vector<double> x(ns), xt(ns), r(ns), rt(ns), rhs(ns), da;
    Mat J(ns * ns), Jt(ns * ns);
    double norm = 0, step = SimTK::Infinity;
    int iter = 0, evaluations = 0, n_differences = 0, n_damped = 0;

    // trial step x + alpha d, alpha halved until the residual decreases;
    auto search = [&](const std::vector<double>& d, int halvings,
            double& alpha, double& norm_t) -> bool {
        double longest = 0;
        for (int p = 0; p < ns; ++p) longest = std::max(longest, std::abs(d[p]));
        if (!(longest < SimTK::Infinity)) return false;
        alpha = (longest > max_step) ? max_step / longest : 1.0;
        for (int ls = 0; ls <= halvings; ++ls, alpha *= 0.5) {
            for (int p = 0; p < ns; ++p) xt[p] = x[p] + alpha * d[p];
            norm_t = evaluate(xt, rt, Jt, false);
            ++evaluations;
            if (norm_t <= (1.0 - 1e-4 * alpha) * norm) return true;
        }
        return false;
    };
    // derivative of the residual at x by finite differences
    auto differences = [&](Mat& Jfd) {
        const double h = 1e-7; // m
        std::vector<double> xp(x), rp(ns), rm(ns);
        Mat unused(ns * ns);
        for (int q = 0; q < ns; ++q) {
            xp[q] = x[q] + h;
            evaluate(xp, rp, unused, false);
            xp[q] = x[q] - h;
            evaluate(xp, rm, unused, false);
            xp[q] = x[q];
            for (int p = 0; p < ns; ++p) {
                Jfd[p * ns + q] = (rp[p] - rm[p]) / (2 * h);
            }
        }
        evaluations += 2 * ns;
        n_fd += 2 * ns;
        ++n_differences;
    };

    auto iterate = [&]() {
        norm = evaluate(x, r, J, true);
        ++evaluations;
        step = SimTK::Infinity;
        bool from_differences = false; // J is the one of differences() at x
        for (iter = 0; iter < 100; ++iter) {
            for (int p = 0; p < ns; ++p) rhs[p] = -r[p];
            bool accepted = false;
            double alpha = 1.0, norm_t = 0;
            if (solveDense(J, rhs, ns, da)) {
                accepted = search(da, from_differences ? 24 : 8, alpha,
                    norm_t);
            }
            if (!accepted) {
                // damped step: (J^T J + mu D) da = -J^T r
                Mat H(ns * ns, 0.0), A(ns * ns);
                std::vector<double> g(ns, 0.0);
                for (int p = 0; p < ns; ++p) for (int q = 0; q < ns; ++q) {
                    g[q] -= J[p * ns + q] * r[p];
                    for (int m = 0; m < ns; ++m) {
                        H[q * ns + m] += J[p * ns + q] * J[p * ns + m];
                    }
                }
                ++n_damped;
                for (double mu = 1e-3; mu < 1e7 && !accepted; mu *= 30) {
                    A = H;
                    for (int p = 0; p < ns; ++p) {
                        A[p * ns + p] += mu * (H[p * ns + p] + 1e-12);
                    }
                    if (!solveDense(A, g, ns, da)) continue;
                    accepted = search(da, 3, alpha, norm_t);
                }
            }
            if (!accepted) {
                // no decrease in any direction of this J: once more with
                // finite differences; if that fails too, the residual is at
                // the limit of its accuracy (or at a kink) and x is kept
                if (from_differences) break;
                differences(J);
                from_differences = true;
                continue;
            }
            step = 0;
            for (int p = 0; p < ns; ++p) {
                step = std::max(step, std::abs(alpha * da[p]));
            }
            if (iter == 0 && alpha == 1.0 && !from_differences) first_ok = true;
            // Broyden: J += (dr - J dx) dx^T / (dx . dx); the exact tangent
            // is computed once, at the start (it costs as much as ns + 1
            // evaluations), and corrected with the observed changes
            double dx2 = 0;
            for (int p = 0; p < ns; ++p) {
                dx2 += alpha * da[p] * alpha * da[p];
            }
            if (dx2 > 0) {
                for (int p = 0; p < ns; ++p) {
                    double e = rt[p] - r[p];
                    for (int q = 0; q < ns; ++q) {
                        e -= J[p * ns + q] * alpha * da[q];
                    }
                    for (int q = 0; q < ns; ++q) {
                        J[p * ns + q] += e * alpha * da[q] / dx2;
                    }
                }
            }
            x = xt; r = rt; norm = norm_t;
            from_differences = false;
            if (step < tolerance) { break; }
        }
    };
    // (a stop without a step and with a small residual is a start that was
    // the solution already)
    // (a solve ends as failed only when the unbalanced shape load is above
    // 0.05 N: the solves that ended with 0.001 to 0.0075 N used to be
    // repeated from the undeformed shape (500 to 750 evaluations each, about
    // a third of all evaluations of a walking trial); 0.05 N is below
    // 0.01 % of the load of a loaded meniscus)
    auto failed = [&]() { return !(step < 1e-8) && norm > 0.05; };

    for (int p = 0; p < ns; ++p) x[p] = a[p];
    iterate();
    if (failed()) {
        // once more from the undeformed shape; the better of the two is kept
        ++n_restart;
        const std::vector<double> x_first(x);
        const double norm_first = norm, step_first = step;
        std::fill(x.begin(), x.end(), 0.0);
        iterate();
        if (!(norm < norm_first)) {
            x = x_first; norm = norm_first; step = step_first;
        }
    }
    for (int p = 0; p < ns; ++p) a[p] = x[p];
    _last_iterations = iter + 1;
    if (debug) {
        ShapeSolveStats& st = shapeStats();
        const long solves = ++st.solves;
        st.ns_solve += threadCpuNs() - t_solve0;
        st.evals_plain += n_plain - n_fd; st.evals_tangent += n_tangent;
        st.evals_difference += n_fd; st.iterations += iter + 1;
        st.restarts += n_restart; if (first_ok) ++st.first_step_ok;
        if (was_warm) ++st.warm;
        if (n_differences) ++st.with_differences;
        if (n_damped) ++st.with_damped;
        if (failed()) ++st.failures;
        if (solves % 5000 == 1 && std::getenv("OPENSIM_BEAM_MENISCUS_CHECK")) {
            Mat Ja(ns * ns), Jf(ns * ns);
            evaluate(x, r, Ja, true);
            differences(Jf);
            double worst = 0, scale = 0;
            for (int p = 0; p < ns * ns; ++p) {
                worst = std::max(worst, std::abs(Ja[p] - Jf[p]));
                scale = std::max(scale, std::abs(Jf[p]));
            }
            std::cerr << "BEAM_DEBUG tangent check: largest difference to "
                "finite differences " << worst << " of " << scale << " ("
                << 100 * worst / scale << " %)" << std::endl;
        }
        if (failed()) {
            if (st.failures <= 40) {
                std::cerr << "BEAM_DEBUG fail " << getName() << " t "
                    << state.getTime() << " norm " << norm << " step " << step
                    << " iter " << iter << " evaluations " << evaluations
                    << std::endl;
            }
        }
        if (solves % 2000 == 0) {
            const double n = (double)solves;
            std::cerr << "BEAM_DEBUG solves " << solves << " failures "
                << st.failures << " restarts " << st.restarts
                << " warm " << st.warm / n << " first-step-ok " << st.first_step_ok / n
                << " with-differences " << st.with_differences / n
                << " with-damped " << st.with_damped / n
                << " | per solve: iterations " << st.iterations / n
                << " plain-evals " << st.evals_plain / n << " tangent-evals "
                << st.evals_tangent / n << " fd-evals " << st.evals_difference / n
                << " | cpu ms per solve " << st.ns_solve / n / 1e6
                << " plain-eval ms " << (double)st.ns_plain / std::max(1L, st.evals_plain + st.evals_difference) / 1e6
                << " tangent-eval ms " << (double)st.ns_tangent / std::max(1L, st.evals_tangent.load()) / 1e6
                << " | total cpu s " << st.ns_solve / 1e9 << std::endl;
        }
    }
    if (failed() && !_convergence_warning_issued) {
        _convergence_warning_issued = true;
        log_warn("{}: the shape of the beam meniscus did not converge at "
            "time {} (last change {} m, unbalanced shape load {} N after {} "
            "iterations). This warning is shown once.", getName(),
            state.getTime(), step, norm, iter);
    }
}
