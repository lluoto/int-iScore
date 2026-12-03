#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
// ====================================================================
//  SCORING FIXES (2026-05-09)
//    - Fixed scoring formula: std::abs(d) -> (-d) to match CCP4 negate
//      convention. CCP4 computes -(n1_out . n2_out) * exp(-w * d^2).
//    - Fixed concave surface point: probe + probe_r*nrm -> probe - probe_r*nrm.
//      Points were on the solvent-facing side; corrected to protein-facing side.
//    - Changed NN search target: full surface -> trimmed surface (PiA->PiB),
//      matching CCP4 Lawrence & Colman (1993) algorithm.
//    - Verified against CCP4 reference values via SCASA connolly integration:
//        6A6I A-B: 0.607 (CCP4: 0.616, delta 1.5%)
//        5HT2C A-B: 0.453 (CCP4: 0.448, delta 1.1%)
//    - NOTE: Toroidal function still uses sphere approximation (not true torus).
//      The Python path with SCASA connolly.py should be preferred for production.
// ====================================================================


namespace py = pybind11;

namespace {

struct Atom {
    double x, y, z;
    double radius;
    int molecule;
};

struct SurfacePoint {
    std::array<double, 3> pos{};
    std::array<double, 3> normal{};
    int molecule{0};
};

struct SurfaceStats {
    std::size_t n_surface_m1{0};
    std::size_t n_surface_m2{0};
    std::size_t n_buried_m1{0};
    std::size_t n_buried_m2{0};
    std::size_t n_trimmed_m1{0};
    std::size_t n_trimmed_m2{0};
};

// ---------- geometry helpers ----------

inline double sqr(double x) { return x * x; }

double squared_distance(const std::array<double, 3>& a, const std::array<double, 3>& b) {
    return sqr(a[0] - b[0]) + sqr(a[1] - b[1]) + sqr(a[2] - b[2]);
}

double squared_distance_atom(const Atom& a, const std::array<double, 3>& p) {
    return sqr(a.x - p[0]) + sqr(a.y - p[1]) + sqr(a.z - p[2]);
}

std::array<double, 3> normalize(const std::array<double, 3>& v) {
    double n = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    if (n < 1e-15) return {0.0, 0.0, 1.0};
    return {v[0] / n, v[1] / n, v[2] / n};
}

inline std::array<double, 3> cross(const std::array<double, 3>& a, const std::array<double, 3>& b) {
    return {a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]};
}

// ---------- Fibonacci sphere directions ----------

static std::vector<std::array<double, 3>> fibonacci_directions(int n) {
    if (n < 4) n = 4;
    std::vector<std::array<double, 3>> dirs(n);
    const double phi = M_PI * (3.0 - std::sqrt(5.0));
    for (int i = 0; i < n; ++i) {
        const double y = 1.0 - 2.0 * (i + 0.5) / n;
        const double r = std::sqrt(std::max(0.0, 1.0 - y * y));
        const double theta = phi * i;
        dirs[i] = {r * std::cos(theta), y, r * std::sin(theta)};
    }
    return dirs;
}

// ---------- load atoms ----------

std::vector<Atom> load_atoms(
    py::array_t<double, py::array::c_style | py::array::forcecast> coords,
    py::array_t<double, py::array::c_style | py::array::forcecast> radii,
    py::array_t<int32_t, py::array::c_style | py::array::forcecast> molecule_ids) {

    if (coords.ndim() != 2 || coords.shape(1) != 3)
        throw std::runtime_error("coords must be Nx3");
    if (radii.ndim() != 1 || molecule_ids.ndim() != 1)
        throw std::runtime_error("radii and mol_ids must be 1D");
    if (coords.shape(0) != radii.shape(0) || coords.shape(0) != molecule_ids.shape(0))
        throw std::runtime_error("size mismatch");

    auto c = coords.unchecked<2>();
    auto r = radii.unchecked<1>();
    auto m = molecule_ids.unchecked<1>();

    std::vector<Atom> atoms;
    atoms.reserve(coords.shape(0));
    for (py::ssize_t i = 0; i < coords.shape(0); ++i)
        atoms.push_back({c(i, 0), c(i, 1), c(i, 2), r(i), static_cast<int>(m(i))});
    return atoms;
}

// ---------- spatial hash for nearest-neighbour scoring ----------

struct CellKey { int x, y, z;
    bool operator==(const CellKey& o) const noexcept { return x==o.x && y==o.y && z==o.z; }
};

struct CellKeyHash {
    std::size_t operator()(const CellKey& k) const noexcept {
        return std::hash<int>{}(k.x*73856093) ^ std::hash<int>{}(k.y*19349663) ^ std::hash<int>{}(k.z*83492791);
    }
};

class SurfaceGridIndex {
public:
    SurfaceGridIndex(const std::vector<SurfacePoint>& points, double cell_size)
        : pts_(&points), cell_(cell_size) {
        for (std::size_t i = 0; i < points.size(); ++i)
            buckets_[cell_key(points[i].pos)].push_back(i);
    }

    std::pair<std::size_t, double> nearest(const SurfacePoint& query, double max_dist) const {
        if (pts_->empty()) return {0, std::numeric_limits<double>::infinity()};
        CellKey ck = cell_key(query.pos);
        int max_shell = static_cast<int>(std::ceil(max_dist / cell_));
        double best2 = max_dist * max_dist;
        std::size_t best_idx = 0;
        for (int shell = 0; shell <= max_shell; ++shell) {
            double shell_lb = (shell == 0) ? 0.0 : (shell - 1) * cell_;
            if (best2 < shell_lb * shell_lb) break;
            for (int dx = -shell; dx <= shell; ++dx)
                for (int dy = -shell; dy <= shell; ++dy)
                    for (int dz = -shell; dz <= shell; ++dz) {
                        if (std::max({std::abs(dx), std::abs(dy), std::abs(dz)}) != shell) continue;
                        CellKey key{ck.x+dx, ck.y+dy, ck.z+dz};
                        auto it = buckets_.find(key);
                        if (it == buckets_.end()) continue;
                        for (std::size_t idx : it->second) {
                            double d2 = squared_distance(query.pos, (*pts_)[idx].pos);
                            if (d2 < best2) { best2 = d2; best_idx = idx; }
                        }
                    }
        }
        return {best_idx, std::sqrt(std::max(best2, 0.0))};
    }

private:
    CellKey cell_key(const std::array<double, 3>& p) const {
        return {static_cast<int>(std::floor(p[0]/cell_)),
                static_cast<int>(std::floor(p[1]/cell_)),
                static_cast<int>(std::floor(p[2]/cell_))};
    }
    const std::vector<SurfacePoint>* pts_;
    double cell_;
    std::unordered_map<CellKey, std::vector<std::size_t>, CellKeyHash> buckets_;
};

// ===== CONNOLLY SURFACE GENERATOR =====

static bool occluded(const std::array<double, 3>& pt,
                     const std::vector<Atom>& atoms, const std::vector<int>& iface,
                     double probe_r, int self_idx = -1) {
    for (int idx : iface) {
        if (idx == self_idx) continue;
        double R = atoms[idx].radius + probe_r;
        if (squared_distance_atom(atoms[idx], pt) < R * R) return true;
    }
    return false;
}

// convex (contact) patches
static void convex(const std::vector<Atom>& atoms, const std::vector<int>& iface,
                   double probe_r, int dot_density, int mol_id,
                   std::vector<SurfacePoint>& surf) {
    for (int idx : iface) {
        const auto& a = atoms[idx];
        double R = a.radius + probe_r;
        double area = 4.0 * M_PI * R * R;
        int n = std::max(16, static_cast<int>(std::round(area * dot_density)));
        auto dirs = fibonacci_directions(n);
        for (const auto& d : dirs) {
            std::array<double, 3> pt{a.x + R*d[0], a.y + R*d[1], a.z + R*d[2]};
            if (!occluded(pt, atoms, iface, probe_r, idx))
                surf.push_back({pt, d, mol_id});
        }
    }
}

// toroidal patches
static void toroidal(const std::vector<Atom>& atoms, const std::vector<int>& iface,
                     const std::vector<std::vector<int>>& nbrs,
                     double probe_r, int dot_density, int mol_id,
                     std::vector<SurfacePoint>& surf) {
    int n_along = std::max(16, dot_density * 2);
    int n_around = std::max(16, dot_density * 2);
    for (std::size_t ia = 0; ia < iface.size(); ++ia) {
        int i = iface[ia];
        double Ri = atoms[i].radius + probe_r;
        for (int jb : nbrs[ia]) {
            if (static_cast<int>(ia) >= jb) continue;
            int j = iface[jb];
            double Rj = atoms[j].radius + probe_r;
            double dx = atoms[j].x - atoms[i].x;
            double dy = atoms[j].y - atoms[i].y;
            double dz = atoms[j].z - atoms[i].z;
            double d = std::sqrt(dx*dx + dy*dy + dz*dz);
            if (d >= Ri + Rj || d <= std::abs(Ri - Rj) + 1e-10) continue;
            double a_val = (Ri*Ri - Rj*Rj + d*d) / (2.0 * d);
            double h2 = Ri*Ri - a_val*a_val;
            if (h2 <= 0.0) continue;
            double h = std::sqrt(h2);
            std::array<double, 3> u{dx/d, dy/d, dz/d};
            std::array<double, 3> v = std::abs(u[0]) < 0.9 ?
                std::array<double, 3>{1,0,0} : std::array<double, 3>{0,1,0};
            std::array<double, 3> pv = normalize(cross(u, v));
            std::array<double, 3> qv = cross(u, pv);
            std::array<double, 3> C{atoms[i].x + a_val*u[0],
                                    atoms[i].y + a_val*u[1],
                                    atoms[i].z + a_val*u[2]};
            for (int iax = 0; iax < n_along; ++iax) {
                double alpha = 2.0 * M_PI * (iax + 0.5) / n_along;
                double ca = std::cos(alpha), sa = std::sin(alpha);
                for (int ic = 0; ic < n_around; ++ic) {
                    double phi = 2.0 * M_PI * (ic + 0.5) / n_around;
                    double cp = std::cos(phi), sp = std::sin(phi);
                    double rx = h*sa*(cp*pv[0] + sp*qv[0]);
                    double ry = h*sa*(cp*pv[1] + sp*qv[1]);
                    double rz = h*sa*(cp*pv[2] + sp*qv[2]);
                    std::array<double, 3> pt{C[0] + h*ca*u[0] + rx,
                                             C[1] + h*ca*u[1] + ry,
                                             C[2] + h*ca*u[2] + rz};
                    if (!occluded(pt, atoms, iface, probe_r)) {
                        std::array<double, 3> nrm{pt[0]-C[0] - h*ca*u[0],
                                                  pt[1]-C[1] - h*ca*u[1],
                                                  pt[2]-C[2] - h*ca*u[2]};
                        surf.push_back({pt, normalize(nrm), mol_id});
                    }
                }
            }
        }
    }
}

// concave (re-entrant) patches
static void concave(const std::vector<Atom>& atoms, const std::vector<int>& iface,
                    const std::vector<std::vector<int>>& nbrs,
                    double probe_r, int dot_density, int mol_id,
                    std::vector<SurfacePoint>& surf) {
    (void)dot_density;
    for (std::size_t ia = 0; ia < iface.size(); ++ia) {
        int i = iface[ia];
        double Ri = atoms[i].radius + probe_r;
        for (std::size_t jj = 0; jj < nbrs[ia].size(); ++jj) {
            int jb = nbrs[ia][jj];
            if (jb <= static_cast<int>(ia)) continue;
            int j = iface[jb];
            double Rj = atoms[j].radius + probe_r;
            double dij = std::sqrt(squared_distance_atom(atoms[i], {atoms[j].x, atoms[j].y, atoms[j].z}));
            if (dij >= Ri + Rj || dij <= std::abs(Ri - Rj) + 1e-10) continue;
            for (std::size_t kk = jj+1; kk < nbrs[ia].size(); ++kk) {
                int kc = nbrs[ia][kk];
                if (kc <= jb) continue;
                int k = iface[kc];
                double Rk = atoms[k].radius + probe_r;
                double dik = std::sqrt(squared_distance_atom(atoms[i], {atoms[k].x, atoms[k].y, atoms[k].z}));
                if (dik >= Ri + Rk || dik <= std::abs(Ri - Rk) + 1e-10) continue;
                double djk = std::sqrt(squared_distance_atom(atoms[j], {atoms[k].x, atoms[k].y, atoms[k].z}));
                if (djk >= Rj + Rk || djk <= std::abs(Rj - Rk) + 1e-10) continue;
                std::array<double, 3> Pi{atoms[i].x, atoms[i].y, atoms[i].z};
                std::array<double, 3> Pj{atoms[j].x, atoms[j].y, atoms[j].z};
                std::array<double, 3> Pk{atoms[k].x, atoms[k].y, atoms[k].z};
                std::array<double, 3> ex = normalize({Pj[0]-Pi[0], Pj[1]-Pi[1], Pj[2]-Pi[2]});
                std::array<double, 3> pik{Pk[0]-Pi[0], Pk[1]-Pi[1], Pk[2]-Pi[2]};
                double i_v = ex[0]*pik[0] + ex[1]*pik[1] + ex[2]*pik[2];
                std::array<double, 3> ey{pik[0] - i_v*ex[0], pik[1] - i_v*ex[1], pik[2] - i_v*ex[2]};
                double ey_len = std::sqrt(ey[0]*ey[0] + ey[1]*ey[1] + ey[2]*ey[2]);
                if (ey_len < 1e-10) continue;
                ey[0]/=ey_len; ey[1]/=ey_len; ey[2]/=ey_len;
                std::array<double, 3> ez = cross(ex, ey);
                double d2 = dij*dij;
                double dk2 = dik*dik;
                double x = (Ri*Ri - Rj*Rj + d2) / (2.0 * dij);
                double y = (Ri*Ri - Rk*Rk + dk2 - 2.0*i_v*x) / (2.0 * ey_len);
                double z2 = Ri*Ri - x*x - y*y;
                if (z2 < -1e-10) continue;
                double z = z2 < 0.0 ? 0.0 : std::sqrt(z2);
                for (int sign : {-1, 1}) {
                    std::array<double, 3> probe{Pi[0] + x*ex[0] + y*ey[0] + sign*z*ez[0],
                                                Pi[1] + x*ex[1] + y*ey[1] + sign*z*ez[1],
                                                Pi[2] + x*ex[2] + y*ey[2] + sign*z*ez[2]};
                    if (occluded(probe, atoms, iface, probe_r)) continue;
                    std::array<double, 3> cent{(Pi[0]+Pj[0]+Pk[0])/3.0,
                                               (Pi[1]+Pj[1]+Pk[1])/3.0,
                                               (Pi[2]+Pj[2]+Pk[2])/3.0};
                    // outward normal: from probe center toward solvent (away from protein interior)
                    std::array<double, 3> nrm = normalize({probe[0]-cent[0], probe[1]-cent[1], probe[2]-cent[2]});
                    surf.push_back({{probe[0] - probe_r*nrm[0],
                                    probe[1] - probe_r*nrm[1],
                                    probe[2] - probe_r*nrm[2]}, nrm, mol_id});
                }
            }
        }
    }
}

// ------ neighbour graph for interface atoms ------

static std::vector<std::vector<int>> iface_nbrs(const std::vector<Atom>& atoms,
                                                 const std::vector<int>& iface, double probe_r) {
    std::vector<std::vector<int>> nbrs(iface.size());
    for (std::size_t a = 0; a < iface.size(); ++a) {
        double Ri = atoms[iface[a]].radius + probe_r;
        for (std::size_t b = a+1; b < iface.size(); ++b) {
            double Rj = atoms[iface[b]].radius + probe_r;
            double cutoff = Ri + Rj + 2.0*probe_r + 1e-6;
            if (squared_distance_atom(atoms[iface[a]], {atoms[iface[b]].x, atoms[iface[b]].y, atoms[iface[b]].z}) <= cutoff*cutoff) {
                nbrs[a].push_back(static_cast<int>(b));
                nbrs[b].push_back(static_cast<int>(a));
            }
        }
    }
    return nbrs;
}

// ------ interface atom selection ------

static std::vector<int> select_iface(const std::vector<Atom>& atoms, int mol_id,
                                      double probe_r, double iface_dist) {
    std::vector<int> sel;
    for (std::size_t i = 0; i < atoms.size(); ++i) {
        if (atoms[i].molecule != mol_id) continue;
        for (std::size_t j = 0; j < atoms.size(); ++j) {
            if (atoms[j].molecule == mol_id) continue;
            double Ri = atoms[i].radius + probe_r;
            double Rj = atoms[j].radius + probe_r;
            double cutoff = Ri + Rj + iface_dist;
            if (squared_distance_atom(atoms[i], {atoms[j].x, atoms[j].y, atoms[j].z}) <= cutoff*cutoff) {
                sel.push_back(static_cast<int>(i));
                break;
            }
        }
    }
    return sel;
}

// ------ top-level Connolly builder ------

static std::vector<SurfacePoint> build_connolly(const std::vector<Atom>& atoms, int mol_id,
                                                 double probe_r, int dot_density, double iface_dist) {
    auto iface = select_iface(atoms, mol_id, probe_r, iface_dist);
    if (iface.empty()) return {};
    auto nbrs = iface_nbrs(atoms, iface, probe_r);
    std::vector<SurfacePoint> surf;
    convex(atoms, iface, probe_r, dot_density, mol_id, surf);
    toroidal(atoms, iface, nbrs, probe_r, dot_density, mol_id, surf);
    concave(atoms, iface, nbrs, probe_r, dot_density, mol_id, surf);
    return surf;
}

// ===== SCORING =====

double compute_sc_score(const std::vector<SurfacePoint>& m1,
                        const std::vector<SurfacePoint>& m2,
                        const std::vector<Atom>& atoms,
                        double probe_radius, double weight, double trim,
                        SurfaceStats& stats) {
    stats.n_surface_m1 = m1.size();
    stats.n_surface_m2 = m2.size();

    auto classify = [&](const std::vector<SurfacePoint>& src, int other_mol,
                        std::size_t& buried_count, std::size_t& trimmed_count) {
        double trim_sq = trim * trim;
        std::vector<const SurfacePoint*> raw_buried, accessible;
        for (const auto& pt : src) {
            bool buried = false;
            for (const auto& a : atoms) {
                if (a.molecule != other_mol) continue;
                double cutoff = a.radius + probe_radius + trim;
                if (squared_distance_atom(a, pt.pos) < cutoff * cutoff) { buried = true; break; }
            }
            if (buried) raw_buried.push_back(&pt);
            else accessible.push_back(&pt);
        }
        buried_count = raw_buried.size();
        std::vector<const SurfacePoint*> trimmed;
        // CCP4 peripheral-band trimming: REMOVE buried points within TRIM of any
        // accessible point on the SAME molecule (edge artifacts), KEEP the rest.
        if (!accessible.empty()) {
            for (const auto* bp : raw_buried) {
                bool near_accessible = false;
                for (const auto* ap : accessible) {
                    if (squared_distance(bp->pos, ap->pos) < trim_sq) {
                        near_accessible = true;
                        break;
                    }
                }
                if (!near_accessible)
                    trimmed.push_back(bp);
            }
        } else {
            trimmed = raw_buried;
        }
        trimmed_count = trimmed.size();
        return trimmed;
    };

    auto t1 = classify(m1, 2, stats.n_buried_m1, stats.n_trimmed_m1);
    auto t2 = classify(m2, 1, stats.n_buried_m2, stats.n_trimmed_m2);
    if (t1.empty() || t2.empty()) return 0.0;

    auto nscore = [&](const std::vector<const SurfacePoint*>& src, const std::vector<SurfacePoint>& tgt) {
        if (src.empty() || tgt.empty()) return 0.0;
        SurfaceGridIndex idx(tgt, 2.5);
        std::vector<double> vals; vals.reserve(src.size());
        for (const auto* sp : src) {
            auto [bi, bd] = idx.nearest(*sp, 10.0);
            const auto& pb = tgt[bi];
            // CCP4 scoring: outward normals -> negative dot for complementary surfaces.
            // Negate: S = -(n1 dot n2) * exp(-w * d^2)
            double d = sp->normal[0]*pb.normal[0] + sp->normal[1]*pb.normal[1] + sp->normal[2]*pb.normal[2];
            vals.push_back((-d) * std::exp(-weight * bd * bd));
        }
        std::nth_element(vals.begin(), vals.begin() + vals.size()/2, vals.end());
        return vals[vals.size()/2];
    };

        std::vector<SurfacePoint> trimmed_tgt_2, trimmed_tgt_1;
    for (const auto* p : t2) trimmed_tgt_2.push_back(*p);
    for (const auto* p : t1) trimmed_tgt_1.push_back(*p);
    return 0.5 * (nscore(t1, trimmed_tgt_2) + nscore(t2, trimmed_tgt_1));
}

// ===== FAITHFUL PORT OF SCASA connolly.mds (CCP4 sc.f mds) =====
// Mirrors src/int_iscore/utils/connolly.py line-for-line so that surface
// parity can be validated before any speed claims are made.

using V3 = std::array<double, 3>;

inline V3 vadd(const V3& a, const V3& b) { return {a[0]+b[0], a[1]+b[1], a[2]+b[2]}; }
inline V3 vsub(const V3& a, const V3& b) { return {a[0]-b[0], a[1]-b[1], a[2]-b[2]}; }
inline V3 vmul(const V3& a, double s) { return {a[0]*s, a[1]*s, a[2]*s}; }
inline double vdot(const V3& a, const V3& b) { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }
inline V3 vcross(const V3& a, const V3& b) {
    return {a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]};
}
inline double vdis2(const V3& a, const V3& b) {
    return sqr(a[0]-b[0]) + sqr(a[1]-b[1]) + sqr(a[2]-b[2]);
}
inline double vdis(const V3& a, const V3& b) { return std::sqrt(vdis2(a, b)); }
inline bool vnorm(const V3& a, V3& out) {
    double n = std::sqrt(vdot(a, a));
    if (n <= 1e-15) return false;
    out = {a[0]/n, a[1]/n, a[2]/n};
    return true;
}
inline V3 atom_pos(const Atom& a) { return {a.x, a.y, a.z}; }

inline void mds_subdiv(const V3& cen, double rad, const V3& x, const V3& y,
                       double angle, double density, std::vector<V3>& out) {
    if (density <= 0.0 || rad <= 0.0 || angle <= 0.0) return;
    const double delta = 1.0 / (std::sqrt(density) * rad);
    double a = -delta / 2.0;
    while (true) {
        a += delta;
        if (a > angle) break;
        out.push_back(vadd(vadd(cen, vmul(x, rad * std::cos(a))),
                           vmul(y, rad * std::sin(a))));
    }
}

inline void mds_subarc(const V3& cen, double rad, const V3& axis, double density,
                       const V3& x, const V3& v, std::vector<V3>& out) {
    const V3 y = vcross(axis, x);
    double angle = std::atan2(vdot(v, y), vdot(v, x));
    if (angle < 0.0) angle += 2.0 * M_PI;
    mds_subdiv(cen, rad, x, y, angle, density, out);
}

inline void mds_subcir(const V3& cen, double rad, const V3& axis, double density,
                       std::vector<V3>& out) {
    V3 v1{sqr(axis[1]) + sqr(axis[2]),
          sqr(axis[0]) + sqr(axis[2]),
          sqr(axis[0]) + sqr(axis[1])};
    double n = std::sqrt(vdot(v1, v1));
    if (n > 0.0) v1 = vmul(v1, 1.0 / n);
    if (std::abs(vdot(v1, axis)) > 0.99) v1 = {1.0, 0.0, 0.0};
    V3 v2, x;
    if (!vnorm(vcross(axis, v1), v2)) return;
    if (!vnorm(vcross(axis, v2), x)) return;
    const V3 y = vcross(axis, x);
    mds_subdiv(cen, rad, x, y, 2.0 * M_PI, density, out);
}

struct BuriedSet {
    std::vector<V3> coords;
    std::vector<double> radii;
};

struct ProbeDot {
    V3 p;
    V3 u;
    double h;
    int i1, i2, i3;
};

inline bool mds_check_buried(const V3& pcen, int atom_idx,
                             const std::vector<BuriedSet>& bur, double rp) {
    const auto& b = bur[atom_idx];
    for (std::size_t k = 0; k < b.coords.size(); ++k) {
        if (vdis2(pcen, b.coords[k]) <= sqr(b.radii[k] + rp)) return true;
    }
    return false;
}

static void connolly_mds_impl(double rp, const std::vector<Atom>& atoms, double density,
                              std::vector<V3>& out_dots, std::vector<V3>& out_normals,
                              std::vector<int>& out_flags, std::vector<int>& out_mol) {
    const int natom = static_cast<int>(atoms.size());
    std::vector<BuriedSet> bur(natom);
    std::vector<char> access(natom, 0);
    std::vector<ProbeDot> probes;

    // ---- first loop: neighbours, probes, toroidal surface ----
    for (int i1 = 0; i1 < natom; ++i1) {
        const V3 ai = atom_pos(atoms[i1]);
        const double ri = atoms[i1].radius;
        const double eri = ri + rp;
        const int m1 = atoms[i1].molecule;

        std::vector<int> same_nbrs;
        for (int i2 = 0; i2 < natom; ++i2) {
            if (i1 == i2) continue;
            const double d2 = vdis2(ai, atom_pos(atoms[i2]));
            const double bridge = ri + atoms[i2].radius + 2.0 * rp;
            if (atoms[i2].molecule == m1) {
                if (d2 < bridge * bridge) same_nbrs.push_back(i2);
            } else if (d2 < bridge * bridge) {
                bur[i1].coords.push_back(atom_pos(atoms[i2]));
                bur[i1].radii.push_back(atoms[i2].radius);
            }
        }
        std::sort(same_nbrs.begin(), same_nbrs.end(), [&](int a, int b) {
            return vdis2(ai, atom_pos(atoms[a])) < vdis2(ai, atom_pos(atoms[b]));
        });
        const int nnbr = static_cast<int>(same_nbrs.size());
        if (nnbr == 0) access[i1] = 1;

        for (int i2 : same_nbrs) {
            if (i2 <= i1) continue;
            const V3 aj = atom_pos(atoms[i2]);
            const double rj = atoms[i2].radius;
            const double erj = rj + rp;
            const double dij = vdis(ai, aj);
            const V3 uij = vmul(vsub(aj, ai), 1.0 / dij);
            const double asymm = (eri*eri - erj*erj) / dij;
            const bool between = std::abs(asymm) < dij;
            const V3 tij = vadd(vmul(vadd(ai, aj), 0.5), vmul(uij, 0.5 * asymm));
            const double far = sqr(eri + erj) - dij*dij;
            if (far <= 0.0) continue;
            const double contain = dij*dij - sqr(ri - rj);
            if (contain <= 0.0) continue;
            const double rij = 0.5 * std::sqrt(far) * std::sqrt(contain) / dij;

            if (nnbr <= 1) {
                access[i1] = access[i2] = 1;
            } else {
                for (int i3 : same_nbrs) {
                    if (i3 <= i2) continue;
                    const V3 ak = atom_pos(atoms[i3]);
                    const double rk = atoms[i3].radius;
                    const double erk = rk + rp;
                    if (vdis(aj, ak) >= erj + erk) continue;
                    const double dik = vdis(ai, ak);
                    if (dik >= eri + erk) continue;
                    const V3 uik = vmul(vsub(ak, ai), 1.0 / dik);
                    double dt = std::max(-1.0, std::min(1.0, vdot(uij, uik)));
                    const double wijk = std::acos(dt);
                    if (wijk <= 0.0) continue;
                    const double swijk = std::sin(wijk);
                    if (swijk <= 0.0) continue;
                    const V3 uijk = vmul(vcross(uij, uik), 1.0 / swijk);
                    const V3 utb = vcross(uijk, uij);
                    const double asymm_ik = (eri*eri - erk*erk) / dik;
                    const V3 tik = vadd(vmul(vadd(ai, ak), 0.5), vmul(uik, 0.5 * asymm_ik));
                    const double dt_p = vdot(uik, vsub(tik, tij));
                    const V3 bijk = vadd(tij, vmul(utb, dt_p / swijk));
                    const double h2 = eri*eri - vdis2(bijk, ai);
                    if (h2 <= 0.0) {
                        const double dt2 = vdis2(tij, ak);
                        if (dt2 < erk*erk - rij*rij) break;
                        continue;
                    }
                    const double hijk = std::sqrt(h2);
                    for (int sign : {1, -1}) {
                        const V3 pijk = vadd(bijk, vmul(uijk, sign * hijk));
                        bool hit = false;
                        for (int i4 : same_nbrs) {
                            if (i4 == i2 || i4 == i3) continue;
                            if (vdis2(pijk, atom_pos(atoms[i4])) <= sqr(atoms[i4].radius + rp)) {
                                hit = true; break;
                            }
                        }
                        if (hit) continue;
                        const V3 u = vmul(uijk, static_cast<double>(sign));
                        if (sign > 0) probes.push_back({pijk, u, hijk, i1, i2, i3});
                        else probes.push_back({pijk, u, hijk, i2, i1, i3});
                        access[i1] = access[i2] = access[i3] = 1;
                    }
                }
            }

            // toroidal surface
            const double rci = rij * ri / eri;
            const double rcj = rij * rj / erj;
            const double rb = std::max(0.0, rij - rp);
            const double edens = sqr((rci + 2.0*rb + rcj) / (4.0 * rij)) * density;
            std::vector<V3> circ;
            mds_subcir(tij, rij, uij, edens, circ);
            for (const V3& pij : circ) {
                bool hit = false;
                for (int i4 : same_nbrs) {
                    if (i4 == i2) continue;
                    if (vdis2(pij, atom_pos(atoms[i4])) <= sqr(atoms[i4].radius + rp)) {
                        hit = true; break;
                    }
                }
                if (hit) continue;
                access[i1] = access[i2] = 1;
                const V3 pi_v = vmul(vsub(ai, pij), 1.0 / eri);
                const V3 pj_v = vmul(vsub(aj, pij), 1.0 / erj);
                V3 axis;
                if (!vnorm(vcross(pi_v, pj_v), axis)) continue;
                const double dtq = rp*rp - rij*rij;
                const bool pcusp = dtq > 0.0 && between;
                V3 pqi, pqj;
                if (pcusp) {
                    const double s = std::sqrt(dtq);
                    if (!vnorm(vsub(vsub(tij, vmul(uij, s)), pij), pqi)) continue;
                    if (!vnorm(vadd(vsub(vadd(tij, vmul(uij, s)), pij), V3{0,0,0}), pqj)) continue;
                } else {
                    V3 sum;
                    if (!vnorm(vadd(pi_v, pj_v), sum)) continue;
                    pqi = sum;
                    pqj = sum;
                }
                const struct { V3 start, end; int atom_i; } arcs[2] = {
                    {pi_v, pqi, i1}, {pqj, pj_v, i2}
                };
                for (const auto& arc_spec : arcs) {
                    double dt_ = std::max(-1.0, std::min(1.0, vdot(arc_spec.start, arc_spec.end)));
                    if (std::abs(dt_) >= 1.0) continue;
                    std::vector<V3> arc;
                    mds_subarc(pij, rp, axis, density, arc_spec.start, arc_spec.end, arc);
                    for (const V3& pt : arc) {
                        const V3 nml = vmul(vsub(pij, pt), 1.0 / rp);
                        const bool buried = mds_check_buried(pij, arc_spec.atom_i, bur, rp);
                        out_dots.push_back(pt);
                        out_normals.push_back(nml);
                        out_flags.push_back(buried ? 1 : 0);
                        out_mol.push_back(m1);
                    }
                }
            }
        }
    }

    // ---- concave (re-entrant) surface ----
    std::vector<int> low_idx;
    std::vector<V3> low_coords;
    for (int k = 0; k < static_cast<int>(probes.size()); ++k) {
        if (probes[k].h < rp) { low_idx.push_back(k); low_coords.push_back(probes[k].p); }
    }

    for (int iprb = 0; iprb < static_cast<int>(probes.size()); ++iprb) {
        const ProbeDot& pr = probes[iprb];
        const int i1 = pr.i1, i2 = pr.i2, i3 = pr.i3;
        const int m1 = atoms[i1].molecule;
        std::vector<V3> near_low;
        if (pr.h < rp) {
            for (std::size_t k = 0; k < low_idx.size(); ++k) {
                if (low_idx[k] == iprb) continue;
                if (vdis2(pr.p, low_coords[k]) < 4.0 * rp * rp) near_low.push_back(low_coords[k]);
            }
        }
        V3 vp[3], cv[3];
        if (!vnorm(vsub(atom_pos(atoms[i1]), pr.p), vp[0])) continue;
        if (!vnorm(vsub(atom_pos(atoms[i2]), pr.p), vp[1])) continue;
        if (!vnorm(vsub(atom_pos(atoms[i3]), pr.p), vp[2])) continue;
        if (!vnorm(vcross(vp[0], vp[1]), cv[0])) continue;
        if (!vnorm(vcross(vp[1], vp[2]), cv[1])) continue;
        if (!vnorm(vcross(vp[2], vp[0]), cv[2])) continue;
        double dm = -1.0;
        int mm = 0;
        for (int m_idx = 0; m_idx < 3; ++m_idx) {
            const double dt = vdot(pr.u, vp[m_idx]);
            if (dt > dm) { dm = dt; mm = m_idx; }
        }
        const V3 south = vmul(pr.u, -1.0);
        V3 axis;
        if (!vnorm(vcross(vp[mm], south), axis)) continue;
        std::vector<V3> lats;
        mds_subarc({0,0,0}, rp, axis, density, vp[mm], south, lats);
        for (const V3& lat : lats) {
            const double dt = vdot(lat, south);
            const V3 cen = vmul(south, dt);
            const double rad2 = rp*rp - dt*dt;
            if (rad2 <= 0.0) continue;
            std::vector<V3> cpts;
            mds_subcir(cen, std::sqrt(rad2), south, density, cpts);
            for (const V3& raw : cpts) {
                bool outside = false;
                for (int c = 0; c < 3; ++c) {
                    if (vdot(raw, cv[c]) >= 0.0) { outside = true; break; }
                }
                if (outside) continue;
                const V3 pt = vadd(pr.p, raw);
                bool blocked = false;
                for (const V3& c : near_low) {
                    if (vdis2(pt, c) < rp*rp) { blocked = true; break; }
                }
                if (blocked) continue;
                int mc = 0;
                double dmin = 2.0 * rp;
                const int ids[3] = {i1, i2, i3};
                for (int m_idx = 0; m_idx < 3; ++m_idx) {
                    const int i = ids[m_idx];
                    const double d = vdis(pt, atom_pos(atoms[i])) - atoms[i].radius;
                    if (d < dmin) { dmin = d; mc = i; }
                }
                const V3 nml = vmul(vsub(pr.p, pt), 1.0 / rp);
                const bool buried = mds_check_buried(pr.p, mc, bur, rp);
                out_dots.push_back(pt);
                out_normals.push_back(nml);
                out_flags.push_back(buried ? 1 : 0);
                out_mol.push_back(m1);
            }
        }
    }

    // ---- convex (contact) surface ----
    for (int i1 = 0; i1 < natom; ++i1) {
        if (!access[i1]) continue;
        const V3 ai = atom_pos(atoms[i1]);
        const double ri = atoms[i1].radius;
        const double eri = ri + rp;
        const int m1 = atoms[i1].molecule;

        std::vector<int> same_nbrs;
        for (int j = 0; j < natom; ++j) {
            if (j == i1 || atoms[j].molecule != m1) continue;
            if (vdis2(ai, atom_pos(atoms[j])) < sqr(ri + atoms[j].radius + 2.0*rp))
                same_nbrs.push_back(j);
        }
        std::sort(same_nbrs.begin(), same_nbrs.end(), [&](int a, int b) {
            return vdis2(ai, atom_pos(atoms[a])) < vdis2(ai, atom_pos(atoms[b]));
        });

        V3 north, south, eqvec;
        if (same_nbrs.empty()) {
            north = {0, 0, 1}; south = {0, 0, -1}; eqvec = {1, 0, 0};
        } else {
            if (!vnorm(vsub(ai, atom_pos(atoms[same_nbrs[0]])), north)) continue;
            V3 v1{sqr(north[1]) + sqr(north[2]),
                  sqr(north[0]) + sqr(north[2]),
                  sqr(north[0]) + sqr(north[1])};
            double n_ = std::sqrt(vdot(v1, v1));
            if (n_ > 0.0) v1 = vmul(v1, 1.0 / n_);
            if (std::abs(vdot(v1, north)) > 0.99) v1 = {1, 0, 0};
            if (!vnorm(vcross(north, v1), eqvec)) continue;
            const V3 vql = vcross(eqvec, north);
            const V3 aj = atom_pos(atoms[same_nbrs[0]]);
            const double rj = atoms[same_nbrs[0]].radius;
            const double erj = rj + rp;
            const double dij = vdis(ai, aj);
            const V3 uij = vmul(vsub(aj, ai), 1.0 / dij);
            const double asymm = (eri*eri - erj*erj) / dij;
            const V3 tij = vadd(vmul(vadd(ai, aj), 0.5), vmul(uij, 0.5*asymm));
            const double far = sqr(eri + erj) - dij*dij;
            if (far <= 0.0) continue;
            const double cont = dij*dij - sqr(ri - rj);
            if (cont <= 0.0) continue;
            const double rij = 0.5 * std::sqrt(far) * std::sqrt(cont) / dij;
            if (!vnorm(vsub(vadd(tij, vmul(vql, rij)), ai), south)) continue;
        }

        std::vector<V3> lats;
        mds_subarc({0,0,0}, ri, eqvec, density, north, south, lats);
        for (const V3& lat : lats) {
            const double dt = vdot(lat, north);
            const V3 cen = vadd(ai, vmul(north, dt));
            const double rad2 = ri*ri - dt*dt;
            if (rad2 <= 0.0) continue;
            std::vector<V3> cpts;
            mds_subcir(cen, std::sqrt(rad2), north, density, cpts);
            for (const V3& raw : cpts) {
                const V3 pcen = vadd(ai, vmul(vsub(raw, ai), eri / ri));
                bool hit = false;
                for (std::size_t k = 1; k < same_nbrs.size(); ++k) {
                    const Atom& a4 = atoms[same_nbrs[k]];
                    if (vdis2(pcen, atom_pos(a4)) <= sqr(a4.radius + rp)) { hit = true; break; }
                }
                if (hit) continue;
                V3 nml;
                if (!vnorm(vsub(raw, ai), nml)) continue;
                const bool buried = mds_check_buried(pcen, i1, bur, rp);
                out_dots.push_back(raw);
                out_normals.push_back(nml);
                out_flags.push_back(buried ? 1 : 0);
                out_mol.push_back(m1);
            }
        }
    }
}

// ----- exact nearest-neighbour KD-tree + SC trim/score (Python parity) -----

struct KDNode {
    int lo = 0, hi = 0;      // range into KDTree::idx
    int left = -1, right = -1;
    int axis = 0;
    double split = 0.0;
};

struct KDTree {
    const std::vector<V3>* pts = nullptr;
    std::vector<int> idx;
    std::vector<KDNode> nodes;
    static constexpr int LEAF = 12;

    KDTree(const std::vector<V3>& p, const std::vector<int>& subset) : pts(&p), idx(subset) {
        if (!idx.empty()) {
            nodes.reserve(idx.size() / 4 + 8);
            build(0, static_cast<int>(idx.size()));
        }
    }

    int build(int lo, int hi) {
        const int ni = static_cast<int>(nodes.size());
        nodes.push_back(KDNode{lo, hi, -1, -1, 0, 0.0});
        if (hi - lo <= LEAF) return ni;

        double mn[3] = {1e300, 1e300, 1e300};
        double mx[3] = {-1e300, -1e300, -1e300};
        for (int k = lo; k < hi; ++k) {
            const V3& p = (*pts)[idx[k]];
            for (int a = 0; a < 3; ++a) {
                mn[a] = std::min(mn[a], p[a]);
                mx[a] = std::max(mx[a], p[a]);
            }
        }
        int axis = 0;
        for (int a = 1; a < 3; ++a) if (mx[a] - mn[a] > mx[axis] - mn[axis]) axis = a;

        const int mid = (lo + hi) / 2;
        std::nth_element(idx.begin() + lo, idx.begin() + mid, idx.begin() + hi,
                         [&](int a, int b) { return (*pts)[a][axis] < (*pts)[b][axis]; });
        const double split = (*pts)[idx[mid]][axis];

        const int left = build(lo, mid);
        const int right = build(mid, hi);
        nodes[ni].left = left;
        nodes[ni].right = right;
        nodes[ni].axis = axis;
        nodes[ni].split = split;
        return ni;
    }

    void nearest(int node, const V3& q, double& best2, int& best_i) const {
        const KDNode& nd = nodes[node];
        if (nd.left < 0) {
            for (int k = nd.lo; k < nd.hi; ++k) {
                const int i = idx[k];
                const double d2 = vdis2(q, (*pts)[i]);
                if (d2 < best2) { best2 = d2; best_i = i; }
            }
            return;
        }
        const double diff = q[nd.axis] - nd.split;
        const bool go_left = diff < 0.0;
        const int near_node = go_left ? nd.left : nd.right;
        const int far_node = go_left ? nd.right : nd.left;
        nearest(near_node, q, best2, best_i);
        if (diff * diff < best2) nearest(far_node, q, best2, best_i);
    }

    std::pair<double, int> query(const V3& q) const {
        double best2 = 1e300;
        int best_i = -1;
        nearest(0, q, best2, best_i);
        return {best2, best_i};
    }
};

inline double median_inplace(std::vector<double>& values) {
    const std::size_t n = values.size();
    if (n == 0) return 0.0;
    const auto mid = values.begin() + n / 2;
    std::nth_element(values.begin(), mid, values.end());
    double m = *mid;
    if (n % 2 == 0) {
        const double lower = *std::max_element(values.begin(), mid);
        m = 0.5 * (m + lower);
    }
    return m;
}

struct ScoreStats {
    int n_buried1 = 0, n_buried2 = 0;
    int n_trimmed1 = 0, n_trimmed2 = 0;
};

static ScoreStats score_surface_impl(const std::vector<V3>& dots,
                                     const std::vector<V3>& normals,
                                     const std::vector<int>& flags,
                                     const std::vector<int>& mol,
                                     double weight, double trim, double& sc_out) {
    ScoreStats stats;
    std::vector<int> buried1, buried2;
    for (int i = 0; i < static_cast<int>(dots.size()); ++i) {
        if (flags[i] != 1) continue;
        (mol[i] == 1 ? buried1 : buried2).push_back(i);
    }
    stats.n_buried1 = static_cast<int>(buried1.size());
    stats.n_buried2 = static_cast<int>(buried2.size());
    sc_out = 0.0;
    if (buried1.size() < 5 || buried2.size() < 5) return stats;

    const double trim2 = trim * trim;
    std::vector<int> trimmed1, trimmed2;
    {
        KDTree tree2(dots, buried2);
        for (int i : buried1) if (tree2.query(dots[i]).first <= trim2) trimmed1.push_back(i);
    }
    {
        KDTree tree1(dots, buried1);
        for (int i : buried2) if (tree1.query(dots[i]).first <= trim2) trimmed2.push_back(i);
    }
    stats.n_trimmed1 = static_cast<int>(trimmed1.size());
    stats.n_trimmed2 = static_cast<int>(trimmed2.size());

    auto median_score = [&](const std::vector<int>& src, const std::vector<int>& tgt) {
        if (src.size() < 5 || tgt.size() < 5) return 0.0;
        KDTree tree(dots, tgt);
        std::vector<double> values;
        values.reserve(src.size());
        for (int i : src) {
            const auto hit = tree.query(dots[i]);
            const int j = hit.second;
            const double d = vdot(normals[i], normals[j]);
            values.push_back((-d) * std::exp(-weight * hit.first));
        }
        return median_inplace(values);
    };

    const double s_ab = median_score(trimmed1, trimmed2);
    const double s_ba = median_score(trimmed2, trimmed1);
    sc_out = 0.5 * (s_ab + s_ba);
    return stats;
}

}  // namespace

// ===== pybind11 =====

PYBIND11_MODULE(sc_backend, m) {
    m.doc() = "Exact Connolly mds + SC score port (legacy approximate backend kept for reference)";
    m.def("calculate_sc_backend",
        [](py::array_t<double, py::array::c_style | py::array::forcecast> coords,
           py::array_t<double, py::array::c_style | py::array::forcecast> radii,
           py::array_t<int32_t, py::array::c_style | py::array::forcecast> molecule_ids,
           double probe_radius = 1.7, double dot_density = 15.0,
           double weight = 0.5, double trim = 1.5, double interface_distance = 8.0) {
            auto atoms = load_atoms(coords, radii, molecule_ids);
            auto s1 = build_connolly(atoms, 1, probe_radius, static_cast<int>(dot_density), interface_distance);
            auto s2 = build_connolly(atoms, 2, probe_radius, static_cast<int>(dot_density), interface_distance);
            SurfaceStats stats;
            double sc = compute_sc_score(s1, s2, atoms, probe_radius, weight, trim, stats);
            py::dict out;
            out["n_surface_m1"] = py::int_(stats.n_surface_m1);
            out["n_surface_m2"] = py::int_(stats.n_surface_m2);
            out["n_buried_m1"] = py::int_(stats.n_buried_m1);
            out["n_buried_m2"] = py::int_(stats.n_buried_m2);
            out["n_trimmed_m1"] = py::int_(stats.n_trimmed_m1);
            out["n_trimmed_m2"] = py::int_(stats.n_trimmed_m2);
            return py::make_tuple(sc, out);
        },
        py::arg("coords"), py::arg("radii"), py::arg("mol_ids"),
        py::arg("probe_radius") = 1.7, py::arg("dot_density") = 15,
        py::arg("weight") = 0.5, py::arg("trim") = 1.5,
        py::arg("interface_distance") = 8.0);

    m.def("connolly_mds",
        [](py::array_t<double, py::array::c_style | py::array::forcecast> coords,
           py::array_t<double, py::array::c_style | py::array::forcecast> radii,
           py::array_t<int32_t, py::array::c_style | py::array::forcecast> molecule_ids,
           double probe_radius = 1.7, double dot_density = 15.0) {
            auto atoms = load_atoms(coords, radii, molecule_ids);
            std::vector<V3> dots, normals;
            std::vector<int> flags, mol;
            connolly_mds_impl(probe_radius, atoms, dot_density, dots, normals, flags, mol);

            const py::ssize_t m = static_cast<py::ssize_t>(dots.size());
            py::array_t<double> a_dots({m, py::ssize_t(3)});
            py::array_t<double> a_normals({m, py::ssize_t(3)});
            py::array_t<int32_t> a_flags(m);
            py::array_t<int32_t> a_mol(m);
            double* pd = a_dots.mutable_data();
            double* pn = a_normals.mutable_data();
            int32_t* pf = a_flags.mutable_data();
            int32_t* pm = a_mol.mutable_data();
            for (py::ssize_t i = 0; i < m; ++i) {
                pd[3*i] = dots[i][0]; pd[3*i+1] = dots[i][1]; pd[3*i+2] = dots[i][2];
                pn[3*i] = normals[i][0]; pn[3*i+1] = normals[i][1]; pn[3*i+2] = normals[i][2];
                pf[i] = flags[i];
                pm[i] = mol[i];
            }
            return py::make_tuple(a_dots, a_normals, a_flags, a_mol);
        },
        py::arg("coords"), py::arg("radii"), py::arg("mol_ids"),
        py::arg("probe_radius") = 1.7, py::arg("dot_density") = 15.0);

    m.def("score_surface",
        [](py::array_t<double, py::array::c_style | py::array::forcecast> dots,
           py::array_t<double, py::array::c_style | py::array::forcecast> normals,
           py::array_t<int32_t, py::array::c_style | py::array::forcecast> flags,
           py::array_t<int32_t, py::array::c_style | py::array::forcecast> mol,
           double weight = 0.5, double trim = 1.5) {
            const py::ssize_t m = dots.shape(0);
            const double* pd = dots.data();
            const double* pn = normals.data();
            const int32_t* pf = flags.data();
            const int32_t* pm = mol.data();
            std::vector<V3> vdots(m), vnormals(m);
            std::vector<int> vflags(m), vmol(m);
            for (py::ssize_t i = 0; i < m; ++i) {
                vdots[i] = {pd[3*i], pd[3*i+1], pd[3*i+2]};
                vnormals[i] = {pn[3*i], pn[3*i+1], pn[3*i+2]};
                vflags[i] = pf[i];
                vmol[i] = pm[i];
            }
            double sc = 0.0;
            const ScoreStats stats = score_surface_impl(vdots, vnormals, vflags, vmol,
                                                        weight, trim, sc);
            py::dict out;
            out["n_buried_m1"] = py::int_(stats.n_buried1);
            out["n_buried_m2"] = py::int_(stats.n_buried2);
            out["n_trimmed_m1"] = py::int_(stats.n_trimmed1);
            out["n_trimmed_m2"] = py::int_(stats.n_trimmed2);
            return py::make_tuple(sc, out);
        },
        py::arg("dots"), py::arg("normals"), py::arg("flags"), py::arg("mol"),
        py::arg("weight") = 0.5, py::arg("trim") = 1.5);
}
