// Fixed cell only. Reorganise the same grid operations; no new thresholds on
// orbitals.
#pragma once
#include "source_base/module_external/blas_connector.h"
#include <algorithm>
#include <omp.h>
#include <unordered_map>
namespace ModuleGint {
namespace packedrho {
struct Slab {
  const GintAtom *at;
  int w, first, last;
  std::vector<double> phi;
  const double *P(int p) const { return phi.data() + size_t(p - first) * w; }
};
struct Tile {
  std::shared_ptr<BigGrid> parent;
  std::vector<int> ids;
  std::vector<Slab> a;
  void prepare(const std::shared_ptr<BigGrid> &b) {
    if (parent == b)
      return;
    a.clear();
    parent = b;
    b->set_mgrids_local_idx(ids);
    std::vector<Vec3d> points;
    for (auto atom : b->get_atoms()) {
      b->set_atom_relative_coords(atom, points);
      int lo = 0, hi = points.size();
      while (lo < hi && points[lo].norm() > atom->get_rcut())
        ++lo;
      while (lo < hi && points[hi - 1].norm() > atom->get_rcut())
        --hi;
      if (lo == hi)
        continue;
      a.emplace_back();
      Slab &u = a.back();
      u.at = atom;
      u.first = lo;
      u.last = hi;
      u.w = atom->get_nw();
      const int m = u.w, length = (hi - lo) * m;
      u.phi.resize(length);
      atom->set_phi(
          std::vector<Vec3d>(points.begin() + lo, points.begin() + hi), m,
          u.phi.data());
    }
  }
};
inline std::vector<Tile> &tiles(size_t count) {
  static std::vector<Tile> cache;
  cache.resize(count);
  return cache;
}
inline void rho(const Tile &b, const HContainer<double> &dm, double *density) {
  std::vector<double> tmp;
  for (size_t j = 0; j < b.a.size(); ++j) {
    const auto &v = b.a[j];
    int m = v.w, n = v.last - v.first;
    const int jj = v.at->get_iat();
    const auto *diag = dm.find_matrix(jj, jj, 0, 0, 0);
    tmp.resize(m * n);
    BlasConnector::symm_cm('L', 'U', m, n, 1., diag->get_pointer(), m,
                           v.phi.data(), m, 0., tmp.data(), m);
    for (size_t i = 0; i < j; i++) {
      const auto &u = b.a[i];
      int l = std::max(u.first, v.first), h = std::min(u.last, v.last);
      if (l >= h)
        continue;
      const auto *d =
          dm.find_matrix(u.at->get_iat(), jj, u.at->get_R() - v.at->get_R());
      if (d)
        BlasConnector::gemm('N', 'N', h - l, m, u.w, 2., u.P(l), u.w,
                            d->get_pointer(), m, 1.,
                            tmp.data() + m * (l - v.first), m);
    }
    for (int t = 0; t < n; t++) {
      double a = 0;
#pragma omp simd reduction(+ : a)
      for (int w = 0; w < m; w++)
        a += v.phi[t * m + w] * tmp[t * m + w];
      density[b.ids[t + v.first]] += a;
    }
  }
}
using Accum =
    std::unordered_map<hamilt::BaseMatrix<double> *, std::vector<double>>;
inline void potential(const Tile &tile, HContainer<double> &hr,
                      const double *vr, double dv, Accum &partial) {
  std::vector<double> pbuf;
  for (const Slab &v : tile.a) {
    int m = v.w, n = v.last - v.first;
    pbuf.resize(m * n);
    for (int t = 0; t < n; t++) {
      double g = vr[tile.ids[t + v.first]] * dv;
#pragma omp simd
      for (int i = 0; i < m; i++)
        pbuf[t * m + i] = v.phi[t * m + i] * g;
    }
    for (const Slab &u : tile.a) {
      if (u.at->get_iat() > v.at->get_iat())
        continue;
      const int lo = std::max(u.first, v.first), hi = std::min(u.last, v.last);
      if (hi <= lo)
        continue;
      auto *h = hr.find_matrix(u.at->get_iat(), v.at->get_iat(),
                               u.at->get_R() - v.at->get_R());
      if (!h)
        continue;
      auto &acc = partial[h];
      if (acc.empty())
        acc.resize(u.w * m, 0.);
      BlasConnector::gemm('T', 'N', u.w, m, hi - lo, 1., u.P(lo), u.w,
                          pbuf.data() + (lo - v.first) * m, m, 1., acc.data(),
                          m);
    }
  }
}
template <typename T>
inline bool try_rho(const std::vector<std::shared_ptr<BigGrid>> &grids,
                    const HContainer<T> &dm, double *density) {
  return false;
}
inline bool try_rho(const std::vector<std::shared_ptr<BigGrid>> &grids,
                    const HContainer<double> &dm, double *density) {
  auto &cache = tiles(grids.size());
#pragma omp parallel for schedule(dynamic, 4)
  for (int i = 0; i < (int)grids.size(); i++) {
    if (grids[i]->get_atoms().empty())
      continue;
    auto &b = cache[i];
    b.prepare(grids[i]);
    rho(b, dm, density);
  }
  return true;
}
inline void vloop(const std::vector<std::shared_ptr<BigGrid>> &grids,
                  HContainer<double> &hr, const double *vr, double dv) {
  auto &cache = tiles(grids.size());
  std::vector<Accum> part(omp_get_max_threads());
#pragma omp parallel for schedule(dynamic, 4)
  for (int i = 0; i < (int)grids.size(); i++) {
    if (grids[i]->get_atoms().empty())
      continue;
    auto &b = cache[i];
    b.prepare(grids[i]);
    potential(b, hr, vr, dv, part[omp_get_thread_num()]);
  }
  for (auto &row : part)
    for (auto &kv : row)
      kv.first->add_array_ts(kv.second.data());
}
} // namespace packedrho
} // namespace ModuleGint
