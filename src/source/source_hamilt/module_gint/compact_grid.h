// Fixed cell only. Reorganise the same grid operations; no new thresholds on
// orbitals.
#pragma once
#include "source_base/module_external/blas_connector.h"
#include <algorithm>
#include <omp.h>
#include <unordered_map>
namespace ModuleGint {
namespace tiled {
struct Slab {
  const GintAtom *at;
  int w, first, last;
  std::vector<double> grad;
  const double *D(int p) const {
    return grad.data() + size_t(p - first) * 4 * w;
  }
  const double *P(int p) const { return D(p)+3*w; }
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
      u.grad.resize(4 * length);
      std::vector<double> buf(4 * length);
      atom->set_phi_dphi(
          std::vector<Vec3d>(points.begin() + lo, points.begin() + hi), m,
          buf.data(), buf.data() + length, buf.data() + 2 * length,
          buf.data() + 3 * length);
      
      for (int t = 0; t < hi - lo; t++)
        for (int j = 0; j < 4; j++)
          std::copy_n(buf.data() + ((j + 1)%4) * length + t * m, m,
                      u.grad.data() + (4 * t + j) * m);
    }
  }
};
// The storage is shared between the tau and potential calls, each tile owned by
// a unique loop index.
inline std::vector<Tile> &tiles(size_t count) {
  static std::vector<Tile> cache;
  cache.resize(count);
  return cache;
}
inline void tau(const Tile &b, const HContainer<double> &dm, double *kin, double *rho) {
  auto &raw = tx::s().raw;
  std::vector<double> tmp;
  for (size_t j = 0; j < b.a.size(); ++j) {
    const auto &v = b.a[j];
    int m = v.w, n = v.last - v.first;
    const int jj = v.at->get_iat();
    const auto *diag = dm.find_matrix(jj, jj, 0, 0, 0);
    tmp.resize(4 * m * n);
    BlasConnector::symm_cm('L', 'U', m, 4 * n, 1., diag->get_pointer(), m,
                           v.grad.data(), m, 0., tmp.data(), m);
    for (size_t i = 0; i < j; i++) {
      const auto &u = b.a[i];
      int l = std::max(u.first, v.first), h = std::min(u.last, v.last);
      if (l >= h)
        continue;
      const auto *d =
          dm.find_matrix(u.at->get_iat(), jj, u.at->get_R() - v.at->get_R());
      if (d)
        BlasConnector::gemm('N', 'N', 4 * (h - l), m, u.w, 2., u.D(l), u.w,
                            d->get_pointer(), m, 1.,
                            tmp.data() + 4 * m * (l - v.first), m);
    }
    for (int t = 0; t < n; t++) {
      const double *x = v.grad.data() + 4 * t * m, *y = x + m, *z = y + m;
      const double *p = tmp.data() + 4 * t * m, *q = p + m, *r = q + m;
      double a = 0, b0 = 0, c = 0, d = 0, e = 0, f = 0;
#pragma omp simd reduction(+ : a, b0, c, d, e, f)
      for (int w = 0; w < m; w++) {
        a += x[w] * p[w];
        b0 += y[w] * q[w];
        c += z[w] * r[w];
        d += x[w] * q[w] + y[w] * p[w];
        e += x[w] * r[w] + z[w] * p[w];
        f += y[w] * r[w] + z[w] * q[w];
      }
      int k = b.ids[t + v.first];
      if(rho) {
        double val=0;
#pragma omp simd reduction(+:val)
        for(int w=0;w<m;++w) val+=z[m+w]*r[m+w];
        rho[k]+=val;
      }
      raw[0][k] += a;
      raw[1][k] += b0;
      raw[2][k] += c;
      raw[3][k] += d;
      raw[4][k] += e;
      raw[5][k] += f;
    }
  }
  for (int k : b.ids)
    kin[k] += raw[0][k] + raw[1][k] + raw[2][k];
}
using Accum =
    std::unordered_map<hamilt::BaseMatrix<double> *, std::vector<double>>;
inline void potential(const Tile &tile, HContainer<double> &hr,
                      const double *vr, double dv, Accum &partial) {
  const auto &A = tx::s().A;
  std::vector<double> dbuf;
  for (const Slab &v : tile.a) {
    int m = v.w, n = v.last - v.first;

    dbuf.resize(4 * m * n);
    for (int t = 0; t < n; t++) {
      const int k = tile.ids[t + v.first];
      double a = A[0][k] * dv, b = A[1][k] * dv, c = A[2][k] * dv;
      double d = A[3][k] * dv, e = A[4][k] * dv, f = A[5][k] * dv,
             g = vr[k] * dv;
      const double *x = v.grad.data() + 4 * t * m, *y = x + m, *z = y + m,
                   *phi = z + m;
      double *p = dbuf.data() + 4 * t * m, *q = p + m, *r = q + m,
             *weighted = r + m;
#pragma omp simd
      for (int i = 0; i < m; i++) {
        weighted[i] = phi[i] * g;
        p[i] = a * x[i] + d * y[i] + e * z[i];
        q[i] = b * y[i] + d * x[i] + f * z[i];
        r[i] = c * z[i] + e * x[i] + f * y[i];
      }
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
      const int offset = (lo - v.first) * m;
      BlasConnector::gemm('T', 'N', u.w, m, 4 * (hi - lo), 1., u.D(lo), u.w,
                          dbuf.data() + 4 * offset, m, 1., acc.data(), m);
    }
  }
}
}
}
