// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "geom3d.h"

#include <cmath>

#include "atomtype.h"
#include "autocorr2d.h"
#include "estate.h"
#include "mpeoe.h"
#include "tab3d.h"

namespace gsi {

const char* const W3D_NAMES[7] = {"Un", "Mass", "Charge", "Pol",
                                  "Vdw", "En", "Estate"};

Geom::Geom(const Mol& m, const Record& r) {
  n_ = (int)r.els.size();
  xyz_ = r.xyz;
  bonds_ = r.bonds;
  z_.resize(n_);
  hidx_.resize(n_);
  int nh = 0;
  for (int i = 0; i < n_; i++) {
    z_[i] = znum(r.els[i]);
    if (z_[i] == 1 || z_[i] == 0x68) {
      hidx_[i] = -1;
    } else {
      hidx_[i] = nh++;
    }
  }
  // 결합 루프. 양쪽이 수소면 −10000, 한쪽만이면
  // `-1 - 상대` 다. 결합 순서대로 돌므로 **마지막 결합이 이긴다**.
  for (const auto& b : bonds_) {
    const int ia = hidx_[b.a], ib = hidx_[b.b];
    if (ia < 0 && ib < 0) {
      hidx_[b.a] = hidx_[b.b] = H_SELF;
    } else if (ia < 0) {
      hidx_[b.a] = -1 - b.b;
    } else if (ib < 0) {
      hidx_[b.b] = -1 - b.a;
    }
  }
  for (int i = 0; i < n_; i++)
    if (hidx_[i] >= 0) heavy_.push_back(i);
  d_.assign(n_, std::vector<double>(n_, 0.0));
  for (int i = 0; i < n_; i++)
    for (int j = i + 1; j < n_; j++) {
      const double dx = xyz_[i][0] - xyz_[j][0];
      const double dy = xyz_[i][1] - xyz_[j][1];
      const double dz = xyz_[i][2] - xyz_[j][2];
      d_[i][j] = d_[j][i] = std::sqrt(dx * dx + dy * dy + dz * dz);
    }
  (void)m;
}

int Geom::partner(int i) const {
  const int v = hidx_[i];
  if (v >= 0 || v == H_SELF || v == H_NONE) return -1;
  return hidx_[-1 - v];
}

bool Geom::is3d() const {
  int nz = 0;
  for (const auto& p : xyz_)
    if (p[2] != 0.0) nz++;
  return nz > 0 || n_ < 3;
}

Vec3 Geom::centroid() const {
  Vec3 s = {0.0, 0.0, 0.0};
  for (const auto& p : xyz_)
    for (int k = 0; k < 3; k++) s[k] += p[k];
  for (int k = 0; k < 3; k++) s[k] /= (double)n_;
  return s;
}

std::vector<double> zweights(const Geom& g, int kind) {
  std::vector<double> out(g.n(), 1.0);
  if (kind == 0) return out;
  const double* t = (kind == 1) ? MASS3D : (kind == 2) ? EN3D : VDW3D;
  for (int i = 0; i < g.n(); i++) out[i] = tab3d(t, g.z()[i]);
  return out;
}

std::vector<double> hweights(const Geom& g, const std::vector<double>& heavy,
                             const std::vector<double>& hv, double h_default) {
  std::vector<double> out(g.n(), 0.0);
  for (int i = 0; i < g.n(); i++) {
    const int t = g.hidx(i);
    if (t >= 0) {
      out[i] = heavy[t];
    } else if (!std::isnan(h_default)) {
      out[i] = h_default;
    } else {
      const int p = g.partner(i);
      out[i] = (p >= 0) ? hv[p] : 0.0;
    }
  }
  return out;
}

std::vector<double> charges3d(const Geom& g, const Mol& m) {
  const auto tc = atom_types(m);
  const auto ch = mpeoe(mpeoe_build(m, tc));
  std::vector<double> out(g.n(), 0.0);
  for (int i = 0; i < g.n(); i++) {
    const int t = g.hidx(i);
    if (t >= 0) {
      out[i] = ch.q[t];
    } else if (t == H_SELF || t == H_NONE) {
      out[i] = std::nan("");
    } else {
      const int p = g.partner(i);
      out[i] = (p >= 0) ? ch.qh[p] : std::nan("");
    }
  }
  return out;
}

W3D weights3d(const Geom& g, const Mol& m) {
  const auto tc = atom_types(m);
  const auto es = estate(m);
  const auto pol = polarizability_weights(m, tc);
  const auto ch = mpeoe(mpeoe_build(m, tc));
  const int nh = (int)m.heavy().size();
  std::vector<double> q(nh), qh(nh);
  for (int t = 0; t < nh; t++) {
    q[t] = ch.q[t];
    qh[t] = ch.qh[t];
  }
  auto heavy_only = [&](const std::vector<double>& v) {
    std::vector<double> out(g.n(), 0.0);
    for (int t = 0; t < nh; t++) out[m.heavy()[t]] = v[t];
    return out;
  };
  W3D w;
  // Un Mass En Vdw 은 원자번호 표라 수소 자리에도 값이 있다. 중원자쌍
  // 쪽도 같은 벡터를 쓰고 호출부가 수소 쌍을 건너뛴다.
  const int zk[7] = {0, 1, -1, -1, 3, 2, -1};
  for (int k = 0; k < 7; k++) {
    if (zk[k] < 0) continue;
    w.heavy[k] = w.all[k] = zweights(g, zk[k]);
  }
  w.heavy[3] = heavy_only(pol);
  w.all[3] = hweights(g, pol, pol, H_POL);
  w.heavy[6] = heavy_only(es.S);
  w.all[6] = hweights(g, es.S, es.HE);
  w.heavy[2] = heavy_only(q);
  w.all[2] = hweights(g, q, qh);
  return w;
}

// ---------------------------------------------------------------------------
// 야코비
//
// 회전각은 반각 공식으로 만든다 — `x = -a_pq·sgn(θ)/√(θ²+a_pq²)` 를
// `sin φ = x/√(2(1+√(1-x²)))` 에 넣는다. 안쪽 근호는 `1 - x²` 라야 갱신식
// `(cos²-sin²)a_pq + (a_pp-a_qq)·cos·sin` 이 정확히 0 이 된다.
// ---------------------------------------------------------------------------
void jacobi_v(std::vector<std::vector<double>>& a,
              std::vector<std::vector<double>>& v) {
  const int n = (int)a.size();
  v.assign(n, std::vector<double>(n, 0.0));
  for (int i = 0; i < n; i++) v[i][i] = 1.0;
  double s = 0.0;
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++) s += 2.0 * a[i][j] * a[i][j];
  double anorm = std::sqrt(s);
  if (anorm == 0.0) return;
  const double thr = anorm * 1e-8;
  for (;;) {
    anorm /= (double)n;
    for (;;) {
      bool did = false;
      for (int q = 1; q < n; q++)
        for (int p = 0; p < q; p++) {
          const double apq = a[p][q];
          if (std::fabs(apq) <= anorm) continue;
          did = true;
          const double app = a[p][p], aqq = a[q][q];
          const double th = (app - aqq) * 0.5;
          double x;
          if (th == 0.0) {
            x = -1.0;
          } else {
            const double sg = th > 0.0 ? 1.0 : -1.0;
            x = -(apq * sg) / std::sqrt(th * th + apq * apq);
          }
          const double sn = x / std::sqrt(2.0 * (1.0 + std::sqrt(1.0 - x * x)));
          const double s2 = sn * sn;
          const double cs = std::sqrt(1.0 - s2);
          const double c2 = cs * cs;
          for (auto* M : {&a, &v})
            for (int k = 0; k < n; k++) {
              const double kp = (*M)[k][p], kq = (*M)[k][q];
              (*M)[k][q] = kq * cs + kp * sn;
              (*M)[k][p] = kp * cs - kq * sn;
            }
          for (int k = 0; k < n; k++) {      // 대칭 되맞추기
            a[p][k] = a[k][p];
            a[q][k] = a[k][q];
          }
          const double off = apq * 2.0 * cs * sn;
          const double dia = (c2 - s2) * apq + (app - aqq) * cs * sn;
          a[p][p] = (s2 * aqq + c2 * app) - off;
          a[q][q] = c2 * aqq + s2 * app + off;
          a[p][q] = a[q][p] = dia;
        }
      if (!did) break;
    }
    if (anorm <= thr) break;
  }
}

void sort_diag(std::vector<std::vector<double>>& a,
               std::vector<std::vector<double>>& v, bool asc) {
  const int n = (int)a.size();
  for (int i = 0; i < n - 1; i++)
    for (int j = i + 1; j < n; j++) {
      const double d = a[i][i] - a[j][j];
      if (asc ? (d > 0.0) : (d < 0.0)) {
        std::swap(a[i][i], a[j][j]);
        for (int k = 0; k < n; k++) std::swap(v[k][i], v[k][j]);
      }
    }
}

double div0(double x, double y) {
  if (y == 0.0)
    return x != 0.0 ? std::copysign(INFINITY, x) : std::nan("");
  return x / y;
}

}  // namespace gsi
