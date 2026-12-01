// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "geom3dd.h"

#include <cmath>

#include "tab3d.h"

namespace gsi {

namespace {
constexpr double D_UNIT = 4.80286;   // e·Å -> Debye
constexpr double Q_UNIT = 2.40143;   // 사중극자 대각 (비대각은 3 배)

std::vector<double> masses(const Geom& g) {
  std::vector<double> mm(g.n());
  for (int i = 0; i < g.n(); i++) mm[i] = tab3d(MASS3D, g.z()[i]);
  return mm;
}

// 오른손 보정 — `열0 × 열1` 과 `열2` 의 내적 부호
double handed(const std::vector<std::vector<double>>& v) {
  const double c0[3] = {v[0][0], v[1][0], v[2][0]};
  const double c1[3] = {v[0][1], v[1][1], v[2][1]};
  const double c2[3] = {v[0][2], v[1][2], v[2][2]};
  const double cr[3] = {c0[1] * c1[2] - c0[2] * c1[1],
                        c0[2] * c1[0] - c0[0] * c1[2],
                        c0[0] * c1[1] - c0[1] * c1[0]};
  double s = 0.0;
  for (int k = 0; k < 3; k++) s += cr[k] * c2[k];
  return s >= 0.0 ? 1.0 : -1.0;
}
}  // namespace

Principal principal3d(const Geom& g) {
  Principal P;
  const auto mm = masses(g);
  P.totm = 0.0;
  for (double x : mm) P.totm += x;
  P.com = {0.0, 0.0, 0.0};
  for (int i = 0; i < g.n(); i++)
    for (int k = 0; k < 3; k++) P.com[k] += mm[i] * g.xyz()[i][k];
  for (int k = 0; k < 3; k++) P.com[k] /= P.totm;
  std::vector<std::vector<double>> T(3, std::vector<double>(3, 0.0));
  for (int i = 0; i < g.n(); i++) {
    const double dx = g.xyz()[i][0] - P.com[0];
    const double dy = g.xyz()[i][1] - P.com[1];
    const double dz = g.xyz()[i][2] - P.com[2];
    T[0][0] += (dy * dy + dz * dz) * mm[i];
    T[1][1] += (dx * dx + dz * dz) * mm[i];
    T[2][2] += (dx * dx + dy * dy) * mm[i];
    T[0][1] -= dx * mm[i] * dy;
    T[0][2] -= dx * mm[i] * dz;
    T[1][2] -= dy * mm[i] * dz;
  }
  // 대칭화에서 yz 항은 0 으로 둔다 — 2014 출력의 주관성모멘트는 yz 항을
  // 지운 텐서의 고유값이다. 누적은 위삼각 세 칸만 채운다.
  T[1][0] = T[0][1];
  T[2][0] = T[0][2];
  T[1][2] = T[2][1] = 0.0;
  std::vector<std::vector<double>> V;
  jacobi_v(T, V);
  sort_diag(T, V, true);
  for (int k = 0; k < 3; k++) P.pmi[k] = T[k][k];
  const double sgn = handed(V);
  P.ax.resize(g.n());
  for (int i = 0; i < g.n(); i++) {
    double d[3];
    for (int k = 0; k < 3; k++) d[k] = g.xyz()[i][k] - P.com[k];
    for (int k = 0; k < 3; k++) {
      double s = 0.0;
      for (int r = 0; r < 3; r++) s += d[r] * V[r][k];
      P.ax[i][k] = s;
    }
    P.ax[i][2] *= sgn;
  }
  return P;
}

Desc geom3d_descriptors(const Mol& m, const Geom& g) {
  const int n = g.n();
  const auto mm = masses(g);
  const Principal P = principal3d(g);
  const auto q = charges3d(g, m);

  double span = 0.0, rg2 = 0.0;
  for (int i = 0; i < n; i++) {
    double r = 0.0;
    for (int k = 0; k < 3; k++) {
      const double t = g.xyz()[i][k] - P.com[k];
      r += t * t;
    }
    r = std::sqrt(r);
    rg2 += r * r * mm[i];
    if (r > span) span = r;
  }
  double wiener = 0.0, harary = 0.0, grav1 = 0.0, te_pairs = 0.0, e2e = 0.0;
  std::vector<double> dsum(n, 0.0);          // 3D Balaban 가중
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++) {
      const double d = g.d(i, j);
      wiener += d;
      harary += 1.0 / d;
      grav1 += (mm[i] * mm[j]) / (d * d);
      if (d > e2e) e2e = d;
      dsum[i] += d;
      dsum[j] += d;
      // 네 갈래가 서로 다른 식을 쓴다. 셋째 갈래만 차가 아니라 곱이다
      //   중원자·중원자 |q_i − q_j| · 수소·중원자 |qh_i − q_j|
      //   중원자·수소   **|q_i · qh_j|** · 수소·수소 누적문에 닿지 않는다
      if (std::isnan(q[i]) || std::isnan(q[j])) continue;
      const bool hi = g.hidx(i) < 0, hj = g.hidx(j) < 0;
      if (hi && hj) continue;
      te_pairs += (hj ? std::fabs(q[i] * q[j]) : std::fabs(q[i] - q[j])) / d;
    }
  double contour = 0.0, grav2 = 0.0, bal = 0.0, te_bonds = 0.0;
  for (const auto& b : g.bonds()) {
    const double d = g.d(b.a, b.b);
    contour += d;
    grav2 += (mm[b.a] * mm[b.b]) / (d * d);
    bal += 1.0 / std::sqrt(dsum[b.a] * dsum[b.b]);
    if (std::isnan(q[b.a]) || std::isnan(q[b.b])) continue;
    if (g.hidx(b.a) < 0 && g.hidx(b.b) < 0) continue;
    te_bonds += std::fabs(q[b.a] - q[b.b]) / d;
  }
  const double nb = (double)g.bonds().size();
  bal = (nb * bal) / ((nb - n) + 2.0);

  double ext[3];
  for (int k = 0; k < 3; k++) {
    double lo = P.ax[0][k], hi = P.ax[0][k];
    for (int i = 1; i < n; i++) {
      lo = std::min(lo, P.ax[i][k]);
      hi = std::max(hi, P.ax[i][k]);
    }
    ext[k] = hi - lo;
  }
  const double i1 = P.pmi[0], i2 = P.pmi[1], i3 = P.pmi[2];

  double dip[3] = {0.0, 0.0, 0.0};
  std::vector<std::vector<double>> QT(3, std::vector<double>(3, 0.0));
  for (int i = 0; i < n; i++) {
    const double qq = std::isnan(q[i]) ? 0.0 : q[i];
    const double a1 = P.ax[i][0], a2 = P.ax[i][1], a3 = P.ax[i][2];
    for (int k = 0; k < 3; k++) dip[k] += qq * P.ax[i][k] * D_UNIT;
    QT[0][0] += (2.0 * a1 * a1 - a2 * a2 - a3 * a3) * qq * Q_UNIT;
    QT[1][1] += (2.0 * a2 * a2 - a1 * a1 - a3 * a3) * qq * Q_UNIT;
    QT[2][2] += (2.0 * a3 * a3 - a1 * a1 - a2 * a2) * qq * Q_UNIT;
    QT[0][1] += a2 * a1 * qq * 3.0 * Q_UNIT;
    QT[0][2] += a3 * a1 * qq * 3.0 * Q_UNIT;
    QT[1][2] += a3 * a2 * qq * 3.0 * Q_UNIT;
  }
  // 사중극자도 관성 텐서처럼 yz 항을 0 으로 지운 채 대각화한다
  QT[1][0] = QT[0][1];
  QT[2][0] = QT[0][2];
  QT[1][2] = QT[2][1] = 0.0;
  std::vector<std::vector<double>> QV;
  jacobi_v(QT, QV);
  sort_diag(QT, QV, false);          // 사중극자는 **내림차순** 이다
  const double qd[3] = {QT[0][0], QT[1][1], QT[2][2]};

  Desc o;
  o.push_back({"Span", span});
  o.push_back({"Contour_length", contour});
  o.push_back({"Kuhn_length", div0(contour, (double)n)});
  o.push_back({"End_to_end_distance", e2e});
  o.push_back({"Radius_of_gyration", std::sqrt(rg2 / P.totm)});
  o.push_back({"Gravitational_indice_1", grav1});
  o.push_back({"Gravitational_indice_2", grav2});
  o.push_back({"3D_Wiener", wiener});
  o.push_back({"3D_Harary", harary});
  o.push_back({"3D_Balaban", bal});
  o.push_back({"TE_all_pairs", te_pairs});
  o.push_back({"TE_all_bonds", te_bonds});
  o.push_back({"PMI_1st", i1});
  o.push_back({"PMI_2nd", i2});
  o.push_back({"PMI_3rd", i3});
  o.push_back({"Inertial_shape_factor", div0(i2, i3 * i1)});
  o.push_back({"3D_molecular_eccentricity",
               div0(std::sqrt(i3 * i3 - i1 * i1), i3)});
  o.push_back({"3D_asphericity",
               div0((i1 - i2) * (i1 - i2) + (i1 - i3) * (i1 - i3) +
                        (i2 - i3) * (i2 - i3),
                    (i2 * i2 + i1 * i1 + i3 * i3) * 2.0)});
  o.push_back({"Mol_thickness", ext[2]});
  o.push_back({"LB_ratio", div0(ext[0], ext[2])});
  o.push_back({"Dipole_dx_cm_MPEOE", dip[0]});
  o.push_back({"Dipole_dy_cm_MPEOE", dip[1]});
  o.push_back({"Dipole_dz_cm_MPEOE", dip[2]});
  o.push_back({"Dipole_MPEOE",
               std::sqrt(dip[0] * dip[0] + dip[1] * dip[1] + dip[2] * dip[2])});
  o.push_back({"Quadrupole_Qxx_cm_MPEOE", qd[0]});
  o.push_back({"Quadrupole_Qyy_cm_MPEOE", qd[1]});
  o.push_back({"Quadrupole_Qzz_cm_MPEOE", qd[2]});
  o.push_back({"Quadrupole_MPEOE",
               std::sqrt(qd[0] * qd[0] + qd[1] * qd[1] + qd[2] * qd[2])});
  return o;
}

}  // namespace gsi
