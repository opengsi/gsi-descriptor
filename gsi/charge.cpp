// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "charge.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>

namespace gsi {

namespace {

const double FOUR_PI = 12.566370614359172;
const double TWO_PI = 6.283185307179586;
const double R_H_VDW = 1.2;
const double R_H_COV = 0.23;

// vdW·공유반경 표 (`vsa.cpp` 와 같은 값) 에서 전하 계열이 쓰는 원소만 뽑은 것
bool radii(int z, double* R, double* r) {
  static const std::map<int, std::pair<double, double>> T = {
      {0, {0.0, 0.0}},   {1, {1.2, 0.23}},  {2, {1.22, 0.37}},
      {3, {1.52, 0.68}}, {4, {1.7, 0.35}},  {5, {2.08, 0.83}},
      {6, {1.85, 0.68}}, {7, {1.54, 0.68}}, {8, {1.4, 0.68}},
      {9, {1.35, 0.64}}, {10, {1.6, 0.8}},  {11, {2.31, 0.97}},
      {12, {1.73, 1.1}}, {13, {2.05, 1.35}},{14, {2.0, 1.2}},
      {15, {1.9, 1.05}}, {16, {1.85, 1.02}},{17, {1.81, 0.99}},
      {18, {1.91, 1.0}}, {19, {2.31, 1.33}},{20, {1.97, 0.99}},
      {33, {2.0, 1.21}}, {34, {2.0, 1.22}}, {35, {2.1, 1.21}},
      {52, {2.2, 1.47}}, {53, {2.15, 1.4}}};
  auto it = T.find(z);
  if (it == T.end()) return false;
  *R = it->second.first;
  *r = it->second.second;
  return true;
}

double cap(double Ri, double Rj, double ri, double rj) {
  const double d = ri + rj;
  const double h = (Ri * Ri - Rj * Rj + d * d) / (2.0 * d);
  return TWO_PI * Ri * (Ri - h);
}

double h_area_one(double Ri, double ri) {
  const double d = ri + R_H_COV;
  const double hp = (R_H_VDW * R_H_VDW - Ri * Ri + d * d) / (2.0 * d);
  return FOUR_PI * R_H_VDW * R_H_VDW - TWO_PI * R_H_VDW * (R_H_VDW - hp);
}

// MPEOE_VSA 경계. q 이하인 경계의 수가 칸 번호다 (경계값은 오른쪽 칸).
const double CHG_BINS[13] = {-0.3,  -0.25, -0.2, -0.15, -0.1, -0.05, 0.0,
                             0.05,  0.1,   0.15, 0.2,   0.25, 0.3};

int chg_bin(double q) {
  int k = 0;
  while (k < 13 && CHG_BINS[k] <= q) k++;
  return k;
}

const std::map<int, double> BOND_W = {{1, 0.10}, {2, 0.20}, {3, 0.30}};

}  // namespace

std::vector<std::vector<int>> heavy_dist(const Mol& m) {
  const auto& hv = m.heavy();
  const int n = (int)hv.size();
  std::vector<std::vector<int>> D(n, std::vector<int>(n, -1));
  for (int s = 0; s < n; s++) {
    D[s][s] = 0;
    std::vector<int> q{hv[s]};
    for (size_t h = 0; h < q.size(); h++) {
      const int v = q[h];
      for (int w : m.nbr(v))
        if (D[s][m.hpos(w)] < 0) {
          D[s][m.hpos(w)] = D[s][m.hpos(v)] + 1;
          q.push_back(w);
        }
    }
  }
  return D;
}

AutoCorr autocorr(const std::vector<double>& q,
                  const std::vector<std::vector<int>>& D, int maxlag) {
  const int n = (int)q.size();
  AutoCorr r;
  r.tot.assign(maxlag + 1, 0.0);
  r.avg.assign(maxlag + 1, 0.0);
  r.abso.assign(maxlag + 1, 0.0);
  r.pp.assign(maxlag + 1, 0.0);
  r.nn.assign(maxlag + 1, 0.0);
  r.pn.assign(maxlag + 1, 0.0);
  for (int d = 0; d <= maxlag; d++) {
    double tot = 0, abso = 0, pp = 0, nn = 0, pn = 0;
    int cnt = 0;
    if (d == 0) {
      for (int i = 0; i < n; i++) tot += q[i] * q[i];
      cnt = n;
    } else {
      for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++) {
          if (D[i][j] != d) continue;
          cnt++;
          const double pr = q[i] * q[j];
          tot += pr;
          abso += std::fabs(pr);
          if (q[i] > 0 && q[j] > 0) pp += pr;
          else if (q[i] < 0 && q[j] < 0) nn += pr;
          else pn += std::fabs(pr);   // 반대부호 짝은 절댓값으로 더한다
        }
    }
    r.tot[d] = tot;
    r.avg[d] = cnt ? tot / cnt : 0.0;
    r.abso[d] = abso;
    r.pp[d] = pp;
    r.nn[d] = nn;
    r.pn[d] = pn;
  }
  return r;
}

MoranGeary moran_geary(const std::vector<double>& q,
                       const std::vector<std::vector<int>>& D, int maxlag) {
  const int n = (int)q.size();
  MoranGeary r;
  r.moran.assign(maxlag + 1, 0.0);
  r.geary.assign(maxlag + 1, 0.0);
  double s = 0.0;
  for (double x : q) s += x;
  const double qb = n ? s / n : 0.0;
  double var = 0.0;
  for (double x : q) var += (x - qb) * (x - qb);
  for (int d = 0; d <= maxlag; d++) {
    int c = 0;
    double num_m = 0, num_g = 0;
    if (d == 0) {
      c = n;
      for (int i = 0; i < n; i++) {
        num_m += (q[i] - qb) * (q[i] - qb);
        num_g += 0.0;
      }
    } else {
      for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++) {
          if (D[i][j] != d) continue;
          c++;
          num_m += (q[i] - qb) * (q[j] - qb);
          num_g += (q[i] - q[j]) * (q[i] - q[j]);
        }
    }
    if (c == 0) {
      r.moran[d] = 0.0;
      r.geary[d] = 1.0;
      continue;
    }
    if (var == 0.0) {
      r.moran[d] = 0.0;
      r.geary[d] = 0.0;
      continue;
    }
    r.moran[d] = (num_m / c) / (var / n);
    r.geary[d] = n > 1 ? (num_g / (2.0 * c)) / (var / (n - 1)) : 0.0;
  }
  return r;
}

std::vector<double> jacobi(std::vector<std::vector<double>> a, int sweeps,
                           double tol) {
  const int n = (int)a.size();
  for (int it = 0; it < sweeps; it++) {
    double off = 0.0;
    for (int i = 0; i < n; i++)
      for (int j = i + 1; j < n; j++) off += a[i][j] * a[i][j];
    if (off <= tol) break;
    for (int p = 0; p < n - 1; p++)
      for (int qq = p + 1; qq < n; qq++) {
        const double apq = a[p][qq];
        if (std::fabs(apq) < 1e-18) continue;
        const double app = a[p][p], aqq = a[qq][qq];
        const double th = 0.5 * std::atan2(2.0 * apq, aqq - app);
        const double c = std::cos(th), sn = std::sin(th);
        for (int k = 0; k < n; k++) {
          const double kp = a[k][p], kq = a[k][qq];
          a[k][p] = c * kp - sn * kq;
          a[k][qq] = sn * kp + c * kq;
        }
        for (int k = 0; k < n; k++) {
          const double pk = a[p][k], qk = a[qq][k];
          a[p][k] = c * pk - sn * qk;
          a[qq][k] = sn * pk + c * qk;
        }
      }
  }
  std::vector<double> ev(n);
  for (int i = 0; i < n; i++) ev[i] = a[i][i];
  std::sort(ev.begin(), ev.end());
  return ev;
}

std::vector<std::vector<double>> burden(const Mol& m,
                                        const std::vector<double>& diag) {
  const int n = (int)m.heavy().size();
  std::vector<std::vector<double>> B(n, std::vector<double>(n, 0.001));
  for (int k = 0; k < n && k < (int)diag.size(); k++) B[k][k] = diag[k];
  for (const auto& e : m.bonds()) {
    const int i = m.hpos(e.first), j = m.hpos(e.second);
    double w;
    // 말단 결합은 결합차수와 무관하게 0.010 이다 (아세톤의 C=O 로 확인)
    if (m.nbr(e.first).size() == 1 || m.nbr(e.second).size() == 1) {
      w = 0.010;
    } else if (m.bondcls(e.first, e.second) >= 1 ||
               m.bond_auxclass(e.first, e.second) >= 1) {
      // `bondcls < 1 && bond_auxclass < 1` 이 아니면 전부 0.15 다. 등급 4 와 등급 5 둘 다 방향족으로 센다.
      w = 0.15;
    } else {
      auto it = BOND_W.find(m.order(e.first, e.second));
      w = it == BOND_W.end() ? 0.10 : it->second;
    }
    B[i][j] = B[j][i] = w;
  }
  return B;
}

Desc charge_descriptors(const Mol& m, const TypeCodes& tc) {
  const MInput in = mpeoe_build(m, tc);
  const Charges ch = mpeoe(in);
  const auto& q = ch.q;
  const int n = (int)in.atoms.size();
  const auto& els = m.els();

  double vsa[14] = {0};
  std::vector<double> allq;
  int natoms = 0;
  for (int t = 0; t < n; t++) {
    const int i = m.heavy()[t];
    allq.push_back(q[t]);
    natoms++;
    double Ri, ri;
    const bool has = radii(atomic_number(els[i]), &Ri, &ri);
    if (has) {
      double A = FOUR_PI * Ri * Ri;
      for (int j : m.nbr(i)) {
        double Rj, rj;
        if (!radii(atomic_number(els[j]), &Rj, &rj)) continue;
        A -= cap(Ri, Rj, ri, rj);
      }
      if (m.nH(i)) {
        const double d = ri + R_H_COV;
        const double h = (Ri * Ri - R_H_VDW * R_H_VDW + d * d) / (2.0 * d);
        A -= m.nH(i) * TWO_PI * Ri * (Ri - h);
      }
      vsa[chg_bin(q[t])] += (A > 0.0 ? A : 0.0);
    }
    if (in.atoms[t].nH) {
      const double qhv = ch.qh[t];        // 수소 전하는 원자마다 평균 하나다
      for (int u = 0; u < in.atoms[t].nH; u++) allq.push_back(qhv);
      natoms += in.atoms[t].nH;
      if (has) {
        // hsum 이 이미 nH 배인데 누적 때 nH 를 또 곱한다 — 정상 공식이면
        // nH 배지만 2014 출력은 nH² 배다
        const double hsum = in.atoms[t].nH * h_area_one(Ri, ri);
        vsa[chg_bin(qhv)] += in.atoms[t].nH * hsum;
      }
    }
  }

  // 원소별 전하 모음. 수소는 그 원자의 평균값을 nH 개로 센다.
  std::map<std::string, std::vector<double>> byel;
  for (int t = 0; t < n; t++) {
    byel[els[m.heavy()[t]]].push_back(q[t]);
    if (in.atoms[t].nH)
      for (int u = 0; u < in.atoms[t].nH; u++) byel["H"].push_back(ch.qh[t]);
  }

  double pos = 0, neg = 0, absq = 0;
  for (double x : allq) {
    if (x > 0.0) pos += x;
    if (x < 0.0) neg += x;
    absq += std::fabs(x);
  }
  const double qmax = allq.empty() ? 0.0
                                   : *std::max_element(allq.begin(), allq.end());
  const double qmin = allq.empty() ? 0.0
                                   : *std::min_element(allq.begin(), allq.end());
  Desc d;
  d.push_back({"Total_positive_charge", pos});
  d.push_back({"Total_negative_charge", neg});
  d.push_back({"Total_absolute_atomic_charge", absq});
  d.push_back({"Relative_positive_charge", pos ? qmax / pos : 0.0});
  d.push_back({"Relative_negative_charge",
               neg ? std::fabs(qmin) / std::fabs(neg) : 0.0});
  d.push_back({"Charge_polarization", natoms ? absq / natoms : 0.0});
  char buf[64];
  for (int k = 0; k < 14; k++) {
    std::snprintf(buf, sizeof buf, "MPEOE_VSA_bin%02d", k + 1);
    d.push_back({buf, vsa[k]});
  }
  d.push_back({"Qmax", qmax});
  d.push_back({"Qmin", qmin});
  double qmax_o = 0.0;
  for (const char* e : {"C", "H", "N", "O", "P", "S", "F", "Cl", "Br"}) {
    auto it = byel.find(e);
    const bool any = it != byel.end() && !it->second.empty();
    const double hi = any ? *std::max_element(it->second.begin(),
                                              it->second.end()) : 0.0;
    const double lo = any ? *std::min_element(it->second.begin(),
                                              it->second.end()) : 0.0;
    d.push_back({std::string("Qmax_") + e, hi});
    // 산소만 Qmin 자리에 Qmax 를 적는다 (2014 출력)
    d.push_back({std::string("Qmin_") + e,
                 std::string(e) == "O" ? hi : lo});
    if (std::string(e) == "O") qmax_o = hi;
  }
  (void)qmax_o;

  const auto D = heavy_dist(m);
  const AutoCorr ac = autocorr(q, D);
  for (int lag = 0; lag <= 10; lag++) {
    std::snprintf(buf, sizeof buf, "Auto_Moreau_Bruto_%02d_MPEOE_charge", lag);
    d.push_back({buf, ac.tot[lag]});
    std::snprintf(buf, sizeof buf,
                  "Auto_Moreau_Bruto_%02d_MPEOE_charge_average", lag);
    d.push_back({buf, ac.avg[lag]});
    if (lag >= 1) {
      std::snprintf(buf, sizeof buf,
                    "Auto_Moreau_Bruto_%02d_MPEOE_charge_abs", lag);
      d.push_back({buf, ac.abso[lag]});
      std::snprintf(buf, sizeof buf,
                    "Auto_Moreau_Bruto_%02d_MPEOE_charge_pp", lag);
      d.push_back({buf, ac.pp[lag]});
      std::snprintf(buf, sizeof buf,
                    "Auto_Moreau_Bruto_%02d_MPEOE_charge_nn", lag);
      d.push_back({buf, ac.nn[lag]});
      std::snprintf(buf, sizeof buf,
                    "Auto_Moreau_Bruto_%02d_MPEOE_charge_pn", lag);
      d.push_back({buf, ac.pn[lag]});
    }
  }
  // Moran 과 Geary 는 이름이 서로 바뀐 채로 적는다 (2014 출력)
  const MoranGeary mg = moran_geary(q, D);
  for (int lag = 0; lag <= 10; lag++) {
    std::snprintf(buf, sizeof buf, "Auto_Moran_%02d_MPEOE_charge", lag);
    d.push_back({buf, mg.geary[lag]});
    if (lag >= 1) {
      std::snprintf(buf, sizeof buf, "Auto_Geary_%02d_MPEOE_charge", lag);
      d.push_back({buf, mg.moran[lag]});
    }
  }

  const auto ev = jacobi(burden(m, q));
  const int half = (int)ev.size() / 2;
  for (int t = 0; t < 5 && t < half; t++) {
    std::snprintf(buf, sizeof buf,
                  "BCUT_highest_eigenvalue_%02d_MPEOE_charge", t + 1);
    d.push_back({buf, ev[ev.size() - 1 - t]});
    std::snprintf(buf, sizeof buf,
                  "BCUT_lowest_eigenvalue_%02d_MPEOE_charge", t + 1);
    d.push_back({buf, ev[t]});
  }
  d.push_back({"Negative_charged_polar_SA_MPEOE",
               vsa[0] + vsa[1] + vsa[2]});
  double hyd = 0.0;
  for (int k = 3; k < 11; k++) hyd += vsa[k];
  d.push_back({"Hydrophobic_SA_MPEOE", hyd});
  d.push_back({"Positive_charged_polar_SA_MPEOE",
               vsa[11] + vsa[12] + vsa[13]});
  return d;
}

}  // namespace gsi
