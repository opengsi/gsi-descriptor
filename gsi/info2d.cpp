// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "info2d.h"

#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <string>
#include <vector>

#include "charge.h"
#include "chi.h"
#include "estate.h"

namespace gsi {

namespace {

const double LOG2 = std::log(2.0);

double ent(double p) {              // -p*log2(p). p <= 0 은 0
  return p > 0 ? -p * std::log(p) / LOG2 : 0.0;
}

// 동등류 상수표. 색인 = 이웃 차수 + 11 * 결합차수.
double tbl(int k) {
  static std::map<int, double> T;
  if (T.empty()) {
    const double a[10] = {1.4, 2.2, 2.6, 3.4, 3.8, 4.6, 5.8, 6.2, 7.4, 9.4};
    const double b[10] = {2.1, 3.3, 3.9, 5.1, 5.7, 6.9, 8.7, 9.3, 11.1, 14.1};
    const double c[8] = {3.5, 5.5, 6.5, 8.5, 9.5, 11.5, 14.5, 15.5};
    for (int d = 1; d <= 10; d++) T[d + 11] = a[d - 1];
    for (int d = 1; d <= 10; d++) T[d + 22] = b[d - 1];
    for (int d = 1; d <= 8; d++) T[d + 33] = c[d - 1];
  }
  auto it = T.find(k);
  return it == T.end() ? 0.0 : it->second;
}

// 이웃 서명 불변식으로 묶은 동등류 크기 목록
std::vector<int> atom_classes(const Mol& m) {
  const auto& hv = m.heavy();
  const int n = (int)hv.size();
  std::vector<double> inv(n, 1.0);
  for (int i = 0; i < n; i++) {
    double v = 1.0;
    for (int b : m.nbr(hv[i]))
      v = tbl((int)m.nbr(b).size() + 11 * m.order(hv[i], b)) * v;
    inv[i] = v;
  }
  std::vector<bool> done(n, false);
  std::vector<int> cls;
  for (int i = 0; i < n; i++) {
    if (done[i] || m.nbr(hv[i]).empty()) continue;
    int c = 1;
    for (int j = i + 1; j < n; j++)
      if (inv[i] == inv[j]) { c++; done[j] = true; }
    cls.push_back(c);
  }
  return cls;
}

}  // namespace

Desc info2d_descriptors(const Mol& m) {
  const auto& hv = m.heavy();
  const int n = (int)hv.size();
  const auto D = heavy_dist(m);
  std::map<int, int> pos;
  for (int i = 0; i < n; i++) pos[hv[i]] = i;
  std::vector<int> deg(n, 0);
  for (int i = 0; i < n; i++) deg[i] = (int)m.nbr(hv[i]).size();
  int nX = 0;
  for (int i = 0; i < n; i++)
    if (deg[i] == 0) nX++;
  const int A = n - nX;
  const int B = (int)m.bonds().size();
  std::map<std::string, double> o;
  char nm[64];

  // ---- Difference_chi: 같은 원자 수 직쇄의 Chi 를 뺀다.
  // `raw[0]` 은 Chi_00, `raw[1..5]` 는 Chi 의 **2 배** 로 두고 0.5 를 곱한다.
  // A 가 작으면 그 0.5 조차 안 곱한다. 아래 두 예외는 2014 출력이 그렇다.
  {
    const double s2 = std::sqrt(2.0);
    std::map<int, double> dg;
    for (int a : hv) dg[a] = (double)m.nbr(a).size();
    double chi[6], raw[6];
    for (int k = 0; k < 6; k++) chi[k] = chi_path_sum(m, k, dg);
    raw[0] = chi[0];
    for (int k = 1; k < 6; k++) raw[k] = 2.0 * chi[k];
    double d[6];
    d[0] = A < 2 ? raw[0] : raw[0] - ((1.0 / s2) * (A - 2) + 2.0);
    if (A < 2) d[1] = raw[1];
    else if (A == 2) d[1] = raw[1] * 0.5 - 1.0;
    else if (A == 3) d[1] = 0.0;             // 원자 3개는 늘 0 이다
    else d[1] = raw[1] * 0.5 - (s2 + (A - 3) * 0.5);
    if (A < 3) d[2] = raw[2];
    else if (A == 3) d[2] = raw[2] * 0.5 - 1.0 / s2;
    else d[2] = raw[2] * 0.5 - ((0.5 / s2) * (A - 4) + 1.0);
    if (A < 4) d[3] = raw[3];
    else if (A == 4) d[3] = raw[3] - 0.5;    // 0.5 를 곱하지 않는다
    else d[3] = raw[3] * 0.5 - (1.0 / s2 + (A - 5) * 0.25);
    if (A < 5) d[4] = raw[4];
    else if (A == 5) d[4] = raw[4] * 0.5 - 0.5 / s2;
    else d[4] = raw[4] * 0.5 - ((0.25 / s2) * (A - 6) + 0.5);
    if (A < 6) d[5] = raw[5];
    else if (A == 6) d[5] = raw[5] * 0.5 - 0.25;
    else d[5] = raw[5] * 0.5 - (0.5 / s2 + (A - 7) * 0.125);
    for (int k = 0; k < 6; k++) {
      std::snprintf(nm, sizeof nm, "Difference_chi_%02d", k);
      o[nm] = d[k];
    }
  }

  // ---- IC · BIC · CIC · SIC
  double ic = 0.0;
  if (A > 0)
    for (int c : atom_classes(m)) ic += ent(c / (double)A);
  int bsum = 0;
  for (const auto& b : m.bonds()) bsum += m.order(b.first, b.second);
  double bic = 0, cic = 0, sic = 0;
  if (A > 0) {
    if (bsum > 1) bic = ic / (std::log((double)bsum) / LOG2);
    cic = std::log((double)A) / LOG2 - ic;
    sic = A != 1 ? ic / (std::log((double)A) / LOG2)
                 : std::numeric_limits<double>::quiet_NaN();
  }
  o["IC"] = ic;
  o["BIC"] = bic;
  o["CIC"] = cic;
  o["SIC"] = sic;

  // ---- IAC_total: 원소 조성의 정보량 x 원자 수
  std::map<int, int> hist;
  for (int a : hv) hist[znum(m.els()[a])]++;
  double iac = 0.0;
  if (n)
    for (const auto& kv : hist) iac += ent(kv.second / (double)n);
  o["IAC_total"] = n * iac;

  // ---- 인접행렬 정보지수
  double i_adj_equ = 0, i_adj_mag = 0;
  if (n > 1) {
    const double p = (2.0 * B) / ((double)n * n);
    i_adj_equ = ent(p) + ent(1.0 - p);
    i_adj_mag = B ? std::log(2.0 * B) / LOG2 : 0.0;
  }
  o["I_adj_equ"] = i_adj_equ;
  o["I_adj_mag"] = i_adj_mag;

  std::map<int, int> dcnt;
  for (int i = 0; i < n; i++) dcnt[deg[i]]++;
  double e1 = 0, e2 = 0;
  for (int k = 0; k < n; k++) {
    const int c = dcnt.count(k) ? dcnt[k] : 0;
    if (c <= 0) continue;
    e1 += ent(c / (double)n);
    if (k != 0 && B) {
      const double tot = 2.0 * B;
      e2 += -std::log(k / tot) * ((k * (double)c) / tot) / LOG2;
    }
  }
  o["I_adj_deg_equ"] = e1;
  o["I_adj_deg_mag"] = e2;

  // ---- 거리행렬 정보지수
  const int kmax = n > 10 ? n : 10;
  std::vector<long long> pc(kmax + 1, 0);
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++) {
      const int d = D[i][j];
      if (d > 0 && d <= kmax) pc[d]++;
    }
  double W = 0.0;
  for (int k = 1; k <= kmax; k++) W += (double)k * pc[k];
  double f1 = 0, f2 = 0;
  if (n > 1) {
    const double tot = (double)(n - 1) * n;
    for (int k = 0; k <= kmax; k++) {
      const long long c = pc[k];
      if (c <= 0) continue;
      if (k != 0 && W) f2 += -std::log(k / W) * (k * (double)c) / (LOG2 * W);
      f1 += -std::log((c * 2.0) / tot) * c * 2.0 / (LOG2 * tot);
    }
  }
  o["I_dist_equ"] = f1;
  o["I_dist_mag"] = f2;

  // ---- 선그래프 (변을 꼭지점으로 보는 그래프)
  const auto& bd = m.bonds();
  std::vector<int> edeg(B, 0);
  for (int i = 0; i < B; i++)
    edeg[i] = (int)m.nbr(bd[i].first).size() +
              (int)m.nbr(bd[i].second).size() - 2;
  std::vector<std::vector<int>> eadj(B, std::vector<int>(B, 0));
  for (int i = 0; i < B; i++)
    for (int j = i + 1; j < B; j++)
      if (bd[i].first == bd[j].first || bd[i].first == bd[j].second ||
          bd[i].second == bd[j].first || bd[i].second == bd[j].second)
        eadj[i][j] = eadj[j][i] = 1;
  std::vector<std::vector<int>> ED(B, std::vector<int>(B, -1));
  for (int s = 0; s < B; s++) {
    ED[s][s] = 0;
    std::vector<int> q{s};
    while (!q.empty()) {
      std::vector<int> nq;
      for (int v : q)
        for (int w = 0; w < B; w++)
          if (eadj[v][w] && ED[s][w] < 0) {
            ED[s][w] = ED[s][v] + 1;
            nq.push_back(w);
          }
      q = nq;
    }
  }

  const long long P2 = kmax >= 2 ? pc[2] : 0;
  double g1 = 0, g2 = 0;
  if (B > 1 && P2 != 0) {
    const double q = (2.0 * P2) / ((double)B * B);
    g1 = ent(q) + ent(1.0 - q);
    g2 = std::log(2.0 * P2) / LOG2;
  }
  o["I_edge_adj_equ"] = g1;
  o["I_edge_adj_mag"] = g2;

  std::map<int, int> ecnt;
  for (int k : edeg) ecnt[k]++;
  double h1 = 0, h2 = 0;
  for (int k = 0; k < B; k++) {
    const int c = ecnt.count(k) ? ecnt[k] : 0;
    if (c <= 0) continue;
    h1 += ent(c / (double)B);
    if (k > 0 && P2 != 0) {
      const double tot = (double)P2 * P2 * 2;    // P2 를 제곱한다 (머리 주석)
      h2 += -std::log(k / tot) * ((c * (double)k) / tot) / LOG2;
    }
  }
  o["I_edge_adj_deg_equ"] = h1;
  o["I_edge_adj_deg_mag"] = h2;

  // Edge_* 와 변거리 히스토그램. Wiener·히스토그램 뒤로는 `d+1` 을 쓴다.
  long long ew = 0, ehw = 0, emti = 0, egut = 0;
  double econ = 0.0;
  std::map<int, int> edh;
  for (int i = 0; i < B; i++)
    for (int j = i + 1; j < B; j++) {
      const int d = ED[i][j];
      if (d < 0) continue;
      ew += d;
      edh[d]++;
      const long long d1 = d + 1;              // 하나 늘린 변거리
      ehw += ((d1 + 1) * d1) / 2;
      emti += (eadj[i][j] + d1) * edeg[j];
      egut += (long long)edeg[i] * edeg[j] * d1;
      if (edeg[i] > 0)
        econ += (eadj[i][j] / std::sqrt((double)edeg[i])) * edeg[j];
    }
  o["Edge_Wiener_index"] = (double)ew;
  o["Edge_Hyper_Wiener_index"] = (double)ehw;
  o["Edge_MTI"] = (double)(emti * 2);
  o["Edge_Gutman_MTI"] = (double)(egut * 2);
  o["Edge_connectivity_index"] = econ;

  double j1 = 0, j2 = 0;
  if (B > 1) {
    const double tot = (double)(B - 1) * B;
    for (int k = 0; k < B; k++) {
      const int c = edh.count(k) ? edh[k] : 0;
      if (c <= 0) continue;
      if (k != 0 && ew)
        j2 += -std::log(k / (double)ew) * (c * (double)k) / (LOG2 * ew);
      j1 += -std::log((c * 2.0) / tot) * c * 2.0 / (LOG2 * tot);
    }
  }
  o["I_edge_dist_equ"] = j1;
  o["I_edge_dist_mag"] = j2;

  Desc dd;
  for (const auto& kv : o) dd.push_back({kv.first, kv.second});
  return dd;
}

}  // namespace gsi
