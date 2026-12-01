// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "topo.h"

#include <cmath>
#include <map>
#include <string>
#include <vector>

#include "charge.h"
#include "estate.h"

namespace gsi {

Desc topo_descriptors(const Mol& m) {
  const auto& hv = m.heavy();
  const int n = (int)hv.size();
  const auto D = heavy_dist(m);
  std::map<int, int> pos;
  for (int k = 0; k < n; k++) pos[hv[k]] = k;
  std::vector<double> deg(n, 0.0);
  for (int i = 0; i < n; i++) deg[i] = (double)m.nbr(hv[i]).size();
  std::map<std::string, double> o;

  // 거리 합 · 편심도 (연결 안 된 짝은 건너뛴다)
  std::vector<double> s(n, 0.0), ecc(n, 0.0);
  double W = 0, HW = 0, HAR = 0, SQ = 0;
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) {
      if (i == j) continue;
      const int d = D[i][j];
      if (d < 0) continue;
      s[i] += d;
      if (d > ecc[i]) ecc[i] = d;
      if (i < j) {
        W += d;
        HW += d + (double)d * d;
        HAR += 1.0 / d;
        SQ += (double)d * d;
      }
    }
  o["Wiener_index"] = W;
  o["Hyper_Wiener_index"] = HW / 2.0;
  o["Harary_index"] = HAR;
  o["Rouvray_index"] = 2.0 * W;
  const double npair = n * (n - 1) / 2.0;
  o["Mean_square_distance_index"] = npair ? std::sqrt(SQ / npair) : 0.0;

  // ---- 차수 기반
  double z1 = 0.0;
  for (double x : deg) z1 += x * x;
  o["1st_Zagreb"] = z1;
  double z2 = 0.0, plat = 0.0;
  for (const auto& b : m.bonds()) {
    if (!pos.count(b.first) || !pos.count(b.second)) continue;
    const double da = (double)m.nbr(b.first).size();
    const double db = (double)m.nbr(b.second).size();
    z2 += da * db;
    plat += da + db - 2;
  }
  o["2nd_Zagreb"] = z2;
  o["Platt_number"] = plat;
  o["Quadratic_index"] = n ? 3.0 - 2.0 * n + z1 / 2.0 : 0.0;
  // 결합이 없는 원자는 세지 않는다 (CH4 = rec41 이 기준 0 이다)
  double pog = 0.0;
  for (int a : hv)
    if (!m.nbr(a).empty())
      pog += zval(m.els()[a]) / (double)period(znum(m.els()[a]));
  o["Pogliani_index"] = pog;

  // ---- Narumi 세 종류
  if (n) {
    double sd = 0.0, p = 1.0, inv = 0.0;
    bool ok = true;
    for (double x : deg) {
      sd += x;
      p *= x;
      if (x) inv += 1.0 / x;
      if (x <= 0) ok = false;
    }
    o["Narumi_ATI"] = sd / n;
    o["Narumi_GTI"] = p > 0 ? std::pow(p, 1.0 / n) : 0.0;
    o["Narumi_HTI"] = inv ? n / inv : 0.0;
    o["Total_structure_connectivity_index"] = ok ? 1.0 / std::sqrt(p) : 0.0;
  } else {
    o["Narumi_ATI"] = o["Narumi_GTI"] = o["Narumi_HTI"] = 0.0;
    o["Total_structure_connectivity_index"] = 0.0;
  }

  // ---- Schultz 계열
  double mti_p = 0.0;
  for (int i = 0; i < n; i++) mti_p += deg[i] * s[i];
  o["2_MTI_prime"] = mti_p;
  o["2_MTI"] = z1 + mti_p;
  double g = 0.0;
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++)
      if (D[i][j] >= 0) g += deg[i] * deg[j] * D[i][j];
  o["Gutman_MTI"] = 2.0 * g;

  // ---- 편심도 계열
  double eci = 0.0, ea = 0.0;
  for (int i = 0; i < n; i++) {
    eci += deg[i] * ecc[i];
    if (ecc[i] <= 0) continue;
    double nbsum = 0.0;
    for (int x : m.nbr(hv[i])) nbsum += (double)m.nbr(x).size();
    ea += nbsum / ecc[i];
  }
  o["Eccentric_connectivity_index"] = eci;
  o["Eccentric_adjacency_index"] = ea;

  // ---- 거리행렬 통계
  if (n) {
    double smin = s[0], ssum = 0.0;
    for (int i = 0; i < n; i++) {
      if (s[i] < smin) smin = s[i];
      ssum += s[i];
    }
    const double smean = ssum / n;
    double cen = 0.0, mdd = 0.0;
    for (int i = 0; i < n; i++) {
      cen += s[i] - smin;
      mdd += std::fabs(s[i] - smean);
    }
    o["Unipolarity_distance_matrix"] = smin;
    o["Centralization_distance_matrix"] = cen;
    o["Mean_distance_degree_deviation"] = mdd / n;
  } else {
    o["Unipolarity_distance_matrix"] = 0.0;
    o["Centralization_distance_matrix"] = 0.0;
    o["Mean_distance_degree_deviation"] = 0.0;
  }

  // ---- Xu 지수
  double a1 = 0.0, a2 = 0.0;
  for (int i = 0; i < n; i++) {
    a1 += deg[i] * s[i] * s[i];
    a2 += deg[i] * s[i];
  }
  o["Xu"] = a2 > 0 ? std::sqrt((double)n) * std::log10(a1 / a2) : 0.0;

  // 분지 지수 — 차수 3 이상인 원자의 (차수 - 2) 합
  double ram = 0.0;
  for (double x : deg)
    if (x > 2) ram += x - 2.0;
  o["Ramification_index"] = ram;

  // ---- 그래프 거리 통계
  //   Petitjean = (diameter - radius) / radius
  //   distance_index = sum_k f_k^2,  f_k = 거리 k 인 쌍의 수
  //   vertex_complexity = (1/n) sum_i H_i,  H_i 는 거리 분포(**d=0 포함**)의
  //       섀넌 엔트로피(bit)
  if (n) {
    double dia = ecc[0], rad = ecc[0];
    for (int i = 0; i < n; i++) {
      if (ecc[i] > dia) dia = ecc[i];
      if (ecc[i] < rad) rad = ecc[i];
    }
    o["Graph_diameter"] = dia;
    o["Graph_radius"] = rad;
    o["Graph_Petitjean"] = rad ? (dia - rad) / rad : 0.0;
    std::map<int, int> fk;
    for (int i = 0; i < n; i++)
      for (int j = i + 1; j < n; j++)
        if (D[i][j] > 0) fk[D[i][j]]++;
    double di = 0.0;
    for (const auto& kv : fk) di += (double)kv.second * kv.second;
    o["Graph_distance_index"] = di;
    double hsum = 0.0;
    for (int i = 0; i < n; i++) {
      std::map<int, int> cnt;
      for (int j = 0; j < n; j++) {
        const int d = i == j ? 0 : D[i][j];
        if (d < 0) continue;
        cnt[d]++;
      }
      int tt = 0;
      for (const auto& kv : cnt) tt += kv.second;
      double h = 0.0;
      for (const auto& kv : cnt) {
        const double pp = kv.second / (double)tt;
        h -= pp * (std::log(pp) / std::log(2.0));
      }
      hsum += h;
    }
    o["Graph_vertex_complexity"] = hsum / n;
  } else {
    for (const char* k : {"Graph_diameter", "Graph_radius", "Graph_Petitjean",
                          "Graph_distance_index", "Graph_vertex_complexity"})
      o[k] = 0.0;
  }

  // ---- 세 개 다 **교과서 정의가 아니라 2014 출력에 맞춘 식**이다.
  // Superpendentic: 원래 정의는 각 원자에서 모든 말단 원자까지 거리의
  //   **곱** 이다. 2014 출력은 **마지막 원자(j = n-1)** 한 개만 본 값이다 —
  //   그 원자가 말단이면 거리, 아니면 1. 다른 말단이 하나라도 있어야
  //   더한다 (펜테인 11 · rec30 10 · rec36 9 · N2 2).
  std::vector<int> pend;
  for (int i = 0; i < n; i++)
    if (deg[i] == 1.0) pend.push_back(i);
  const int last = n - 1;
  double tot = 0.0;
  for (int i = 0; i < n; i++) {
    bool any_other = false;
    for (int j : pend)
      if (j != i) { any_other = true; break; }
    if (!any_other) continue;
    double v = 1.0;
    if (last != i && n && deg[last] == 1.0 && D[i][last] >= 0)
      v = (double)D[i][last];
    tot += v;
  }
  o["Superpendentic_index"] = std::sqrt(tot);

  // Dispersion / Variation: 의도는 행마다 Σd² 를 구해 그 최솟값이지만,
  //   2014 출력은 누적합을 행마다 되돌리지 않은 값이다. 누적이 단조증가하므로
  //   min 은 항상 i == 0 의 값이다. `run` 을 행마다 0 으로 두지 않는 이유다.
  long long run = 0;
  double best = 100000.0;
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      const int d = D[i][j];
      if (d > 0) run += (long long)d * d;
    }
    if ((double)run < best) best = (double)run;
  }
  o["Dispersion_distance_matrix"] = n ? best / n : 0.0;
  long long var = 0;
  for (int i = 0; i < n; i++)
    if ((double)var < s[i] - best) var = (long long)(s[i] - best);
  o["Variation_distance_matrix"] = (double)var;

  Desc d;
  for (const auto& kv : o) d.push_back({kv.first, kv.second});
  return d;
}

}  // namespace gsi
