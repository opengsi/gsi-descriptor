// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "shape.h"

#include <cmath>
#include <cstdio>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "charge.h"

namespace gsi {

namespace {

const double LOG2 = std::log(2.0);
const double INF = std::numeric_limits<double>::infinity();

// Kier alpha 표. 표에 없는 원소는 -10000 (출력 공백 처리).
double alpha_fix(const std::string& e, bool* found) {
  static const std::map<std::string, double> T = {
      {"Al", 0.69},   {"As", 0.58}, {"B", 0.052}, {"Be", 0.4416},
      {"Br", 0.48},   {"Cl", 0.29}, {"F", -0.07}, {"Ga", 0.56},
      {"Ge", 0.56},   {"I", 0.73},  {"Sb", 0.83}, {"Se", 0.52},
      {"Si", 0.53},   {"Te", 0.78}};
  auto it = T.find(e);
  *found = it != T.end();
  return *found ? it->second : -10000.0;
}

// 결합 차수로 갈리는 원소: (삼중, 단일, 이중). O 는 삼중 분기로 못 간다.
double kier_alpha(const std::string& el, int ndouble, int ntriple) {
  struct Hyb { double tri, sin, dou; bool has_tri; };
  static const std::map<std::string, Hyb> H = {
      {"C", {-0.22, 0.0, -0.13, true}},
      {"N", {-0.29, -0.04, -0.20, true}},
      {"O", {0.0, -0.04, -0.20, false}},
      {"P", {0.20, 0.43, 0.30, true}},
      {"S", {0.15, 0.35, 0.22, true}}};
  auto it = H.find(el);
  if (it != H.end()) {
    if (ntriple != 0 && it->second.has_tri) return it->second.tri;
    return ndouble == 0 ? it->second.sin : it->second.dou;
  }
  bool f;
  return alpha_fix(el, &f);
}

long long binom(int n, int k) {
  if (n < k) return 0;
  long long r = 1;
  for (int i = 0; i < k; i++) r = r * (n - i) / (i + 1);
  return r;
}

// VS_0k = (길이 k 인 **단순경로**(방향 포함) 끝 원자 차수의 합) / 2.
// 방문 표시(`seen`) 로 자기회피만 보장한다 — 고리를 닫는 경로
// (사이클로프로페인의 1-2-3)는 그대로 센다.
void vs_walk(const Mol& m, int v, int k, int kmax, std::set<int>& seen,
             std::vector<long long>& acc) {
  if (k >= kmax) return;
  for (int w : m.nbr(v)) {
    if (seen.count(w)) continue;
    seen.insert(w);
    acc[k + 1] += (long long)m.nbr(w).size();
    vs_walk(m, w, k + 1, kmax, seen, acc);
    seen.erase(w);
  }
}

std::vector<long long> vs_counts(const Mol& m, int kmax) {
  std::vector<long long> acc(kmax + 1, 0);
  for (int a : m.heavy()) {
    acc[0] += (long long)m.nbr(a).size();
    std::set<int> seen{a};
    vs_walk(m, a, 0, kmax, seen, acc);
  }
  for (long long& x : acc) x /= 2;
  return acc;
}

// MWC_0k = (A^(k+1) 전체 원소 합) / 2 — 중첩 이웃 루프
std::vector<long long> mwc_counts(const Mol& m, int kmax) {
  const auto& hv = m.heavy();
  const int n = (int)hv.size();
  std::map<int, int> pos;
  for (int i = 0; i < n; i++) pos[hv[i]] = i;
  std::vector<double> v(n, 1.0);
  std::vector<long long> out(kmax + 1, 0);
  for (int k = 1; k <= kmax + 1; k++) {
    std::vector<double> nv(n, 0.0);
    for (int i = 0; i < n; i++) {
      double s = 0.0;
      for (int w : m.nbr(hv[i])) s += v[pos[w]];
      nv[i] = s;
    }
    v = nv;
    if (k - 1 <= kmax) {
      double t = 0.0;
      for (double x : v) t += x;
      out[k - 1] = (long long)t / 2;         // int() 절단 후 정수 나눗셈
    }
  }
  return out;
}

}  // namespace

Desc shape_descriptors(const Mol& m) {
  const auto& hv = m.heavy();
  const int n = (int)hv.size();
  const auto D = heavy_dist(m);
  std::vector<int> deg(n, 0);
  for (int i = 0; i < n; i++) deg[i] = (int)m.nbr(hv[i]).size();
  std::map<std::string, double> o;
  char nm[64];

  // ---- 위상거리별 쌍 수 = SC_0k_path
  std::vector<long long> pc(11, 0);
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++) {
      const int d = D[i][j];
      if (d > 0 && d <= 10) pc[d]++;
    }
  o["SC_00"] = (double)n;
  o["SC_01"] = (double)pc[1];
  o["SC_02"] = (double)pc[2];
  for (int k = 3; k <= 10; k++) {
    std::snprintf(nm, sizeof nm, "SC_%02d_path", k);
    o[nm] = (double)pc[k];
  }

  // ---- 클러스터(별) 부분그래프 수
  long long c3 = 0, c4 = 0;
  for (int i = 0; i < n; i++) {
    c3 += binom(deg[i], 3);
    c4 += binom(deg[i], 4);
  }
  o["SC_03_cluster"] = (double)c3;
  o["SC_04_cluster"] = (double)c4;
  long long npc = 0;
  {
    std::set<std::set<std::pair<int, int>>> seen;
    auto edge = [](int a, int b) {
      return std::make_pair(a < b ? a : b, a < b ? b : a);
    };
    for (int c : hv) {
      const std::vector<int>& nb = m.nbr(c);
      const int d = (int)nb.size();
      if (d < 3) continue;
      for (int i = 0; i < d; i++)
        for (int j = i + 1; j < d; j++)
          for (int k = j + 1; k < d; k++) {
            const int tri[3] = {nb[i], nb[j], nb[k]};
            for (int t = 0; t < 3; t++)
              for (int x : m.nbr(tri[t])) {
                if (x == c || x == tri[0] || x == tri[1] || x == tri[2])
                  continue;
                std::set<std::pair<int, int>> key = {
                    edge(c, tri[0]), edge(c, tri[1]), edge(c, tri[2]),
                    edge(tri[t], x)};
                if (seen.insert(key).second) npc++;
              }
          }
    }
  }
  o["SC_04_path_cluster"] = (double)npc;

  // ---- VS · 걸음 계수 · Path_walk
  int nX = 0;
  for (int i = 0; i < n; i++)
    if (deg[i] == 0) nX++;
  const int A = n - nX;
  std::vector<long long> vs(6, 0), mwc(6, 0);
  if (A >= 1) {                     // A < 1 이면 VS·MWC 는 모두 0
    vs = vs_counts(m, 5);
    mwc = mwc_counts(m, 5);
  }
  for (int k = 0; k < 6; k++) {
    std::snprintf(nm, sizeof nm, "VS_%02d", k);
    o[nm] = (double)vs[k];
  }
  for (int k = 2; k < 6; k++) {
    std::snprintf(nm, sizeof nm, "Molecular_walk_count_%02d", k);
    o[nm] = (double)mwc[k];
  }
  // MWC 가 0 이면 직전 값을 그대로 다시 찍는다 — 2014 출력이 그렇다
  double prev = 0.0;
  for (int k = 2; k < 6; k++) {
    std::snprintf(nm, sizeof nm, "Path_walk_%02d", k);
    if (mwc[k] == 0) {
      o[nm] = prev;
    } else {
      prev = (pc[k] / (double)mwc[k]) / (double)n;
      o[nm] = prev;
    }
  }

  // ---- Kier alpha
  double alpha = 0.0;
  if (n != 1)
    for (int i = 0; i < n; i++) {
      if (deg[i] <= 0) continue;
      const int a = hv[i];
      int nd = 0, nt = 0;
      for (int b : m.nbr(a)) {
        const int ord = m.order(a, b);
        if (ord == 2) nd++;
        if (ord == 3) nt++;
      }
      alpha += kier_alpha(m.els()[a], nd, nt);
    }

  int R3 = 0, R4 = 0;
  for (const auto& rg : m.rings()) {
    const int sz = (int)rg.size();
    if (sz == 3) R3++;
    if (sz == 4) R4++;
  }
  const double P1 = (double)pc[1];
  const double P2 = (double)(pc[2] + 3 * R3);
  const double P3 = (double)(pc[3] + 4 * R4);

  double k1 = 0, k2 = 0, k3 = 0, k1a = 0, k2a = 0, k3a = 0;
  if (A == 1) {
    k1 = k1a = 1.0;
  } else if (A >= 2) {
    const double aa = A + alpha;
    k1 = P1 ? (A - 1.0) * A * (A - 1.0) / (P1 * P1) : INF;
    k1a = (P1 + alpha) ? (aa - 1.0) * aa * (aa - 1.0) /
                             ((P1 + alpha) * (P1 + alpha))
                       : INF;
    if (A == 2) {
      k1 = P1 ? 2.0 / (P1 * P1) : INF;
      k2 = k2a = 1.0;
      k3 = k3a = 1.45;
    } else {
      if (A == 3) k1 = P1 ? 12.0 / (P1 * P1) : INF;
      else if (A == 4) k1 = P1 ? 36.0 / (P1 * P1) : INF;
      k2 = P2 ? (A - 1.0) * (A - 2.0) * (A - 2.0) / (P2 * P2) : INF;
      k2a = (P2 + alpha) ? (aa - 1.0) * (aa - 2.0) * (aa - 2.0) /
                               ((P2 + alpha) * (P2 + alpha))
                         : INF;
      if (A == 3) {
        k3 = k3a = 2.0;
      } else if (A == 4) {
        k3 = k3a = 3.378;
      } else if (P3 == 0) {
        k3 = k3a = 0.0;
      } else if (A % 2 == 1) {
        k3 = (A - 1.0) * (A - 3.0) * (A - 3.0) / (P3 * P3);
        k3a = (aa - 1.0) * (aa - 3.0) * (aa - 3.0) /
              ((P3 + alpha) * (P3 + alpha));
      } else {
        k3 = (A - 2.0) * (A - 2.0) * (A - 3.0) / (P3 * P3);
        k3a = (aa - 3.0) * (aa - 2.0) * (aa - 2.0) /
              ((P3 + alpha) * (P3 + alpha));
      }
    }
  }
  o["Kier_shape_01"] = k1;
  o["Kier_shape_02"] = k2;
  o["Kier_shape_03"] = k3;
  o["Kier_alpha_01"] = k1a;
  o["Kier_alpha_02"] = k2a;
  o["Kier_alpha_03"] = k3a;
  o["Kier_flexibility"] = n ? k2a * k1a / (double)n : 0.0;

  // ---- Kier 대칭 지수: 차수 분포의 정보량. **차수 0 은 빼고 센다**
  std::map<int, int> cnt;
  for (int i = 0; i < n; i++) cnt[deg[i]]++;
  double sym = 0.0;
  if (n > 1)
    for (int d = 1; d < n; d++) {
      const int c = cnt.count(d) ? cnt[d] : 0;
      if (c > 0) sym -= std::log(c / (double)n) * c / LOG2;
    }
  o["Kier_symmetry_index"] = sym;
  o["Kier_steric_descriptor"] = 2.0 * k1a - sym - k3a;

  // ---- 거리 복잡도: 행별 거리 분포의 정보량을 Wiener 로 정규화
  double W = 0.0;
  for (int i = 0; i < n; i++)
    for (int j = i + 1; j < n; j++)
      if (D[i][j] > 0) W += D[i][j];
  double gdc = 0.0;
  if (W) {
    for (int i = 0; i < n; i++) {
      double si = 0.0;
      for (int j = 0; j < n; j++)
        if (D[i][j] > 0) si += D[i][j];
      if (si <= 0) continue;
      std::map<int, int> rc;
      for (int j = 0; j < n; j++)
        if (D[i][j] >= 0) rc[D[i][j]]++;
      double t = 0.0;
      for (int d = 1; d < n; d++) {
        const int c = rc.count(d) ? rc[d] : 0;
        if (c > 0) t += std::log(si / d) * ((c * (double)d) / si) / LOG2;
      }
      gdc += si * t / (2.0 * W);
    }
  }
  o["Graph_distance_complexity"] = gdc;

  Desc dd;
  for (const auto& kv : o) dd.push_back({kv.first, kv.second});
  return dd;
}

}  // namespace gsi
