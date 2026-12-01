// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "galvez.h"

#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include "charge.h"

namespace gsi {

namespace {
double chi_of(const std::string& e) {
  static const std::map<std::string, double> CHI = {
      {"H", 2.20}, {"B", 2.04},  {"C", 2.55},  {"N", 3.04}, {"O", 3.44},
      {"F", 3.98}, {"Si", 1.90}, {"P", 2.19},  {"S", 2.58}, {"Cl", 3.16},
      {"Se", 2.55}, {"Br", 2.96}, {"I", 2.66}};
  auto it = CHI.find(e);
  return it == CHI.end() ? 2.55 : it->second;
}
}  // namespace

Desc galvez_descriptors(const Mol& m) {
  const int MAXK = 10;
  const auto D = heavy_dist(m);
  const auto& hv = m.heavy();
  const int n = (int)hv.size();
  std::map<int, int> pos;
  for (int k = 0; k < n; k++) pos[hv[k]] = k;

  std::vector<std::vector<int>> A(n, std::vector<int>(n, 0));
  std::vector<int> deg(n, 0);
  for (const auto& b : m.bonds()) {
    auto ia = pos.find(b.first), ib = pos.find(b.second);
    if (ia == pos.end() || ib == pos.end()) continue;   // 수소 결합은 뺀다
    A[ia->second][ib->second] = A[ib->second][ia->second] = 1;
    deg[ia->second]++;
    deg[ib->second]++;
  }
  std::vector<std::vector<double>> Ds(n, std::vector<double>(n, 0.0));
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      if (i != j && D[i][j] > 0) Ds[i][j] = 1.0 / (D[i][j] * (double)D[i][j]);

  std::map<std::string, double> o;
  for (int vpass = 0; vpass < 2; vpass++) {
    const bool valence = vpass == 1;
    std::vector<std::vector<double>> M(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; i++)
      for (int k = 0; k < n; k++)
        if (A[i][k])
          for (int j = 0; j < n; j++) M[i][j] += Ds[k][j];
    std::vector<std::vector<double>> CT(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; i++)
      for (int j = 0; j < n; j++) CT[i][j] = M[i][j] - M[j][i];
    if (valence)
      for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
          if (i != j)
            CT[i][j] += (chi_of(m.els()[hv[i]]) - chi_of(m.els()[hv[j]])) *
                        Ds[i][j];

    std::vector<double> G(MAXK + 1, 0.0);
    for (int i = 0; i < n; i++) G[0] += deg[i];
    for (int i = 0; i < n; i++)
      for (int j = i + 1; j < n; j++) {
        const int d = D[i][j];
        if (d >= 1 && d <= MAXK) G[d] += std::fabs(CT[i][j]);
      }
    char nm[64];
    for (int k = 0; k <= MAXK; k++) {
      std::snprintf(nm, sizeof nm, "%s%02d",
                    valence ? "Valence_charge_index_" : "Charge_index_", k);
      o[nm] = G[k];
    }
    if (!valence) {
      const double div = n > 1 ? (double)(n - 1) : 1.0;
      for (int k = 0; k <= MAXK; k++) {
        // `Valence_bound` 도 실측은 비valence J_k 와 같다
        std::snprintf(nm, sizeof nm, "Bound_charge_index_%02d", k);
        o[nm] = G[k] / div;
        std::snprintf(nm, sizeof nm, "Valence_bound_charge_index_%02d", k);
        o[nm] = G[k] / div;
      }
      double g = 0.0;
      for (int k = 1; k <= 5; k++) g += G[k] / div;   // k<=5 로 끊는다
      o["Global_topological_charge_index"] = g;
      // 이름은 algebraic 이지만 실측은 G_1 의 절반이다
      o["Charge_transfer_index_algebraic"] = G[1] / 2.0;
    }
  }
  Desc d;
  for (const auto& kv : o) d.push_back({kv.first, kv.second});
  return d;
}

}  // namespace gsi
