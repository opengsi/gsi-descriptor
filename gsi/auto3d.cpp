// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "auto3d.h"

#include <cstdio>

namespace gsi {

namespace {
constexpr int NBIN = 11;        // (int)(cfg_max / cfg_step)
constexpr double STEP = 1.0;

// 세는 쌍의 종류
enum Mode { HEAVY, ALL, MIXED, NOT_HH };

std::vector<double> accumulate(const Geom& g, const std::vector<double>& w,
                               Mode mode) {
  std::vector<double> acc(NBIN, 0.0);
  const int n = g.n();
  for (int i = 0; i < n; i++) {
    const bool hi = g.hidx(i) >= 0;
    if (mode == HEAVY && !hi) continue;
    for (int j = i + 1; j < n; j++) {
      const bool hj = g.hidx(j) >= 0;
      if (mode == HEAVY && !hj) continue;
      if (mode == MIXED && hi == hj) continue;
      if (mode == NOT_HH && !hi && !hj) continue;
      const double d = g.d(i, j);
      if (d < NBIN * STEP) acc[(int)(d / STEP)] += w[i] * w[j];
    }
  }
  return acc;
}
}  // namespace

Desc auto3d_descriptors(const Mol& m, const Geom& g) {
  const W3D w = weights3d(g, m);
  Desc out;
  char nm[64];
  for (int k = 0; k < 7; k++) {
    // `H_Charge` 는 중원자쌍·수소쌍을 모두 빼 **혼합쌍만** 센다.
    // `H_Estate` 는 수소쌍만 뺀다 (머리 주석 참고).
    const Mode hm = (k == 2) ? MIXED : (k == 6) ? NOT_HH : ALL;
    const char* pre[2] = {"", "H_"};
    const Mode md[2] = {HEAVY, hm};
    const std::vector<double>* vec[2] = {&w.heavy[k], &w.all[k]};
    for (int h = 0; h < 2; h++) {
      const auto acc = accumulate(g, *vec[h], md[h]);
      for (int b = 0; b < NBIN; b++) {
        std::snprintf(nm, sizeof nm, "3D_AUTO_%s%s_%.1f-%.1f", pre[h],
                      W3D_NAMES[k], b * STEP, (b + 1) * STEP);
        out.push_back({nm, acc[b]});
      }
    }
  }
  return out;
}

}  // namespace gsi
