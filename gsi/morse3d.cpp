// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "morse3d.h"

#include <cmath>
#include <cstdio>

namespace gsi {

namespace {
constexpr double SMIN = 1.0, SSTEP = 1.0;
constexpr int NS = 31;          // (int)((max - min) / step)
}  // namespace

Desc morse3d_descriptors(const Mol& m, const Geom& g) {
  const W3D w = weights3d(g, m);
  const auto& hv = g.heavy();
  const int nh = (int)hv.size();
  Desc out;
  char nm[64];
  for (int k = 0; k < 7; k++) {
    const auto& vec = w.heavy[k];
    std::vector<double> acc(NS + 1, 0.0);
    for (int a = 0; a < nh; a++)
      for (int b = a + 1; b < nh; b++) {
        const double d = g.d(hv[a], hv[b]);
        const double p = vec[hv[a]] * vec[hv[b]];
        for (int s = 1; s <= NS; s++) acc[s] += d * std::sin(d * s) / s * p;
      }
    for (int s = 1; s <= NS; s++) {
      std::snprintf(nm, sizeof nm, "3D_MoRSE_%s_%.1f", W3D_NAMES[k],
                    SMIN + SSTEP * s);
      out.push_back({nm, acc[s]});
    }
  }
  return out;
}

}  // namespace gsi
