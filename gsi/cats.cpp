// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "cats.h"

#include <cstdio>
#include <string>
#include <vector>

#include "charge.h"

namespace gsi {

namespace {

enum { HYD = 0, ARO = 1, DON = 2, ACC = 3, POS = 4, NEG = 5 };
const char* TNAME[6] = {"Hyd", "Aro", "Don", "Acc", "Pos", "Neg"};

// 2014 출력에 있는 21 쌍 (이름 순서 그대로)
const int PAIRS[21][2] = {
    {HYD, HYD}, {HYD, ARO}, {HYD, DON}, {HYD, ACC}, {HYD, POS}, {HYD, NEG},
    {ARO, ARO}, {ARO, DON}, {ARO, ACC}, {ARO, POS}, {ARO, NEG},
    {DON, DON}, {DON, ACC}, {DON, POS}, {DON, NEG},
    {ACC, ACC}, {ACC, POS}, {ACC, NEG},
    {POS, POS}, {POS, NEG}, {NEG, NEG}};

}  // namespace

Desc cats_descriptors(const Mol& m, const TypeCodes& tc, const IonCtx& ic) {
  const int MAXD = 10;
  const auto D = heavy_dist(m);
  const auto& hv = m.heavy();
  const int n = (int)hv.size();

  // 원자별 타입 비트
  std::vector<unsigned> tp(n, 0);
  for (int k = 0; k < n; k++) {
    const int a = hv[k];
    unsigned t = 0;
    if (m.arclass(a) >= 1 || m.auxclass(a) == 1) t |= 1u << ARO;
    const int hb = hb_code(m, a, tc, ic);
    if (hb == 1 || hb == 3) t |= 1u << DON;
    if (hb == 2 || hb == 3) t |= 1u << ACC;
    const int hy = hydrophobic_code(m, a, tc, ic);
    if (hy == 1 || hy == 2) t |= 1u << HYD;
    const int code = ic.code[a];
    // 홀/짝은 부호 있는 `x % 2` 로 가른다 (음수 코드도 홀수면 Pos)
    if (code) t |= 1u << (code % 2 ? POS : NEG);
    tp[k] = t;
  }

  long long cnt[21][MAXD + 1];
  for (int p = 0; p < 21; p++)
    for (int d = 0; d <= MAXD; d++) cnt[p][d] = 0;
  for (int i = 0; i < n; i++)
    for (int j = i; j < n; j++) {
      const int d = D[i][j];
      if (d < 0 || d > MAXD) continue;
      const unsigned ti = tp[i], tj = tp[j];
      for (int p = 0; p < 21; p++) {
        const unsigned bx = 1u << PAIRS[p][0], by = 1u << PAIRS[p][1];
        if (PAIRS[p][0] == PAIRS[p][1]) {
          if ((ti & bx) && (tj & by)) cnt[p][d]++;
        } else {
          if ((ti & bx) && (tj & by)) cnt[p][d]++;
          if ((ti & by) && (tj & bx)) cnt[p][d]++;
        }
      }
    }

  Desc o;
  char nm[64];
  for (int p = 0; p < 21; p++)
    for (int d = 0; d <= MAXD; d++) {
      const long long v = cnt[p][d];
      std::snprintf(nm, sizeof nm, "CATS_%s_%s_%02d", TNAME[PAIRS[p][0]],
                    TNAME[PAIRS[p][1]], d);
      o.push_back({nm, (double)v});
      std::snprintf(nm, sizeof nm, "CATS_binary_%s_%s_%02d",
                    TNAME[PAIRS[p][0]], TNAME[PAIRS[p][1]], d);
      o.push_back({nm, v ? 1.0 : 0.0});
    }
  return o;
}

}  // namespace gsi
