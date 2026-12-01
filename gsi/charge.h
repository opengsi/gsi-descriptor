// MPEOE 전하 파생 디스크립터 136개.
//
// 2014 출력에 맞추려고 일부러 남긴 비정상 동작
//   * `MPEOE_VSA` 의 수소 면적 몫이 nH 배가 아니라 nH² 배로 들어간다.
//   * `Qmin_O` 에 `Qmax_O` 와 같은 값을 적는다 — 2014 출력에서 산소를 가진
//     레코드 전부 두 값이 같다 (다른 원소는 정상).
//   * `Auto_Moran_*` 에는 Geary c, `Auto_Geary_*` 에는 Moran I 를 적는다.
//     Geary c 는 음수가 될 수 없는데 2014 출력의 `Auto_Geary` 는 음수가
//     나온다 (n-펜테인 lag1 = -1.051828). 전 레코드가 바뀐 채로 맞는다.
//
// 누적 순서가 결과를 바꾸는 자리가 있다 — Moran/Geary 가 분산이 **정확히
// 0** 인지로 분기해서, 보정 합산을 쓰면 2014 레코드 14개가 어긋난다.
// 여기서는 앞에서부터 단순 합으로 누적한다 — 2014 출력이 이 합이다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <vector>

#include "counts.h"
#include "mol.h"
#include "mpeoe.h"

namespace gsi {

// Moreau-Broto 자기상관. `{lag}{종류}` 를 평평한 구조로 돌려준다.
struct AutoCorr {
  std::vector<double> tot, avg, abso, pp, nn, pn;   // 색인 = lag
};
AutoCorr autocorr(const std::vector<double>& q,
                  const std::vector<std::vector<int>>& D, int maxlag = 10);

struct MoranGeary {
  std::vector<double> moran, geary;                 // 색인 = lag
};
MoranGeary moran_geary(const std::vector<double>& q,
                       const std::vector<std::vector<int>>& D,
                       int maxlag = 10);

// Burden 행렬. 바탕 0.001 · 말단 결합 0.010 · 방향족 0.15 ·
// 그 밖은 결합차수 x 0.1. 대각은 `diag`(중원자 순번) 다.
std::vector<std::vector<double>> burden(const Mol& m,
                                        const std::vector<double>& diag);

// 대칭 행렬의 고유값 (순환 Jacobi). 오름차순으로 돌려준다.
std::vector<double> jacobi(std::vector<std::vector<double>> a,
                           int sweeps = 60, double tol = 1e-14);

// 중원자만 쓰는 위상거리 (자기상관용). 색인은 중원자 순번(`hpos`) 이다.
std::vector<std::vector<int>> heavy_dist(const Mol& m);

Desc charge_descriptors(const Mol& m, const TypeCodes& tc);

}  // namespace gsi
