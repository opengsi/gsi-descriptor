// 원자별 vdW 표면적 (`Areas::a` 중원자 · `Areas::h` 수소) 과 2D_VSA 계열 26개.
//
// **구성**
//   반경 표 두 벌 (공유반경 `COV[Z]`, vdW 반경 `VDW[Z]`)
//   소수성 분류별 합산 (sat · unsat · polar · other)
//   공여자 (면적 + **수소 면적**)
//   수용자
//   chargable / charged
//
//     A_i = 4*pi*Ri^2 - sum_j 2*pi*Ri*(Ri - h_ij)        `Areas::a`
//           h_ij = (Ri^2 - Rj^2 + d^2) / (2d),  d = ri + rj
//     수소는 j 로 한 번에 묶어 nH 배로 뺀다 (Rj = 1.2, rj = 0.23).
//     A_i < 0 이면 0 으로 자른다.
//
// 좌표를 쓰지 않는다 — 연결성과 수소 수만 본다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <vector>

#include "counts.h"
#include "ionize.h"
#include "mol.h"

namespace gsi {

struct Areas {
  std::vector<double> a;   // 중원자 면적
  std::vector<double> h;   // 붙은 수소 전체의 면적 (nH × 수소 하나 면적)
};

Areas areas(const Mol& m);

Desc vsa_descriptors(const Mol& m, const TypeCodes& tc, const IonCtx& ic);

}  // namespace gsi
