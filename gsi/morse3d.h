// `3D_MoRSE_*` 217개 — 3D-MoRSE 산란 함수.
//
// 설정 `#3D_MORSE 32.0 1.0 1.0` (max · min · step).
//
// **중원자 쌍만** 돌며
//
//     acc[s] += d * sin(s*d) / s * w_i * w_j          (s = 1 .. 31)
//
// `s` 는 **누적 배열의 색인 그대로**다. 교과서의 MoRSE 는
// `Σ w_i w_j sin(sr)/(sr)` 인데 여기서는 `r` 로 나누지 않고 **곱한다** —
// 2014 출력이 이 식과 맞는다.
//
// 라벨은 한 칸 밀려 있다 — 색인 `k` 를 `min + step*k` = `k + 1` 로 찍으므로
// `3D_MoRSE_Un_2.0` 의 실제 `s` 는 **1** 이다. 색인 0 은 `sin(0)/0` 으로
// NaN 이라 내보내지 않고 1 부터 찍는다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "counts.h"
#include "geom3d.h"
#include "mol.h"

namespace gsi {
Desc morse3d_descriptors(const Mol& m, const Geom& g);
}  // namespace gsi
