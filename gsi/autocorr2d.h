// 가중치별 2D 자기상관 215개 (`Auto_*`). 가중치는 다섯 가지다 —
// vdW 반경 · 전기음성도 · 질량 · E-state · 편극률. (MPEOE 전하 쪽은
// `charge.cpp` 가 따로 찍는다.)
//
// 세 가지 다 lag0 = sum w_i^2 로 역산해 확인했다 (벤젠 6C, 에탄올 2C+O).
// 질량표의 Cl·S 는 흔히 쓰는 35.4527 / 32.066 이 **아니다**.
//
// 편극률은 Miller 원자 편극률이고, 탄소 분기의 1.896 은 **고리 등급
// 1~5 인 고리 두 개 이상에 속한 탄소** 에 준다 — 22 레코드의 잔차가 전부 `1.896^2 - 1.352^2` 의 정수배라
// 전수 탐색으로 특정했다.
//
// 2014 출력에 맞춰 따르는 비표준 규칙
//   * `Auto_*_E_state` 에는 E-state 가 아니라 **vdW 반경** 자기상관을 찍는다.
//     2014 출력에서 같은 레코드의 `_VDW_radius` 와 전부 바이트 단위로 같다.
//     `_average` 만 진짜 E-state 다.
//   * `Auto_Moran_*` 에는 표준 Geary c(d) 를, `Auto_Geary_*` 에는 표준
//     Moran I(d) 를 찍는다. 2014 출력의 `Auto_Geary` 가 음수를 내는 것이
//     단서다 (Geary 는 정의상 음수가 될 수 없다).
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <vector>

#include "atomtype.h"
#include "counts.h"
#include "mol.h"

namespace gsi {

// 원자별 편극률 (`m.heavy()` 순서). BCUT 대각도 이 값을 쓴다.
std::vector<double> polarizability_weights(const Mol& m, const TypeCodes& tc);

Desc autocorr2d_descriptors(const Mol& m, const TypeCodes& tc);
}
