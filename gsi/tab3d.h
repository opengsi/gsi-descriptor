// 3D 디스크립터가 쓰는 **원자번호 색인** 상수표 세 벌.
//
// 값은 `tab3d.cpp` 에 있다. 2014 출력과 끝자리까지 맞는 값이니 반올림하거나
// 다른 출처의 값으로 바꾸지 마라.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once

namespace gsi {

constexpr int TAB3D_N = 105;

extern const double MASS3D[TAB3D_N];   // 원자량
extern const double EN3D[TAB3D_N];     // 전기음성도 (Pauling)
extern const double VDW3D[TAB3D_N];    // vdW 반지름

// 색인이 표 밖이면 0 으로 읽는다
inline double tab3d(const double* t, int z) {
  return (z >= 0 && z < TAB3D_N) ? t[z] : 0.0;
}

}  // namespace gsi
