// Salmon 표가 Benson 쪽으로 새는 값. 본문은 `salmon_stray_table.cpp`.
//
// Salmon 표의 그룹 가운데 30곳은 2014 출력에서 `HOF_Salmon` 이 아니라
// **Benson 쪽 합** 에 더해진다. `HOF_Benson` 은 그보다 먼저 찍혀 영향이
// 없지만, `Detonation_*` 는 이 값이 더해진 Benson 합을 쓴다. 이 표는 그
// 기여만 담는다 — 구조는 `salmon_table.cpp` 와 같고 값만 다르다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once

namespace gsi {
namespace salmon_stray_table {

// 원자 하나가 Benson 쪽 합에 더하는 값. 해당 없으면 NAN.
double atom_delta(int z, int code, int prod, int type_code, int salmon_aux);
// 고리 하나가 Benson 쪽 합에 더하는 값. 해당 없으면 0.0.
double ring_delta(int sz, int n_C, int n_CO, int n_N, int n_O, int n_arCC,
                  int n_sing, int n_sing2d, int n_dblCC, int n_other);

}  // namespace salmon_stray_table
}  // namespace gsi
