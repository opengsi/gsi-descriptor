// Salmon 그룹 가법 생성열 표. 본문은 `salmon_table.cpp`.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once

namespace gsi {
namespace salmon_table {

// 원자 하나의 그룹 기여. 표에 없으면 NAN 이다.
double atom_delta(int z, int code, int prod, int type_code, int salmon_aux);
// 고리 하나의 보정. 해당 없으면 0.0. 황 계수가 없다.
double ring_delta(int sz, int n_C, int n_CO, int n_N, int n_O, int n_arCC,
                  int n_sing, int n_sing2d, int n_dblCC, int n_other);

}  // namespace salmon_table
}  // namespace gsi
