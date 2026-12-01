// 고전 위상 지수 32개. 인접행렬·거리행렬과 차수만 쓴다.
// 정의는 2014 출력의 작은 레코드로 확정했다 —
// rec41(CH4) · rec39(N2) · rec37(사이클로프로페인) · rec61(펜테인).
//
// 2014 출력에 맞춰 교과서 정의와 다르게 계산하는 것 셋 —
// `Dispersion`·`Variation_distance_matrix` 는 행별 Σd² 의 최솟값 대신 첫 행의
// 값을 쓰고, `Superpendentic_index` 는 마지막 원자 하나만 본다. 둘 다 원자
// 번호 순서에 따라 값이 바뀐다 (`topo.cpp` 참고).
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "counts.h"
#include "mol.h"

namespace gsi {
Desc topo_descriptors(const Mol& m);
}
