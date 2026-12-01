// Galvez 위상 전하지수 46개. 이름에 charge 가 있지만 **MPEOE 를 쓰지 않는다**
// — 인접행렬과 거리행렬만 쓴다.
//
//     D*_ij = 1/d_ij^2 (i != j),  M = A . D*,  CT = M - M^T
//     G_0 = sum(deg) = 2 * 결합수,  G_k = sum_{i<j, d=k} |CT_ij|
//     J_k = G_k / (n-1)
//
// valence 변형은 대각에 Pauling 전기음성도를 넣은 것과 같다 —
// 에탄올에서 `G^v_1 = 0.89 = chi(O) - chi(C)` 로 확정했다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "counts.h"
#include "mol.h"

namespace gsi {
Desc galvez_descriptors(const Mol& m);
}
