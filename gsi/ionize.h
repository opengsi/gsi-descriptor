// 이온화 모델 `ion_charge` · `code` 와 수소결합·소수성 코드.
//
// 원자 루프를 **색인 순서대로** 돈다. `ion_mark` 를 세워 가며 도는 순차
// 상태라서 순서에 의존한다 — 2014 출력과 맞추려면 이 순서여야 한다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <vector>

#include "atomtype.h"
#include "mol.h"

namespace gsi {

struct IonCtx {
  std::vector<int> aux_map;     // `aux_code_map` 의 전체 지도
  std::vector<int> ion_mark;    // ion_mark_init + 이온화 루프가 갱신한 값
  std::vector<int> ion_charge;  // 이온화 상태 전하
  std::vector<int> code;        // 이온성 그룹 코드 (끝자리 1 양성 · 2 음성)
};

// 위상거리 행렬 (BFS). `[i][j]` 는 중원자 **파일 번호** 기준, 닿지 않으면 -1
std::vector<std::vector<int>> topo_dist(const Mol& m);

IonCtx ionize(const Mol& m, const TypeCodes& tc);

// 수소결합 코드 — 공여자가 +1, 수용자가 +2 를 더한다
int hb_code(const Mol& m, int a, const TypeCodes& tc, const IonCtx& ic);
// 소수성 코드 — 1·2 소수성 / 3 극성 / 4 이온성
int hydrophobic_code(const Mol& m, int a, const TypeCodes& tc,
                     const IonCtx& ic);

}  // namespace gsi
