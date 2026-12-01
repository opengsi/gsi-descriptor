// AlogP98 (Ghose-Crippen) 원자 타입 계수 116개.
//
//     AlogP98_unknown = P[0] · AlogP98_NNN_X = P[NNN] (115개, 번호가 띄워져
//     있다)
//
// 태그 `AlogP98_NNN_X` 는 `P[NNN]` 을 그대로 찍으므로 **계수 배열의
// 색인이 곧 타입 번호** 다. 수소는 자기 타입을 따로 받지 않고 붙어 있는
// 중원자가 자기 분기에서 `P[46~55] += nH` 로 더한다.
//
//   `oxnum` = **탄소의 형식 산화수**
//   헤테로 판정은 Z in {7,8,9,15,16,17,34,35,53}
//
// 2014 출력에 맞추려고 일부러 남긴 비정상 동작
//   `AlogP98_048_H` 태그에 `P[40]`(타입 40 탄소의 개수) 을 찍는다. 2014
//   출력 176 레코드에서 `AlogP98_040_C` 와 한 건도 어긋나지 않는다.
//   `P[48]` 에 쌓인 "헤테로 두 개에 붙은 수소" 는 어디에도 찍히지 않는다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <vector>

#include "atomtype.h"
#include "counts.h"
#include "mol.h"

namespace gsi {

// 중원자별 AlogP98 기여 가중치 `w = nH * TAB[수소칸] + TAB[타입]`.
// 출력 태그가 없는 AlogP98 자기상관의 가중치이고
// `Cal_logH50_MLR` 이 그 중 lag 2 를 쓴다.
std::vector<double> alogp98_atom_weights(const Mol& m, const TypeCodes& tc);

Desc alogp98_descriptors(const Mol& m, const TypeCodes& tc);

}  // namespace gsi
