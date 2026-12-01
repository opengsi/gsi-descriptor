// CATS 파마코포어 디스크립터 462개.
//
//     타입 6종  Hyd(소수성) Aro(방향족) Don(공여) Acc(수용) Pos Neg
//     타입쌍 21 x 위상거리 11(00~10) x 2변형(개수 / binary) = 462
//
// 거리 0 은 **자기쌍** 이다. 한 원자가 두 타입을 다 가지면 같은타입쌍은 1,
// 다른타입쌍은 2(두 방향) 를 더한다. 메탄 `CATS_Hyd_Hyd_00` = 1,
// 벤젠 `CATS_Hyd_Aro_00` = 12(= 2x6) 로 확인했다.
//
// 원자 타입의 재료는 전부 다른 디스크립터에서 이미 검증된 것이다 —
//   Aro = `arclass > 0 || auxclass == 1`
//   Don/Acc = `hb_code`
//   Hyd = `hydrophobic_code in {1,2}`
//   Pos/Neg = 이온화 코드 `IonCtx::code` 의 홀/짝
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "counts.h"
#include "ionize.h"
#include "mol.h"

namespace gsi {
Desc cats_descriptors(const Mol& m, const TypeCodes& tc, const IonCtx& ic);
}
