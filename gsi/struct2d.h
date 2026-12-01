// 구조 분류·합계 디스크립터 9개.
//
// Mono/Polycyclic 네 태그는 고리 유형 코드(`ring_kind`) 하나를 1·2·3·4 와
// 비교해 **서로 배타적인 0/1** 을 찍는다.
//
// 고리 유형: 고리마다 (a) 고리 두 개 이상에 속한 원자가 있나 = 융합,
// (b) 탄소 아닌 원자가 있나 = 헤테로. 융합&헤테로 -> 4, 융합&탄소만 -> 3,
// 단일&헤테로 -> 2, 끝까지 0 이고 고리가 있으면 1.
//
// `Aliphatic_alkanes_alkenes_alkynes` 는 **항상 0** 이다. 2014 출력 176
// 레코드가 전부 0 이고, 순수 탄화수소 17 레코드(CH4·펜테인·사이클로프로페인·
// 옥테인 등) 도 0 이다. 판정이 `nH*1.0079 + nC*12.011 == 분자량` 같은 부동소수
// 동치 비교였다면 누적합과 비트까지 같을 수 없어 이렇게 된다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <map>
#include <string>

#include "counts.h"
#include "mol.h"

namespace gsi {
// `c` 는 앞서 찍은 `counts`·`groups` 값 전부 (태그 이름 -> 값)
Desc struct2d_descriptors(const Mol& m,
                          const std::map<std::string, double>& c);
}
