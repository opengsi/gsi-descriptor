// Benson · Salmon 그룹 가법 생성열 — `HOF_Benson` · `HOF_Salmon`.
//
//   1. Benson · Salmon 원자마다 **타입 코드** 를 붙인다. 두 단계로
//      정해진다 — 결합을 훑으며 이중·삼중결합 패턴으로 먼저 찍고
//      (`presets`), 원소별 규칙이 남은 원자를 메운다
//   2. 그룹은 **중심 코드 + 이웃 코드들의 곱** 으로 식별한다. 코드가 전부
//      소수라서 곱이 조성을 유일하게 가리킨다 (`info2d` 와 같은 수법)
//   3. (원소, 중심코드, 이웃곱) -> 기여 kcal/mol 를 2,400줄짜리 분기가
//      찾는다 — `benson_table.cpp` · `salmon_table.cpp`
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "atomtype.h"
#include <map>
#include <string>
#include <vector>

#include "counts.h"
#include "mol.h"

namespace gsi {
Desc benson_descriptors(const Mol& m, const TypeCodes& tc);
Desc salmon_descriptors(const Mol& m, const TypeCodes& tc);

// 생성열 계산의 중간 결과. 폭굉(`detonation.h`) 이 이것을 쓴다.
struct HofResult {
  double hof = 0.0;
  std::vector<int> miss;            // 표에 없는 원자 (파일 번호)
  std::map<int, int> code;          // 최종 타입 코드 (Benson 또는 Salmon)
};
HofResult benson_hof(const Mol& m, const TypeCodes& tc);
HofResult salmon_hof(const Mol& m, const TypeCodes& tc);

// Salmon 표의 그룹 30개가 `HOF_Salmon` 대신 Benson 생성열 쪽에 더하는
// 값의 합. 그 그룹들은 `HOF_Salmon` 에 0 으로 들어간다. `HOF_Benson` 에는
// 들어가지 않지만 폭굉 계산은 `HOF_Benson` 에 이 값을 더한 것을 쓴다 —
// 2014 출력의 `HOF_Salmon` · 폭굉 값이 이렇게 해야 맞는다.
double salmon_stray(const Mol& m, const TypeCodes& tc);

// `Benson_empty_atom_types` · `Salmon_empty_atom_types` 의 줄들.
//
// 이름표에 없는 코드(코드 0 인 카보닐·나이트로 산소 등) 는 **직전에 이름을
// 얻은 원자의 이름** 이 찍힌다. 기억하는 이름은 분자마다 하나이고 중심·이웃
// 변환이 함께 쓴다. 2014 출력 rec168 의 `Cb-` 줄이 이 동작이다. 분자의 첫
// 변환부터 이름이 없으면 2014 출력에는 의미 없는 글자가 찍혀 있어 재현할 수
// 없다 (rec60 · rec91 · rec175). 이때 여기서는 빈 이름을 쓴다.
std::vector<std::string> group_strings(const Mol& m,
                                       const std::vector<int>& miss,
                                       const std::map<int, int>& code);
}
