// 조건부 디스크립터 다섯 — 폭굉 성능과 생성열 출처·누락 타입 문자열.
//
//     Detonation_velocity_AB   Detonation_pressure_AB   (수치, 135 레코드)
//     HOF_used_in_DV                                    (문자열, 135)
//     Benson_empty_atom_types  Salmon_empty_atom_types  (문자열, 63 · 131)
//
// 누락 타입 문자열은 `benson.h:group_strings` 가 만든다.
//
// 원소 수로 Kamlet-Jacobs 분해를 푼다. C·N·O·F·Cl 말고 다른 원소가 있으면
// (`nC+nN+nO+nF+nCl != 중원자 수`) 다섯 태그가 **아예 나오지 않는다**.
//
// | 칸 | 질량 | ΔHf |
// |---|---|---|
// | N2 | **29.0134** (28.0134 이 아니다) | 0 |
// | H2O | 18.0152 | −68.3174 |
// | CO | 28.0104 | −26.4157 |
// | CO2 | 44.0098 | −94.0518 |
// | C(s) | 12.011 | 0 |
// | O2 | 31.9988 | 0 |
// | F 칸 | 2.0158 | −63.2 |
// | Cl 칸 | 20.0063 | −22.063 |
// | 남는 C 칸 | 36.4609 | 0 |
//
// 질량과 ΔHf 의 짝이 어긋나 있다 — F 칸이 H2 질량을, Cl 칸이 HF 질량을,
// 남는 탄소 칸이 HCl 질량을 쓴다. `nC >= nO` 인 분자에서는 물이 O2 칸에
// 들어간다. 그래서 전체 질량이 실제 분자량과 전혀 다르지만 (C9H12N6 이
// 204.2 가 아니라 607.2), 2014 출력의 폭굉 값 135 개가 이 표로만 맞으므로
// 그대로 둔다.
//
//     N = 기체 몰수 / 전체 질량       Mbar = 기체 질량 / 기체 몰수
//     Q = (ΔH 합 − HOF) × 1000 / 전체 질량
//     φ = N·√Mbar·√(−Q)
//     D = 1.01·√φ·(1 + 1.3ρ)          P = 15.58·ρ²·φ / 10
//
// `ρ` 는 **`Crystal_density_NV_Ammon00`** 이다. 출력의
// 두 값에서 역산해 확정했다 — 여섯 결정밀도 중 이것만 모두 맞는다.
//
// HOF 는 Benson·Salmon 각각의 "표에 없는 타입" 유무로 고른다. 둘 다
// 누락이면 평균을 쓰고 수치 뒤에 `**` 가 붙는다. Benson 쪽은 출력된
// `HOF_Benson` 이 아니라 Salmon 그룹 30 종의 기여를 더한 값(`+ salmon_stray`)
// 이다 — 2014 출력의 폭굉 값이 그쪽과 맞는다 (rec10 에서 113.78 이 아니라
// 118.28).
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <string>
#include <utility>
#include <vector>

#include "counts.h"
#include "ionize.h"
#include "mol.h"

namespace gsi {

// 값이 문자열인 디스크립터. `Desc` 는 수치뿐이라 따로 둔다.
using StrDesc = std::vector<std::pair<std::string, std::string>>;

StrDesc detonation_descriptors(const Mol& m, const TypeCodes& tc);

}  // namespace gsi
