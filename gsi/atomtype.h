// 원자 타입 코드 `type_code` 와 보조 코드 `aux_code` · `sulfonyl_o`.
//
// 결합을 훑으며 작용기 단위로 코드를 붙인다. MPEOE 의 damping 규칙과
// 산소·질소 파라미터 분기, `No_*` 작용기 계수가 이 코드를 쓴다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <string>
#include <vector>

#include "mol.h"

namespace gsi {

struct TypeCodes {
  std::vector<int> type_code;   // 주 코드
  std::vector<int> aux_code;    // 보조 (무수물 0x0c · N-X 중복 7)
  std::vector<int> sulfonyl_o;  // 설포닐 =O 개수
};

// 전기음성 원소 (N O F P S Cl Se Br I)
bool is_hetero_z(int z);
// 주족 번호 1~8. 모르는 원소는 0
int main_group(const std::string& el);

TypeCodes atom_types(const Mol& m);

// 보조 코드 `aux_code` 의 전체 지도. 고리 등급(등급 5 고리의 치환 N) ->
// 결합·작용기 판정 -> `atom_types` 순으로 세우고 뒤에 오는 것이 덮어쓴다.
// `TypeCodes::aux_code` 는 마지막 단계의 결과뿐이라 앞 두 단계가 세우는 값을
// 여기서 더한다. 이미드 판정(`aux_code == 10`) 과 CATS 가 이 값을 읽는다.
// 편극률은 이 지도 대신 자기 규칙(`autocorr2d.cpp` 의 `polar_aux_one`) 을
// 쓰므로 보조 코드 1 은 소비자마다 값이 다르다.
std::vector<int> aux_code_map(const Mol& m, const TypeCodes& tc);

// 원자 필드 `ion_mark` 의 초기값 (이온화 루프 `ionize` 가 이어서 갱신한다).
// damping 규칙 1 이 쓴다 — 5 또는 6 이면 0.731 이다. **설포네이트
// 음이온과 인산계만** 받는다.
std::vector<int> ion_mark_init(const Mol& m);

}  // namespace gsi
