// 원자·결합 계수 — 원소·총량, 고리, 원소쌍 결합, 회전가능 결합.
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <string>
#include <vector>
#include <utility>

#include "mol.h"

namespace gsi {

using Desc = std::vector<std::pair<std::string, double>>;

// 고리를 보지 않는 계수 (원소·총량).
// 분자량. 원소 히스토그램에 원자량표를 곱해 **원자번호 오름차순** 으로
// 더한다 — 합산 순서가 마지막 비트를 바꾸므로 그대로 따른다.
//
// 돌려주는 값은 double 의 **하위 32비트를 0 으로 지운** 분자량이다
// (16.0426 -> 16.042587280273438). 2014 출력의 `Mass_density` 는 이 값으로만
// 설명된다 — 메테인처럼 수소 비율이 높은 작은 분자에서 마지막 자리가
// 갈린다. `Mass_density` 와 `Oxygen_balance_*` 가 이 값을 읽는다.
double molecular_weight(const Mol& m);

Desc counts_basic(const Mol& m);

// 고리 등급이 필요한 계수 (고리 수·크기별·방향족 결합).
// 방향족 결합 판정은 `bondcls > 0 || bond_auxclass == 1` 이다 —
// 앞은 등급 1~3 고리, 뒤는 **등급 4** 고리다. 둘 다 봐야 한다.
Desc counts_rings(const Mol& m);

bool is_arom_bond(const Mol& m, int a, int b);

// 원소쌍 x 결합형 계수와 원소별 수소 수.
Desc counts_pairs(const Mol& m);

// 회전가능 결합 수.
int rotatable(const Mol& m);

}  // namespace gsi
