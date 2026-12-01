// MPEOE 부분전하 — 원소·혼성별 파라미터, 결합·수소 damping, 반복 평형.
//
// 2014 출력에 맞추려고 일부러 남긴 비정상 동작 두 가지
//   * 중원자 이웃 항에서 어느 쪽 분모를 쓸지 고르는 비교에, 이웃 j 가 아니라
//     **이웃 목록 안의 위치 pos 를 중원자 순번으로 본 원자** 의 chi 를 쓴다
//     (계산 자체는 j 로 한다). 이렇게 해야 아민 4종이 맞는다. 결과로
//     전하가 보존되지 않고 (2014 출력 176 건 중 159 건에서 양·음전하 합이
//     0 이 아니다), 같은 분자라도 원자 순서가 다르면 값이 달라진다.
//   * 수소 쪽 분기 하나가 t 번째가 아니라 **항상 첫 수소** 의 chi 를
//     쓴다 (같은 원자의 수소는 보통 동등해 드러나지 않는다)
//
// 반복식
//     chi_i   = a + b*q_i                (q_i 초기값 q0)
//     chi_H   = aH + bH*q_H              (q_H 초기값 0)
//     chi+_i  = a + b                    (고정)
//     chi+_H  = 3.389 (plain) 또는 13.594
//
// 파라미터는 원소별 함수(`carbon` · `nitrogen` · `oxygen` · ...) 에,
// damping 은 `bond_damping` · `h_damping` 에 있다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <vector>

#include "atomtype.h"
#include "mol.h"

namespace gsi {

struct MAtom {
  int elem = 0, hyb = 0;
  double a = 0, b = 0, aH = 0, bH = 0;
  int nH = 0, fc = 0;
  double q0 = 0, q0H = 0;
  bool plain = true, next_to_multi = false;
  int type_code = 0, ion_mark = 0, nd = 0;
};

struct Charges {
  std::vector<double> q;    // 중원자 전하 (`m.heavy()` 순서)
  std::vector<double> qh;   // 그 원자의 **평균** 수소 전하
  int iters = 0;
};

// 파라미터를 붙인 원자 목록. 파라미터가 없는 원소·배치가 하나라도 있으면
// `ok` 가 false 고 전하는 전부 0 이다.
struct MInput {
  std::vector<MAtom> atoms;
  std::vector<std::pair<int, int>> bonds;   // 중원자 순번 쌍
  bool ok = true;
};

MInput mpeoe_build(const Mol& m, const TypeCodes& tc);
Charges mpeoe(const MInput& in);

}  // namespace gsi
