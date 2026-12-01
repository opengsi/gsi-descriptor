// 두 번째 전하 모델 — MPEOE 와 같은 꼴, 다른 매개변수.
//
// **구성**
//   `hyb2`           혼성 분류 — 1차의 `Mol::hyb` 와 거의 같지만
//                    **형식전하 예외 두 곳의 부호가 뒤집혀 있다**
//   `params`         원소·혼성·이웃별 매개변수 a·b·aH·bH
//   `bond_damping2` · `h_damping2`  결합 damping 과 원자별 수소 damping
//   `mpeoe2`         반복 풀이 (`Charges2::q` = 중원자 전하)
//
// 1차 모델과 다른 점
//   1. **초기 전하가 없다** (q = 0 에서 시작)
//   2. **수소 chi+ 가 3.389 하나다** (1차는 방향족이면 13.594)
//   3. **수소 전하가 원자당 한 칸** 이라 갱신이 수소 루프 **밖** 에서
//      한 번만 일어난다 (마지막 수소의 변화량만 더해진다)
//   4. 1차의 이웃 비교 이상(이웃 위치를 원자 순번으로 보는 것) 이 없다
//   5. damping 에 1차의 `0.731` 분기가 없다
//   6. 혼성 예외의 부호가 뒤집혀 있다 — 나이트로 말단 O(-1) 이
//      1차에서는 sp2 지만 이쪽에서는 sp3 가 된다. 화학적으로는 1차가
//      맞지만, 2014 출력의 `Cal_logH50_NN` 이 나이트로·N-옥사이드 분자
//      12개에서 이렇게 해야 맞는다
//
// 출력 태그는 **하나도 없다.** `Cal_logH50_NN` 이 내부에서만 쓴다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <vector>

#include "atomtype.h"
#include "mol.h"

namespace gsi {

struct Charges2 {
  std::vector<double> q;    // 중원자 전하 (`m.heavy()` 순서)
  std::vector<double> qh;   // 원자당 수소 전하 한 칸
  int iters = 0;
};

Charges2 mpeoe2(const Mol& m, const TypeCodes& tc);

}  // namespace gsi
