// E-state (전기위상 상태) 137개.
//
// **구성**
//   원자가 델타 `valence_delta`
//   원자 타입 색인 `EState::st` · 수소 타입 `EState::ht`
//   고유상태 `EState::I` · 섭동 `EState::dI` · 수소 E-state `EState::HE`
//   타입별 합산과 성질별 집계
//   색인 -> 이름 지도 (`STYPE` · `HTYPE`)
//
// 원자당 E-state 는 `I + dI` 이다.
// **타입은 수소 수를 보지 않는다** — 차수·결합차수·방향족 결합 수·형식전하만
// 본다. 그래서 말단 단일결합 O 는 수소가 없어도 `SsOH` 다.
//
// 2014 출력에 맞추려고 일부러 남긴 비정상 동작
//   * 수소 타입의 할로겐 이웃을 원소가 아니라 **이웃의 원자 색인** 으로 센다.
//   * `SHAvin` 에 해당하는 수소도 `SHdsCH` 로 둔다 — `SHAvin` 은 언제나 0.
//   * 수소 E-state 섭동항에 상대 원자가 아니라 **자기** dv·deg 를 쓴다.
//   자세한 것은 `estate.cpp` 의 해당 줄.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <string>
#include <vector>

#include "counts.h"
#include "ionize.h"
#include "mol.h"

namespace gsi {

struct EState {
  std::vector<double> I, dI, HE, S;      // S = I + dI
  std::vector<int> st, ht;               // 원자 타입 색인, 수소 타입 색인
  std::vector<std::vector<int>> D;
};

int period(int z);                     // 주기
int znum(const std::string& el);       // 원자번호
int zval(const std::string& el);       // 원자가 전자 수
double valence_delta(const std::string& el, int nH, int fc);   // 원자가 델타 dv

EState estate(const Mol& m);
Desc estate_descriptors(const Mol& m, const TypeCodes& tc, const IonCtx& ic);

}  // namespace gsi
