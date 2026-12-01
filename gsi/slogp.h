// SlogP · SMR (Wildman-Crippen) 디스크립터 124개 — 원자 타입 계수 73개,
// 자기상관 33개, VSA 18개.
//
//     SlogP_unknown = P[0] · C1~C27 = P[1~27] · CS = P[28]
//     H1~H4·HS = P[29~33] · N1~N14 = P[34~47]
//     O1~O12·OS = P[49~61] · F·Cl·Br·I·Hal = P[62~66]
//     P = P[67] · S1~S3 = P[68~70] · Me1·Me2 = P[71~72]
//
// 출력 태그와 계수 칸의 대응표다. **색인 48 은 출력 태그가 없다**
// — 분류에 실패한 질소가 거기로 가서 사라진다.
//
// 2014 출력에 맞추려고 일부러 남긴 비정상 동작
//   * `SlogP_NS` 태그도 색인 40(= N7) 을 찍는다. 2014 출력에서 두 태그는
//     176 레코드 전부 같은 값이다. 색인 48 은 어디에도 찍히지 않는다.
//   * 알코올 산소의 수소는 H2 칸에 세면서 기여값은 HS 의 것을 쓴다.
//     질소의 수소는 H3 칸에 세면서 MR 을 1.112 가 아니라 0.9627 로 쓴다.
//     계수(`SlogP_H*`) 에는 드러나지 않고 자기상관 값으로만 드러난다.
//   * `SlogP_VSA`·`SMR_VSA` 의 수소 면적 기여는 nH² × A_H 다
//     (`Areas::h` 가 이미 nH × A_H 인데 nH 를 한 번 더 곱한다).
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <vector>

#include "counts.h"
#include "mol.h"

namespace gsi {

// 원자별 기여 — 중원자 logP · 수소 logP · 중원자 MR · 수소 MR
struct SlogPContrib {
  std::vector<double> slp, slph, smr, smrh;    // 색인 = 중원자 순번 (`heavy()` 의 위치)
};
SlogPContrib slogp_contributions(const Mol& m);

Desc slogp_descriptors(const Mol& m);

}  // namespace gsi
