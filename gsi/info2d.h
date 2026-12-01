// 정보이론 지수 17개 · 선그래프(Edge) 지수 5개 · Difference_chi 6개 — 28개.
//
// 원자 동등류 불변식은 이웃마다 `TBL[이웃차수 + 11*결합차수]` 를
// 곱한 값이다. 표가 (결합차수 소수) x (차수 소수) / 10 이라 곱이 사실상
// 유일 분해가 된다 — Morgan 식 이웃 서명이다.
//
// 2014 출력에 맞춰 따르는 비표준 규칙
//   * `Edge_Hyper_Wiener`·`Edge_MTI`·`Edge_Gutman_MTI` 는 변거리 `d` 대신
//     `d+1` 을 쓴다. `Edge_Wiener` 와 변거리 히스토그램만 원래 값이다
//     (사이클로프로페인의 `Edge_Hyper_Wiener` 가 3 이 아니라 9)
//   * `I_edge_adj_deg_mag` 의 분모가 `2*P2` 가 아니라 `2*P2^2` 다
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "counts.h"
#include "mol.h"

namespace gsi {
Desc info2d_descriptors(const Mol& m);
}
