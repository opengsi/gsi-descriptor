// 남은 기타 2D 10개 — Balaban · Odd_even · 차수거리 · 전하 기울기.
//
// 태그 — Odd_even · Vertex_degree_distance · Ring_degree_distance ·
// Balaban_index_JX · JY · CHGD · ACGD · Local_dipole_index 등.
//
// 쓰는 행렬 두 개
//   **1/d^2** 역제곱 위상거리 행렬
//   **결합차수 가중 거리** (변 길이가 1/차수). 2014 출력에서 N2 의 거리합이
//   1/3 인 것이 증거다.
//
// Balaban 가중치
//   JX = 상대 전기음성도  w = 0.4196 - 0.0078*Z + 0.1567*G
//   JY = 상대 공유반경    w = 1.1191 + 0.0160*Z - 0.0537*G
// JY 계수는 2014 출력의 N2 값 3.116559 = 3/0.9626 으로 역산했다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "atomtype.h"
#include "counts.h"
#include "ionize.h"
#include "mol.h"

namespace gsi {
Desc misc2d_descriptors(const Mol& m, const TypeCodes& tc, const IonCtx& ic);
}
