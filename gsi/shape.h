// Kier 모양 지수 · 부분구조 계수 · 걸음 계수 · 거리 복잡도 — 38개.
//
// 구성 — Kier kappa 1·2·3 과 alpha 보정 · 원소별 Kier alpha 표 · 위상거리별
// 원자쌍 수 · VS · 걸음 계수 · Kier 대칭 지수 · 거리 복잡도.
//
// `SC_0k_path` 는 **경로 수가 아니라 위상거리 k 인 원자쌍 수** 다. 그래서
// kappa2 는 `P2 + 3*R3`, kappa3 는 `P3 + 4*R4` 로 보정한다.
// A = n - (heavy 차수 0 인 원자 수). A <= 4 는 분기마다 상수를 박아 둔다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "counts.h"
#include "mol.h"

namespace gsi {
Desc shape_descriptors(const Mol& m);
}
