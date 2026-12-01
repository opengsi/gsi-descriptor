// `3D_AUTO_*` 154개 — 3D 거리 구간별 가중 자기상관.
//
// 설정 `#3D_AUTO 10.0 1.0`.
//
//     if d < 11.0:  acc[int(d)] += w_i * w_j
//
// 구간은 11 개다 (`0.0-1.0` … `10.0-11.0`). 설정의 `10.0` 은 상한이
// 아니라 `(int)(max/step) == 11` 이 되는 값으로 들어간다 — rec147 의
// `3D_AUTO_Un_10.0-11.0` 이 6 으로 비어 있지 않은 것으로 확정했다.
//
// `3D_AUTO_*` 는 중원자 쌍만, `3D_AUTO_H_*` 는 모든 쌍을 센다. 다만
// `H_*` 에서 세는 쌍이 가중마다 다르다.
//
//   Un·Mass·En·Vdw·Pol  모든 쌍
//   Estate              한쪽이라도 중원자 (수소-수소 쌍은 빠진다)
//   Charge              **혼합쌍만** (중원자-중원자 쌍도 빠진다)
//
// `H_Charge` 가 중원자 쌍을 빼는 근거 — 2014 출력의 3D 레코드는 명시적
// 수소가 없는데 `3D_AUTO_H_Charge_*` 11개가 전부 0 이다. 중원자 쌍을
// 셌다면 0 이 될 수 없다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "counts.h"
#include "geom3d.h"
#include "mol.h"

namespace gsi {
Desc auto3d_descriptors(const Mol& m, const Geom& g);
}  // namespace gsi
