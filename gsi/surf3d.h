// 표면·부피·그림자·표면전위(Vs) 33개 — **3D 격자 주사**.
//
// 격자 설정은 상수다.
//
//     PROBE = 1.4    여유 / 용매 탐침 반지름
//     DENS  = 3      격자 밀도 (Å 당 점 개수)
//     SHELL = 0.15   껍질 두께
//
// 주축 좌표 기준으로 각 축에 3.9 Å 여유를 둔 직육면체를 Å 당 3 점으로
// 훑는다. 격자점마다 원자 전부를 돌며 vdW/SA 의 안쪽·껍질 여부와 세 축
// 그림자, 그리고 표면전위 `V = Σ q/(d × 0.069475655)` 를 모은다.
//
//     3D_VDW_volume  = vdW부피 점수 / 27
//     3D_VDW_surface = vdW표면 점수 × 0.1238 − 1.8341      ← 경험적 보정
//     3D_SA_surface  = SA표면 점수 × 0.1236 − 0.8411
//     Shadow_XY      = XY 점수 / (축3 상자길이 × 27)
//
// `VDW_surface_over_Vs_pos` 는 이름과 달리 비율이 아니라 **양전위 표면의
// 면적**이다 — 개수 칸을 같은 회귀식으로 환산한 값이다.
//
// `Mass_density` 가 쓰는 분자량은 double 의 **하위 32비트를 0 으로 지운
// 값**이다 (`molecular_weight` 참고). 메테인처럼 작은 분자에서만 2014 출력의
// 마지막 자리에 드러난다 (0.327082 → 0.327081).
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "counts.h"
#include "geom3d.h"
#include "mol.h"

namespace gsi {
Desc surf3d_descriptors(const Mol& m, const Geom& g);
}  // namespace gsi
