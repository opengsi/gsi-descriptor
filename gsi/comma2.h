// `COMMA2_*` 271개 — 비교 분자 모멘트 해석 2차 모멘트.
// 그중 6개(`O{1,2,3}_SMR` · `Q**_SMR_cr`)는 2014 출력에서 값이 실행마다
// 달라져 재현할 수 없으므로 265개를 내보낸다.
//
// 중심 아홉 개 — `mc` 기하 · `cm` 질량 · `cn` 전기음성도 · `cv` vdW ·
// `cp` 편극률 · `ce` E-state · `cc` 전하 · `ch` SlogP · `cr` SMR.
// 각 중심은 `Σ w_i x_i / Σ w_i` 이고, 뒤쪽 넷은 가중에 `+7.0` 이 붙는다.
//
// 가중마다 **제 중심 둘레**의 공분산을 대각화하고 (고유값 내림차순)
// 고유벡터로 원자를 돌린다. 출력 번호는 고유값 순서와 **반대**다 —
// `O3 = λ1`, `O1 = λ3`.
//
//     Qxx = Σ w_i [(R_iy − K_y)² + (R_iz − K_z)²] / Σw     (다른 축도 같은 꼴)
//
// `R` 은 회전 좌표계인데 `K` 는 **원래 좌표계** 값이다. 그리고 **제 중심
// 칸은 중심을 빼지 않는다** (회전이 이미 거기 맞춰져 있다).
//
// 2014 출력과 맞추려고 따르는 비표준 규칙
//   * 공분산의 yz 항은 0 으로 지운다 (관성 텐서와 같다)
//   * 질량 가중에는 vdW 칸이 따로 없다. vdW 중심 모멘트와 전기음성도 중심
//     모멘트를 **더한 값**을 `Σw` 로 **두 번** 나눠 `_cv`·`_cn` 둘 다에 찍는다
//     (`COMMA2_Qxx_mass_cv` 와 `..._cn` 이 늘 같다)
//   * 전하 가중은 `Σw` 로 나누지 않는다 — 모멘트가 생합이다
//   * SMR 은 공분산을 **SlogP 중심** 둘레로 쌓고 투영만 SMR 중심으로 한다.
//     모멘트 분모도 중원자는 SlogP, 수소는 SMR 기여를 더한다
//   * 거리 태그 `COMMA2_d_ce_cr` 은 이름과 달리 `|cr − ch|` 를 잰다
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "counts.h"
#include "geom3d.h"
#include "mol.h"

namespace gsi {
Desc comma2_descriptors(const Mol& m, const Geom& g);
}  // namespace gsi
