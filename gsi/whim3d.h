// `WHIM_*` — 가중 홀리스틱 불변 분자 기술자 18 지표 × 9 가중 = 162개.
// 그중 **28개는 재현 불가** 라 134개를 내보낸다 — SlogP·SMR 가중의 대칭
// 외 지표 14 × 2 는 2014 출력이 실행마다 다른 값을 찍어 재현할 수 없다.
//
// 가중 `w` 로 **원좌표의 공분산**을 만든다. 중심은 **가중 없는** 무게중심
// 이고, 분자는 탄소로 정규화한 값인데 **분모는 정규화하지 않은 합**이다
// (Mass·En·Vdw·Pol 의 λ 가 `Un` 의 `1/w_C` 배가 된다). 대각화해 고유값을 내림차순으로 놓으면 λ1 ≥ λ2 ≥ λ3.
//
// | 태그 | 식 |
// |---|---|
// | `{1,2,3}dWSIZ` | λ_m |
// | `{1,2,3}dWSHA` | λ_m / Σλ |
// | `{1,2,3}dWDEN` | λ_m² · Σw / Σ a_im⁴ (역첨도) |
// | `{1,2,3}dWSYM` | 1 / (1 + I_m) |
// | `gWSIZ_T` `gWSIZ_A` `gWSIZ_V` | Σλ · Σλλ · T+A+λλλ |
// | `gWSHA_K` | 0.75 · Σ_m \|λ_m/Σλ − 1/3\| |
// | `gWDEN_D` | η1 + η2 + η3 |
// | `gWSYM_G` | (γ1 γ2 γ3)^(1/3) |
//
// 대칭 — 축 `m` 에서 `2·mean − a_j` 와 0.015 안쪽인 짝이 있는 원자를 세어
// `ns` 라 하면 `I = −(ns/n)log2(ns/n) + ((n−ns)/n)log2(n)`, `γ = 1/(1+I)`.
//
// 2014 출력과 맞추려고 따르는 비표준 규칙 넷
//   * 공분산의 yz 항은 0 으로 지운다 (관성 텐서와 같다)
//   * 주축 투영은 세 좌표 모두에서 `com_x` 를 뺀다. 공분산은 제대로 쌓으므로
//     `WSIZ` 는 멀쩡하고 투영을 쓰는 `WDEN`·`WSYM` 만 달라진다
//   * 역첨도 분모 `Σ a_im⁴` 에 가중을 곱하는 것은 **Vdw 뿐**이고, 그 가중은
//     탄소로 정규화하지 않은 생값이다. 나머지 여덟은 가중 없이 더한다
//   * `WHIM_3dWSYM_En` 은 2축 값을 찍어 늘 `WHIM_2dWSYM_En` 과 같다
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "counts.h"
#include "geom3d.h"
#include "mol.h"

namespace gsi {
Desc whim3d_descriptors(const Mol& m, const Geom& g);
}  // namespace gsi
