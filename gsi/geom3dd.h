// 3D 기하 디스크립터 28개 — 격자를 쓰지 않는 것들.
//
// 표면·부피·그림자·Vs 33개는 3D 격자 주사가 필요해 `surf3d.h` 에서 다룬다.
//
// 쌍 합은 **수소를 포함한 파일 순서 전체**를 돈다. `TE_*` 는 전하의
// **곱이 아니라 차의 절댓값**이다.
//
// 관성·사중극자 텐서는 **yz 항을 0 으로 지운 채** 대각화한다. 2014 출력의
// 고유값이 그렇게 구한 값이다. 대각합은 보존되므로 고유값의 합은 제대로
// 대각화한 값과 같고 개별 고유값만 4~6째 자리에서 달라진다. 주축이 바뀌므로
// 두께·종횡비·쌍극자 성분도 따라간다.
//
// `TE_all_pairs` 의 (중원자, 수소) 쌍만 전하의 차가 아니라 **곱**을 쓴다.
// 2014 출력의 3D 레코드는 명시적 수소가 없어 이 갈래를 타지 않는다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "counts.h"
#include "geom3d.h"
#include "mol.h"

namespace gsi {

// 질량중심 · 주관성모멘트(오름차순) · 주축 좌표 · 총질량
struct Principal {
  Vec3 com;
  double pmi[3];
  std::vector<Vec3> ax;
  double totm;
};
Principal principal3d(const Geom& g);

Desc geom3d_descriptors(const Mol& m, const Geom& g);

}  // namespace gsi
