// 작용기 계수 `No_*`.
//
// 판정에 쓰는 원자별 보조 값 (2014 출력에 맞춰 수치로 좁힌 것)
//   붙은 **탄소 수** + **수소 보유 플래그** — 아조 판정 (`groups_simple`)
//   붙은 **비탄소 중원자 수** — `groups_rest` 의 `n_noncarbon`. 2014 판정이
//   쓰던 값이 이것으로 보인다(가설)
//   **수소 보유 플래그** — `groups_rest` 의 `has_h`
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "atomtype.h"
#include "counts.h"
#include "ionize.h"
#include "mol.h"

namespace gsi {

// 구조만으로 세는 작용기 8종.
// `No_hetero_hetero_single_bonds` · `No_peroxides` 는 `groups_rest` 가
// 낸다 — 여기서 내지 않는다.
Desc groups_simple(const Mol& m, const TypeCodes& tc);

// 작용기 나머지 12종 + 에너지물질 계수 10종.
Desc groups_rest(const Mol& m, const TypeCodes& tc);

// 붕소 · 인 · 황 작용기.
// `No_halogen_atoms` · `No_thiol_groups` 는 `groups_simple` 과 겹치므로
// 여기서는 내지 않는다 (값은 같다).
Desc groups_psbx(const Mol& m);

// 질소 · 산소 작용기 + 파생 3종.
Desc groups_no(const Mol& m, const TypeCodes& tc,
               const std::vector<int>& aux_map, const Desc& already);

// 수소결합·전하 계수 6개.
Desc hbond_charge(const Mol& m, const TypeCodes& tc, const IonCtx& ic);

}  // namespace gsi
