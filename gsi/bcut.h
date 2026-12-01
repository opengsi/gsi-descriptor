// BCUT 고유값 70개 — 가중 7종 x (최대 5 + 최소 5).
//
// Burden 행렬은 한 번만 만들고 **대각만 바꿔** 가며 야코비를 돈다.
// 비대각은 `charge.cpp` 의 `burden()` 과 같다.
//
// 대각 가중 (출력 순서)
//   mass              원소별 질량표
//   polarizability    `polarizability_weights`
//   VDW_radius        원소별 반지름표
//   electronegativity 원소별 전기음성도표
//   E_state           E-state 지수 `es.S`
//   MPEOE_charge      — `charge.cpp` 가 찍는다
//   SlogP             `nH*slph + slp`
//   SMR               `nH*smrh + smr`
// AlogP98 기여로 가중한 BCUT 은 2014 출력에 없으므로 만들지 않는다.
//
// SlogP·SMR 은 자기상관과 달리 **`+5` 보정이 없다**. 블록마다 중원자 수 n 이
// 10 보다 작으면 `n // 2` 쌍만 적는다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "atomtype.h"
#include "counts.h"
#include "mol.h"

namespace gsi {
Desc bcut_descriptors(const Mol& m, const TypeCodes& tc);
}
