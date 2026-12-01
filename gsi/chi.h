// Kier-Hall 분자 연결성 지수 36개 — `Chi_*` · `VChi_*` · `Delta_Chi_*` ·
// `Solvation_chi_*`.
//
//     chi^m_t = sum over subgraph  prod (delta_i)^(-1/2)
//
// `Chi_*` 는 delta = 중원자 차수,
// `VChi_*` 는 delta = 원자가 델타 `valence_delta` (E-state 와 같은 값),
// `Delta_Chi_n` = `Chi_n` - `VChi_n`,
// `Solvation_chi_*` 는 주기로 가중한 Chi (유효 delta = delta / L^2, L = 주기/2).
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <map>

#include "counts.h"
#include "mol.h"

namespace gsi {
Desc chi_descriptors(const Mol& m);

// 변 `length` 개 단순경로의 chi 합 — `info2d` 의 `Difference_chi` 가 쓴다
double chi_path_sum(const Mol& m, int length, const std::map<int, double>& d);
}
