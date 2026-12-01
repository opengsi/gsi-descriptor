// Ammon 그룹 가법 결정밀도 10개 — 2000 판 다섯 · 2008 판 다섯.
//
// `counter` 가 아니라 **그룹 히스토그램** 하나로 디스크립터 다섯 개가 나온다.
//
//   Ammon2000_atom_group_types   슬롯 0 = 배정 실패 수
//   MW_in_density_A00            sum c[k+1] * MASS00[k]
//   Crystal_density_LV_Ammon00   MW / (sum c[k+1]*VLV00[k] * 0.6022)
//   Crystal_density_NV_Ammon00   MW / (sum c[k+1]*VNV00[k] * 0.6022)
//   Crystal_density_LD_Ammon00   (sum c[k+1]*VLD00[k]) / MW
//
// **2000 은 슬롯 k+1 이 표 색인 k 와 짝이다** (합산은 히스토그램 슬롯 1 에서,
// 표는 색인 0 에서 시작한다 — 2014 출력이 이 짝으로만 맞는다). 슬롯 0 은
// 그룹이 아니라 배정 실패 카운터이고, 배정 못 한 중원자에 붙은 수소도 여기로
// 들어간다. 2008 은 슬롯 k 가 표 색인 k 다.
//
// 슬롯 1~7(2000) · 1~6(2008) 은 **수소 그룹** 이다 (질량 1.008). 중원자 그룹
// 중 CH3/CH2/CH/OH 는 수소를 그룹 질량에 접어 넣어 두었다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "atomtype.h"
#include "counts.h"
#include "mol.h"

namespace gsi {
Desc ammon_descriptors(const Mol& m, const TypeCodes& tc);

// `Crystal_density_NV_Ammon00` 하나만. 폭굉 계산(`detonation.h`) 이
// 폭굉 속도 · 압력의 밀도 ρ 로 이 값을 쓴다.
double ammon_density_nv00(const Mol& m, const TypeCodes& tc);
}
