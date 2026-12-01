// CPSA (전하 가중 부분 표면적) 45개. Stanton-Jurs 정의를 2014 출력에 맞는
// 식으로 옮긴 것이고, 부품은 둘뿐이다 — **MPEOE 부분전하** 와 **원자별 VSA
// 면적**.
//
//     SA_heavy = Areas::a,  SA_Hgrp = Areas::h = nH * (수소 하나 면적)
//
// `PPSA1`·`PNSA1` 은 수소 몫을 **`nH * Areas::h`** 로 더한다 — 이미 nH 배인
// 값에 nH 를 또 곱하는 셈이지만 2014 출력이 그렇다. 전체 표면적(분모) 과
// `RPCS`·`RNCS` 는 `Areas::h` 를 **한 번만** 쓴다. CH4(rec41) 하나로 이 구분이 드러난다 —
// `PPSA1` = 16*4.2654 = 68.2462, 분모 = 28.7940 + 4*4.2654 = 45.8555.
//
// `PPSA2`·`PNSA2` 에는 **나눗셈이 없다** (rec0 · rec1 로 갈렸다).
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "counts.h"
#include "ionize.h"
#include "mol.h"

namespace gsi {
Desc cpsa_descriptors(const Mol& m, const TypeCodes& tc, const IonCtx& ic);
}
