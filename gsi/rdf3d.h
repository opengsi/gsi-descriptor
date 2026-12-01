// `3D_RDF_*` — 방사분포함수. 가중 7 종 × 반지름 31 = 217개와,
// 파마코포어 쌍타입 21 종 × 31 = 651개.
//
// 설정 `#3D_RDF 16.0 1.0 0.5 100.0` (max · min · step · β).
//
// **중원자 쌍만** 돌며 반지름 격자마다
//
//     acc[k] += exp(-β (d - R_k)²) * w_i * w_j          β = 100
//
// 가중 쪽은 `R = min + step*k` 인데 **쌍타입 쪽은 `R = step*k`** 다.
// 라벨은 양쪽 다 `min + step*k` 로 찍으므로 쌍타입 620개는 전부 라벨보다
// 1.0 Å 작은 자리의 값이다 — 2014 출력의 쌍타입 값이 이 반지름과 맞는다.
//
// 쌍타입 `Don_Pos` 칸은 이름을 **`3D_RDF_Dos_Pos`** 로 적는다. 2014 출력에는
// 이 31개가 아예 없다 — 선택 목록의 이름 `Don_Pos` 와 어긋나 빠진 것으로
// 보인다. 2014 출력의 쌍타입이 21 종이 아니라 20 종(620개) 인 이유다.
//
// `3D_RDF_SMR` 블록은 내보내지 않는다. 2014 출력에는 이 블록에서 나온
// 것으로 보이는 `3D_RDF_SlogP_0.0` 한 줄이 끼어 있지만, 그 값과 존재 여부가
// 실행마다 달라 재현할 수 없다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include "counts.h"
#include "geom3d.h"
#include "ionize.h"
#include "mol.h"

namespace gsi {
Desc rdf3d_descriptors(const Mol& m, const Geom& g);
Desc rdf3d_pair_descriptors(const Mol& m, const Geom& g, const TypeCodes& tc,
                            const IonCtx& ic);
}  // namespace gsi
