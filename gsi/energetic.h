// 에너지물질 회귀 모델 5개.
//
// 결합·원자 계수를 세고 그걸로 세 모델(MLR·PLS·NN)을 돌린 뒤 평균을 낸다.
// 태그가 없는 입력 둘은 결합 계수다 — N=N 이중결합 수와 C=O 이중결합 수.
//
//   Cal_logH50_PLS   입력 9개가 전부 기존 디스크립터다
//   Cal_logH50_MLR   입력 7개 중 하나가 **태그 없는** 자기상관 —
//                    AlogP98 기여 가중의 Geary c(2)
//   Cal_logH50_NN    은닉 8노드 신경망. 막혔던 입력 둘이 모두 **두 번째
//                    전하**(`mpeoe2`) 에서 나온다
//   Cal_logH50_consensus · Cal_H50_consensus   위 셋의 평균과 10^평균
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <map>
#include <string>

#include "atomtype.h"
#include "counts.h"
#include "ionize.h"
#include "mol.h"

namespace gsi {
// `c` 는 앞서 찍은 디스크립터 전부 (태그 이름 -> 값)
Desc energetic_descriptors(const Mol& m, const TypeCodes& tc,
                           const IonCtx& ic,
                           const std::map<std::string, double>& c);
}
