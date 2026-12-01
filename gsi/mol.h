// 분자 모델 — 모든 디스크립터 계산이 공유하는 원자·결합 정보.
//
// 들어 있는 것: 중원자 목록 · 결합 · 암시적 수소 · SSSR 고리 ·
// **고리 등급**(`arclass` · `auxclass` · `bondcls` · `bond_auxclass`) ·
// `next_to_multi` · 혼성 `hyb`.
// 원자 타입 코드는 `atomtype.h` 가 이 위에 세운다.
//
// 원자 번호는 **파일 번호** 를 쓴다. 중원자 번호(중원자만 센 순번) 가
// 필요한 곳에서는 `hpos` 로 옮긴다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <array>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "sdf.h"

namespace gsi {

// 원소 번호. 2014 프로그램이 다루는 원소만 있다. 모르는 원소는 0.
int atomic_number(const std::string& el);
// 기본 원자가. 모르는 원소는 0.
int valence(const std::string& el);

class Mol {
 public:
  explicit Mol(const Record& r);

  const std::vector<std::string>& els() const { return els_; }
  // 3D 좌표 (파일 순서, 수소 포함). 3D 계열만 쓴다
  const std::vector<std::array<double, 3>>& xyz() const { return xyz_; }
  const std::vector<int>& fcs() const { return fcs_; }
  // 중원자의 **파일 번호** 목록. 중원자 번호 k <-> heavy()[k]
  const std::vector<int>& heavy() const { return heavy_; }
  // 중원자-중원자 결합. 파일 순서·방향 그대로다
  const std::vector<std::pair<int, int>>& bonds() const { return bonds_; }
  // 이웃 목록. **원자 번호 오름차순** 이다. "첫/마지막 이웃" 을 보는 판정과
  // MPEOE 전하가 이 순서에 의존하므로 2014 출력과 맞추려면 이 순서여야 한다
  const std::vector<int>& nbr(int i) const { return nbr_[i]; }
  // 수소 수 (명시 + 암시)
  int nH(int i) const { return nH_[i]; }
  // 파일에 적혀 있던 수소 수. 계산에는 쓰지 않는다 — 2014 출력은 명시적
  // 수소를 따로 세지 않은 값이다 (`rotatable.cpp` 의 말단 판정 참고)
  int nHx(int i) const { return nHx_[i]; }
  int total_nH() const;
  // 결합 차수. 결합이 없으면 0
  int order(int i, int j) const;
  // 중원자 번호 (중원자 안에서의 위치). 수소면 -1
  int hpos(int i) const { return hpos_[i]; }

  // ---- 고리 (등급 규칙은 `ringclass.cpp`)
  // SSSR. 각 고리는 **고리 순서대로** 이어진 원자 번호 목록이다
  const std::vector<std::vector<int>>& rings() const { return rings_; }
  // 고리 등급. -1 실격 · 0 미분류 · 1 벤젠형 · 2 5원헤테로 · 3 피리딘형
  // · 4 고리밖보정 · 5 락탐형 · 6 B단계 미해결
  int ringcls(int ri) const { return ringcls_[ri]; }
  // 원자의 방향족 등급. 등급 1·2·3 고리가 찍는다 (1 벤젠형 · 2 5원헤테로
  // · 3 피리딘형)
  int arclass(int i) const { return arclass_[i]; }
  // 원자의 보조 등급. 등급 4 고리가 1, 등급 5 고리가 2 를 찍는다
  int auxclass(int i) const { return auxclass_[i]; }
  bool has_auxclass(int i) const { return auxclass_[i] > 0; }
  int bondcls(int i, int j) const;                      // 결합의 `arclass`
  int bond_auxclass(int i, int j) const;                // 결합의 `auxclass`
  bool rbond(int i, int j) const;                       // 고리결합인가
  // 단일결합으로 이어진 이웃 중 다중결합을 가진 것이 있는가
  bool next_to_multi(int i) const { return next_to_multi_[i] != 0; }
  // 혼성 — 1=sp 2=sp2 3=sp3. **결합차수와 형식전하만** 보고 공액은 보지
  // 않는다
  int hyb(int i) const { return hyb_[i]; }

 private:
  void build_rings();                 // ringclass.cpp
  void mark_ring(const std::vector<int>& cyc, int cls);
  std::vector<std::string> els_;
  std::vector<std::array<double, 3>> xyz_;
  std::vector<int> fcs_;
  std::vector<int> heavy_;
  std::vector<int> hpos_;
  std::vector<std::pair<int, int>> bonds_;
  std::vector<std::vector<int>> nbr_;
  std::vector<int> nH_, nHx_;
  std::map<std::pair<int, int>, int> bo_;   // (min,max) -> 차수

  std::vector<std::vector<int>> rings_;
  std::vector<int> ringcls_;
  std::vector<int> arclass_, auxclass_;
  std::vector<char> next_to_multi_;
  std::map<std::pair<int, int>, int> bondcls_, bond_auxclass_;
  std::set<std::pair<int, int>> rbond_;
  // 고리 등급 조사가 되풀이 쓰는 원자별 값
  std::vector<int> nd2_, ns1_;
  std::vector<char> nomul_;
  std::vector<int> hyb_;
};

}  // namespace gsi
