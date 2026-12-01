// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "mol.h"

#include <algorithm>
#include <cmath>

namespace gsi {

int atomic_number(const std::string& el) {
  static const std::map<std::string, int> Z = {
      {"H", 1},  {"B", 5},  {"C", 6},   {"N", 7},   {"O", 8},
      {"F", 9},  {"Si", 14}, {"P", 15}, {"S", 16},  {"Cl", 17},
      {"Se", 34}, {"Br", 35}, {"I", 53}};
  auto it = Z.find(el);
  return it == Z.end() ? 0 : it->second;
}

int valence(const std::string& el) {
  static const std::map<std::string, int> V = {
      {"C", 4},  {"O", 2},  {"N", 3},  {"S", 2},  {"P", 3}, {"Si", 4},
      {"Se", 2}, {"F", 1},  {"Cl", 1}, {"Br", 1}, {"I", 1}, {"B", 3}};
  auto it = V.find(el);
  return it == V.end() ? 0 : it->second;
}

Mol::Mol(const Record& r) : els_(r.els), fcs_(r.fcs) {
  xyz_ = r.xyz;
  const int n = (int)els_.size();
  nbr_.assign(n, {});
  nH_.assign(n, 0);
  nHx_.assign(n, 0);
  hpos_.assign(n, -1);
  std::vector<double> deg(n, 0.0);

  for (int i = 0; i < n; i++)
    if (els_[i] != "H") {
      hpos_[i] = (int)heavy_.size();
      heavy_.push_back(i);
    }

  for (const RawBond& b : r.bonds) {
    const bool ha = els_[b.a] == "H", hb = els_[b.b] == "H";
    if (ha || hb) {
      // 수소는 원자로 세지 않는다. 붙은 중원자의 수소 수만 올린다.
      const int hv = hb ? b.a : b.b;
      nH_[hv]++;
      nHx_[hv]++;
      deg[hv] += 1.0;
      continue;
    }
    bo_[{std::min(b.a, b.b), std::max(b.a, b.b)}] = b.order;
    deg[b.a] += b.order;
    deg[b.b] += b.order;
    nbr_[b.a].push_back(b.b);
    nbr_[b.b].push_back(b.a);
    bonds_.push_back({b.a, b.b});
  }
  // 이웃은 원자 번호 오름차순으로 둔다. 결합 파일 순서로 두면 "마지막
  // 이웃" 을 보는 분기와 MPEOE 전하가 2014 출력과 어긋난다.
  for (auto& x : nbr_) std::sort(x.begin(), x.end());

  for (int i : heavy_) {
    // 형식전하가 원자가를 바꾼다. N+ 는 4, O- 는 1 이다. 탄소
    // 양이온/음이온은 둘 다 3 이라 -abs(fc) 를 쓴다.
    const int base = valence(els_[i]);
    const int v = (els_[i] == "N" || els_[i] == "O") ? base + fcs_[i]
                                                     : base - std::abs(fcs_[i]);
    nH_[i] += std::max(0, v - (int)std::lround(deg[i]));
  }
  build_rings();

  // 혼성. 고리 등급과 무관하므로 뒤에 둔다.
  //   삼중결합 있거나 이중결합 2개 이상 -> sp
  //   이중결합 1개 -> sp2, 단 나이트로 N·아자이드 말단 N 은 sp
  //   이중결합 0개 -> sp3, 단 나이트로/N-옥사이드 O 와 N(+1) 은 sp2
  hyb_.assign(els_.size(), 0);
  for (int i : heavy_) {
    int nd = 0, nt = 0, ns = 0;
    bool neg1 = false;
    for (int j : nbr_[i]) {
      const int o = order(i, j);
      if (o == 2) nd++;
      if (o == 3) nt++;
      if (o == 1) {
        ns++;
        if (fcs_[j] == -1) neg1 = true;
      }
    }
    const bool isN = els_[i] == "N", isO = els_[i] == "O";
    if (nt >= 1 || nd >= 2) {
      hyb_[i] = 1;
    } else if (nd == 1) {
      bool pos1 = false;
      for (int j : nbr_[i])
        if (fcs_[j] == 1) pos1 = true;
      if (isN && fcs_[i] == 1 && neg1) hyb_[i] = 1;      // 나이트로 N
      else if (isN && fcs_[i] == -1 && pos1) hyb_[i] = 1;  // 아자이드 말단
      else hyb_[i] = 2;
    } else if (ns < 1) {
      hyb_[i] = 3;
    } else if (isO && fcs_[i] == -1 && nbr_[i].size() == 1 &&
               fcs_[nbr_[i][0]] == 1) {
      hyb_[i] = 2;                                      // 나이트로·N-옥사이드 O
    } else if (isN && fcs_[i] == 1 && neg1) {
      hyb_[i] = 2;
    } else {
      hyb_[i] = 3;
    }
  }
}

int Mol::bondcls(int i, int j) const {
  auto it = bondcls_.find({std::min(i, j), std::max(i, j)});
  return it == bondcls_.end() ? 0 : it->second;
}

int Mol::bond_auxclass(int i, int j) const {
  auto it = bond_auxclass_.find({std::min(i, j), std::max(i, j)});
  return it == bond_auxclass_.end() ? 0 : it->second;
}

bool Mol::rbond(int i, int j) const {
  return rbond_.count({std::min(i, j), std::max(i, j)}) != 0;
}

int Mol::total_nH() const {
  int s = 0;
  for (int i = 0; i < (int)els_.size(); i++) s += nH_[i];
  return s;
}

int Mol::order(int i, int j) const {
  auto it = bo_.find({std::min(i, j), std::max(i, j)});
  return it == bo_.end() ? 0 : it->second;
}

}  // namespace gsi
