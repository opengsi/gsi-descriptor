// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "counts.h"

#include <cstring>
#include <map>

#include "estate.h"
#include "tab3d.h"

#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <utility>

namespace gsi {

double molecular_weight(const Mol& m) {
  std::map<int, long long> cnt;
  for (int a : m.heavy()) {
    cnt[znum(m.els()[a])] += 1;
    cnt[1] += m.nH(a);
  }
  double mw = 0.0;
  for (const auto& kv : cnt) mw += (double)kv.second * tab3d(MASS3D, kv.first);
  unsigned char b[8];
  std::memcpy(b, &mw, 8);
  std::memset(b, 0, 4);                       // 하위 32비트를 지운다 (2014 출력)
  std::memcpy(&mw, b, 8);
  return mw;
}


namespace {
const std::set<std::string> ORGANIC = {"C", "N", "O", "F", "P",
                                       "S", "Cl", "Br", "I"};
// `No_group_IA_IIA_atoms` · `No_inert_gas` 가 세는 1·2족과 비활성기체.
const std::set<std::string> IA_IIA = {"Li", "Be", "Na", "Mg", "K",  "Ca",
                                      "Rb", "Sr", "Cs", "Ba", "Fr", "Ra"};
const std::set<std::string> INERT = {"He", "Ne", "Ar", "Kr", "Xe", "Rn"};
}  // namespace

bool is_arom_bond(const Mol& m, int a, int b) {
  return m.bondcls(a, b) > 0 || m.bond_auxclass(a, b) == 1;
}

Desc counts_rings(const Mol& m) {
  const int nH = m.total_nH();
  const int na = (int)m.heavy().size();
  const int nb = (int)m.bonds().size();
  const int nring = (int)m.rings().size();

  int ndbl = 0, ntri = 0, narom_b = 0;
  for (const auto& e : m.bonds()) {
    const bool ar = is_arom_bond(m, e.first, e.second);
    const int o = m.order(e.first, e.second);
    if (ar) narom_b++;
    else if (o == 2) ndbl++;
    else if (o == 3) ntri++;
  }
  int narom_a = 0;
  for (int i : m.heavy())
    if (m.arclass(i) >= 1 || m.auxclass(i) == 1) narom_a++;

  std::map<int, int> rsz;
  int nabove7 = 0, naromring = 0;
  for (size_t ri = 0; ri < m.rings().size(); ri++) {
    const int k = (int)m.rings()[ri].size();
    rsz[k]++;
    if (k > 6) nabove7++;
    const int c = m.ringcls(ri);
    if (c >= 1 && c <= 4) naromring++;
  }

  Desc d;
  d.push_back({"No_double_bonds", (double)ndbl});
  d.push_back({"No_triple_bonds", (double)ntri});
  d.push_back({"No_aromatic_bonds", (double)narom_b});
  d.push_back({"No_single_bonds",
               (double)(nH + nb - (ndbl + ntri + narom_b))});
  // No_components = 고리수 - 결합수 + 원자수 (순환 공식)
  d.push_back({"No_components", (double)(nring - nb + na)});
  d.push_back({"No_Rings", (double)nring});
  d.push_back({"No_Aromatic_rings", (double)naromring});
  d.push_back({"No_ring_above_7", (double)nabove7});
  for (int k = 3; k <= 10; k++) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "No_ring_%02d", k);
    auto it = rsz.find(k);
    d.push_back({buf, (double)(it == rsz.end() ? 0 : it->second)});
  }
  d.push_back({"Fraction_of_aromatic_atoms",
               (nH + na) ? (double)narom_a / (double)(nH + na) : 0.0});
  return d;
}

namespace {

// 원소쌍 (e1, e2) 결합 수. kind 1/2/3 = 단일/이중/삼중(비방향족),
// 4 = 방향족(결합차수 무관).
int pair_count(const Mol& m, const std::string& e1, const std::string& e2,
               int kind) {
  int n = 0;
  for (const auto& e : m.bonds()) {
    const std::string& ea = m.els()[e.first];
    const std::string& eb = m.els()[e.second];
    if (!((ea == e1 && eb == e2) || (ea == e2 && eb == e1))) continue;
    const bool ar = is_arom_bond(m, e.first, e.second);
    if (kind == 4) {
      if (ar) n++;
    } else if (!ar && m.order(e.first, e.second) == kind) {
      n++;
    }
  }
  return n;
}

// 원소에 붙은 수소 총수.
int h_count(const Mol& m, const std::string& el) {
  int n = 0;
  for (int i : m.heavy())
    if (m.els()[i] == el) n += m.nH(i);
  return n;
}

}  // namespace

Desc counts_pairs(const Mol& m) {
  struct P { const char* nm; const char* e1; const char* e2; int k; };
  static const P PAIRS[] = {
      {"CsC", "C", "C", 1},   {"CdC", "C", "C", 2},   {"CtC", "C", "C", 3},
      {"CaC", "C", "C", 4},
      {"CsN", "C", "N", 1},   {"CdN", "C", "N", 2},   {"CtN", "C", "N", 3},
      {"CaN", "C", "N", 4},
      {"CsO", "C", "O", 1},   {"CdO", "C", "O", 2},   {"CaO", "C", "O", 4},
      {"CsP", "C", "P", 1},   {"CdP", "C", "P", 2},
      {"CsS", "C", "S", 1},   {"CdS", "C", "S", 2},   {"CaS", "C", "S", 4},
      {"CsSi", "C", "Si", 1}, {"CdSi", "C", "Si", 2}, {"CtSi", "C", "Si", 3},
      {"NsN", "N", "N", 1},   {"NsO", "N", "O", 1},   {"NdO", "N", "O", 2},
      {"OsO", "O", "O", 1},
      {"PsO", "P", "O", 1},   {"PdO", "P", "O", 2},   {"PsP", "P", "P", 1},
      {"SsO", "S", "O", 1},   {"SdO", "S", "O", 2},   {"SsS", "S", "S", 1},
      {"SisSi", "Si", "Si", 1}};
  Desc d;
  for (const P& p : PAIRS)
    d.push_back({std::string("No_") + p.nm,
                 (double)pair_count(m, p.e1, p.e2, p.k)});
  for (const auto& p : {std::pair<const char*, const char*>{"CsH", "C"},
                        {"NsH", "N"}, {"OsH", "O"},
                        {"PsH", "P"}, {"SsH", "S"}, {"SisH", "Si"}})
    d.push_back({std::string("No_") + p.first, (double)h_count(m, p.second)});
  // No_CsX = C-I + C-Br + C-Cl + C-F 단일결합
  int csx = 0;
  for (const char* x : {"I", "Br", "Cl", "F"}) csx += pair_count(m, "C", x, 1);
  d.push_back({"No_CsX", (double)csx});

  // 회전가능 결합과 그 파생
  const int nH = m.total_nH();
  const int nb = (int)m.bonds().size();
  const int nrot = rotatable(m);
  d.push_back({"No_Rotatable_bonds", (double)nrot});
  // No_Rigid_bonds = No_Total_bonds - No_Rotatable_bonds
  d.push_back({"No_Rigid_bonds", (double)(nH + nb - nrot)});
  d.push_back({"Fraction_of_Rotatable_bonds",
               (nH + nb) ? (double)nrot / (double)(nH + nb) : 0.0});
  return d;
}

Desc counts_basic(const Mol& m) {
  const int nH = m.total_nH();
  const int na = (int)m.heavy().size();
  const int nb = (int)m.bonds().size();

  std::map<std::string, int> cnt;
  for (int i : m.heavy()) cnt[m.els()[i]]++;

  auto get = [&](const std::string& e) {
    auto it = cnt.find(e);
    return it == cnt.end() ? 0 : it->second;
  };
  auto sum_set = [&](const std::set<std::string>& s) {
    int t = 0;
    for (const auto& e : s) t += get(e);
    return t;
  };

  int n_err = 0;
  for (const auto& kv : cnt)
    if (atomic_number(kv.first) == 0) n_err += kv.second;

  Desc d;
  d.push_back({"No_Total_atoms", (double)(nH + na)});
  d.push_back({"No_H", (double)nH});
  d.push_back({"No_Total_bonds", (double)(nH + nb)});
  d.push_back({"No_group_IA_IIA_atoms", (double)sum_set(IA_IIA)});
  d.push_back({"No_inert_gas", (double)sum_set(INERT)});
  d.push_back({"No_inorganic_atoms", (double)(na - sum_set(ORGANIC))});
  d.push_back({"No_error_atoms", (double)n_err});
  for (const char* e : {"C", "N", "O", "P", "S", "F", "Cl", "Br", "I", "Al",
                        "B", "Se", "Si"})
    d.push_back({std::string("No_") + e, (double)get(e)});
  // 고리를 안 보므로 원소 계수와 같이 낸다.
  d.push_back({"Fraction_of_hetero_atoms",
               (nH + na) ? (double)(na - get("C")) / (double)(nH + na) : 0.0});
  return d;
}

}  // namespace gsi
