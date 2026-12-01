// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "struct2d.h"

#include <algorithm>
#include <vector>

namespace gsi {

namespace {

double get(const std::map<std::string, double>& c, const char* k) {
  auto it = c.find(k);
  return it == c.end() ? 0.0 : it->second;
}

// 고리 유형 코드 1~4 (고리가 없으면 0). 규칙은 `struct2d.h` 참고
int ring_kind(const Mol& m) {
  std::map<int, int> rdeg;
  for (const auto& r : m.rings())
    for (int a : r) rdeg[a]++;
  int code = 0;
  for (const auto& r : m.rings()) {
    bool fused = false, het = false;
    for (int a : r) {
      if (rdeg[a] > 1) fused = true;
      if (m.els()[a] != "C") het = true;
    }
    if (fused) {
      if (het) code = 4;
      else if (code != 4) code = 3;
    } else if (het && code != 3 && code != 4) {
      code = 2;
    }
  }
  if (code == 0 && !m.rings().empty()) code = 1;
  return code;
}

// `Counts_of_reactive_group` 이 더하는 23 개
const char* REACTIVE[23] = {
    "No_alpha_halocarbonyl_compounds", "No_peroxides", "No_epoxides",
    "No_beta_heterosubstituted_carbonyls", "No_michael_acceptors",
    "No_imines", "No_aliphatic_thioesters", "No_aliphatic_esters",
    "No_aliphatic_ketones", "No_perhalo_ketones", "No_halopyrimidines",
    "No_dicarbonyl_groups", "No_hetero_hetero_single_bonds",
    "No_long_alkyl_chain_above_C8", "No_phosphonate_esters",
    "No_sulfonate_esters", "No_aziridines", "No_alkyl_halides",
    "No_sulfonyl_halides", "No_acyl_halide_groups", "No_aldehyde_groups",
    "No_acid_anhydride_groups", "No_nitro_groups"};

}  // namespace

Desc struct2d_descriptors(const Mol& m,
                          const std::map<std::string, double>& c) {
  Desc o;
  // **항상 0** (머리 주석)
  o.push_back({"Aliphatic_alkanes_alkenes_alkynes", 0.0});

  const int k = ring_kind(m);
  o.push_back({"Monocyclic_compounds_carbocycles", k == 1 ? 1.0 : 0.0});
  o.push_back({"Monocyclic_compounds_heterocycles", k == 2 ? 1.0 : 0.0});
  o.push_back({"Polycyclic_compounds_carbocycles", k == 3 ? 1.0 : 0.0});
  o.push_back({"Polycyclic_compounds_heterocycles", k == 4 ? 1.0 : 0.0});

  double rg = 0.0;
  for (const char* n : REACTIVE) rg += get(c, n);
  o.push_back({"Counts_of_reactive_group", rg});

  // ---- 산소평형. 분자량은 **원자번호 오름차순 합**이고 하위 32비트를
  // 0 으로 지운 값이다 (`counts.h:molecular_weight`). 메테인에서 `Oxygen_balance_original` 이
  // -398.937828 이 아니라 -398.938144 인 것으로 확정했다.
  const long long nC = (long long)get(c, "No_C");
  const long long nH = (long long)get(c, "No_H");
  const long long nO = (long long)get(c, "No_O");
  const double mw = molecular_weight(m);
  if (mw) {
    // nH/2 는 **정수 나눗셈** 이다
    o.push_back({"Oxygen_balance_original",
                 ((-2 * nC - nH / 2 + nO) * 1600) / mw});
    // OB100 은 **에스터·카복실산의 산소를 빼고** 센다. 아스피린(C9H8O4,
    // 에스터 1 + 산 1) 의 2014 값이 결정적이다.
    const long long ox = nO - (long long)get(c, "No_ester_groups") -
                         (long long)get(c, "No_carboxylic_acid_groups");
    o.push_back({"Oxygen_balance_OB100",
                 (((ox - nC) * 2 - nH) * 100.0) / mw});
  } else {
    o.push_back({"Oxygen_balance_original", 0.0});
    o.push_back({"Oxygen_balance_OB100", 0.0});
  }

  const double acc = get(c, "No_H_bond_acceptors");
  o.push_back({"Ratio_donors_to_acceptor",
               acc >= 1 ? get(c, "No_H_bond_donors") / acc : 0.0});
  return o;
}

}  // namespace gsi
