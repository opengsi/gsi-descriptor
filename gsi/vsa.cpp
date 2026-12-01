// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "vsa.h"

#include <map>
#include <string>

namespace gsi {

namespace {

const double FOUR_PI = 12.566370614359172;
const double TWO_PI = 6.283185307179586;
const double R_H_VDW = 1.2;
const double R_H_COV = 0.23;

// 원소 번호로 찾는 반경 표 두 벌 (104칸씩). 공유반경과 vdW 반경이다.
const double COV[104] = {
    0,    0.23, 0.37, 0.68, 0.35, 0.83, 0.68, 0.68, 0.68, 0.64, 0.8,
    0.97, 1.1,  1.35, 1.2,  1.05, 1.02, 0.99, 1,    1.33, 0.99, 1.44,
    1.47, 1.33, 1.35, 1.35, 1.34, 1.33, 1.5,  1.52, 1.45, 1.22, 1.17,
    1.21, 1.22, 1.21, 1.15, 1.47, 1.12, 1.78, 1.56, 1.48, 1.47, 1.35,
    1.4,  1.45, 1.5,  1.59, 1.69, 1.63, 1.46, 1.46, 1.47, 1.4,  1.26,
    1.67, 1.34, 1.87, 1.83, 1.82, 1.81, 1.8,  1.8,  1.99, 1.79, 1.76,
    1.75, 1.74, 1.73, 1.72, 1.94, 1.72, 1.57, 1.43, 1.37, 1.35, 1.37,
    1.32, 1.5,  1.5,  1.7,  1.55, 1.54, 1.54, 1.68, 1.46, 1.46, 1.46,
    1.9,  1.88, 1.79, 1.61, 1.58, 1.55, 1.53, 1.51, 1.46, 1.46, 1.46,
    1.46, 1.46, 1.46, 1.46, 1.46};
const double VDW[104] = {
    0,    1.2,  1.22, 1.52, 1.7,  2.08, 1.85, 1.54, 1.4,  1.35, 1.6,
    2.31, 1.73, 2.05, 2,    1.9,  1.85, 1.81, 1.91, 2.31, 1.97, 1.7,
    1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,
    2,    2,    2.1,  2.1,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,
    1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  2.2,  2.2,  2.15, 2.16,
    1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,
    1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,
    1.72, 1.66, 1.55, 1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,
    1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,  1.7,
    1.7,  1.7,  1.7,  1.7,  1.7};

// 반경 표가 아는 원소 번호. 모르면 탄소로 떨어진다.
int znum(const std::string& e) {
  static const std::map<std::string, int> Z = {
      {"H", 1},  {"He", 2}, {"Li", 3}, {"Be", 4}, {"B", 5},  {"C", 6},
      {"N", 7},  {"O", 8},  {"F", 9},  {"Ne", 10}, {"Na", 11}, {"Mg", 12},
      {"Al", 13}, {"Si", 14}, {"P", 15}, {"S", 16}, {"Cl", 17}, {"Ar", 18},
      {"K", 19}, {"Ca", 20}, {"As", 33}, {"Se", 34}, {"Br", 35}, {"Kr", 36},
      {"I", 53}, {"Xe", 54}};
  auto it = Z.find(e);
  return it == Z.end() ? 6 : it->second;
}

// 소수성 분기별로 **중원자 면적과 수소 면적이 가는 칸이 다르다**.
// `UNS_HSAT` 가 특이하다 — 중원자 면적은 unsat 으로, 수소 면적은 sat 으로
// 간다. 이렇게 나누지 않으면 `2D_VSA_hydrophobic_sat` 가 2014 출력과
// 4/176 만 맞는다.
enum Slot { NONE = -1, SAT = 0, UNS = 1, POL = 2, OTH = 3 };

struct Pair2 { Slot a, h; };

Pair2 hydrophobic_vsa(const Mol& m, int a, const IonCtx& ic) {
  const int Z = znum(m.els()[a]);
  const int pc = ic.ion_charge[a];
  const auto& nb = m.nbr(a);
  const int deg = (int)nb.size();
  int nd = 0, nt = 0, ns = 0;
  for (int x : nb) {
    const int o = m.order(a, x);
    if (o == 2) nd++;
    if (o == 3) nt++;
    if (o == 1) ns++;
  }
  // 총 수소 수 (파일에 적힌 것과 암시적인 것을 모두 센다)
  const int nHi = m.nH(a);
  const Pair2 BOTH_POL{POL, POL};   // 둘 다 polar (전하·N·O·할로겐 등)
  const Pair2 BOTH_SAT{SAT, SAT};   // 둘 다 sat
  const Pair2 UNS_HSAT{UNS, SAT};   // 중원자 unsat · 수소 sat
  const Pair2 SAT_NOH{SAT, NONE};   // 중원자 sat · 수소 면적 버림
  const Pair2 UNS_NOH{UNS, NONE};   // 중원자 unsat · 수소 면적 버림
  const Pair2 BOTH_OTH{OTH, OTH};   // 둘 다 other (나머지 원소)
  const Pair2 OTH_NOH{OTH, NONE};   // 중원자 other · 수소 면적 버림
  const Pair2 DROP{NONE, NONE};
  auto si_tail = [&]() { return (nd > 0 || nt > 0) ? UNS_HSAT : BOTH_SAT; };
  auto has_no = [&]() {
    for (int x : nb)
      if (m.els()[x] == "N" || m.els()[x] == "O") return true;
    return false;
  };
  auto one_of = [](int z, std::initializer_list<int> s) {
    for (int x : s)
      if (x == z) return true;
    return false;
  };

  if (Z == 2) return pc == 0 ? SAT_NOH : DROP;
  if (one_of(Z, {3, 4, 11, 12, 19, 20, 37, 38, 55, 56, 87, 88}))
    return Pair2{POL, NONE};
  if (Z == 6) {
    if (pc != 0) return BOTH_POL;
    const bool arom = m.arclass(a) >= 1 || m.auxclass(a) == 1;
    if (arom && deg == 3 && nHi == 0) return has_no() ? OTH_NOH : UNS_NOH;
    if (nd == 1 && deg == 3 && nHi == 0) return has_no() ? OTH_NOH : UNS_NOH;
    if ((nd != 2 && (nt != 1 || ns != 1)) || nHi != 0) return si_tail();
    return OTH_NOH;
  }
  if (Z == 7)
    return ((nd != 2 && (nt != 1 || ns != 1)) || pc != 1) ? BOTH_POL : BOTH_OTH;
  if (Z == 8) return BOTH_POL;
  if (one_of(Z, {9, 17, 35, 53}))
    return (pc == 0 && deg == 1) ? SAT_NOH : BOTH_POL;
  if (Z == 10 || Z == 36) return pc == 0 ? SAT_NOH : DROP;
  if (Z == 14) return pc == 0 ? si_tail() : BOTH_POL;
  if (Z == 15 || Z == 33) {
    if (nd < 1 && nt < 1) return pc == 0 ? BOTH_SAT : BOTH_POL;
    return pc == 0 ? UNS_HSAT : BOTH_POL;
  }
  if (Z == 16 || Z == 34) {
    if (nd == 1 && pc == 0) return UNS_HSAT;
    if (nd != 2 && (nt != 1 || ns != 1)) return pc == 0 ? BOTH_SAT : BOTH_POL;
    return pc != 0 ? BOTH_POL : BOTH_OTH;
  }
  if (Z == 18 || Z == 54 || Z == 86) return pc == 0 ? SAT_NOH : BOTH_OTH;
  return BOTH_OTH;
}

}  // namespace

Areas areas(const Mol& m) {
  const int n = (int)m.els().size();
  Areas r;
  r.a.assign(n, 0.0);
  r.h.assign(n, 0.0);
  for (int a : m.heavy()) {
    const int z = znum(m.els()[a]);
    const double Ri = VDW[z], ri = COV[z];
    double t = FOUR_PI * Ri * Ri;
    for (int b : m.nbr(a)) {
      const int zj = znum(m.els()[b]);
      const double Rj = VDW[zj], rj = COV[zj];
      const double d = ri + rj;
      const double h = (Ri * Ri - Rj * Rj + d * d) / (2.0 * d);
      t -= TWO_PI * Ri * (Ri - h);
    }
    const int nH = m.nH(a);
    const double d = ri + R_H_COV;
    if (nH) {
      const double h = (Ri * Ri - R_H_VDW * R_H_VDW + d * d) / (2.0 * d);
      t -= nH * TWO_PI * Ri * (Ri - h);
    }
    r.a[a] = t > 0.0 ? t : 0.0;
    const double hp = (R_H_VDW * R_H_VDW - Ri * Ri + d * d) / (2.0 * d);
    const double one =
        FOUR_PI * R_H_VDW * R_H_VDW - TWO_PI * R_H_VDW * (R_H_VDW - hp);
    r.h[a] = nH * one;
  }
  return r;
}

Desc vsa_descriptors(const Mol& m, const TypeCodes& tc, const IonCtx& ic) {
  const Areas ar = areas(m);
  double slot[4] = {0, 0, 0, 0};          // sat · unsat · polar · other
  double don = 0, acc = 0;
  double pos_a = 0, neg_a = 0, pos_c = 0, neg_c = 0;
  for (int a : m.heavy()) {
    const Pair2 p = hydrophobic_vsa(m, a, ic);
    if (p.a != NONE) slot[p.a] += ar.a[a];
    if (p.h != NONE) slot[p.h] += ar.h[a];
    const int hb = hb_code(m, a, tc, ic);
    // 공여자와 수용자는 **서로 배타가 아니다** (코드 3 은 둘 다다)
    if (hb == 1 || hb == 3) don += ar.a[a] + ar.h[a];
    if (hb == 2 || hb == 3) acc += ar.a[a];
    const int k = ic.code[a] % 10;
    if (k == 1) {
      pos_a += ar.a[a];
      if (ic.ion_charge[a] > 0) pos_c += ar.a[a];
    } else if (k == 2) {
      neg_a += ar.a[a];
      if (ic.ion_charge[a] < 0) neg_c += ar.a[a];
    }
  }
  const double hyd = slot[UNS] + slot[SAT];
  const double hball = don + acc;
  const double chg = neg_a + pos_a;

  Desc d;
  d.push_back({"2D_VSA_hydrophobic_sat", slot[SAT]});
  d.push_back({"2D_VSA_hydrophobic_unsat", slot[UNS]});
  d.push_back({"2D_VSA_polar", slot[POL]});
  d.push_back({"2D_VSA_other", slot[OTH]});
  d.push_back({"2D_VSA_hydrophobic", hyd});
  d.push_back({"2D_VSA_Hbond_donor", don});
  d.push_back({"2D_VSA_Hbond_acceptor", acc});
  d.push_back({"2D_VSA_Hbond_all", hball});
  d.push_back({"2D_VSA_positive_chargable_groups", pos_a});
  d.push_back({"2D_VSA_negative_chargable_groups", neg_a});
  d.push_back({"2D_VSA_positive_charged_groups", pos_c});
  d.push_back({"2D_VSA_negative_charged_groups", neg_c});
  d.push_back({"2D_VSA_chargable_groups", chg});

  // `Fraction_of_2D_VSA_*` 의 분모는 **전체 VSA** = sum(A) + sum(H)
  double tot = 0.0;
  for (int a : m.heavy()) tot += ar.a[a] + ar.h[a];
  struct F { const char* nm; double v; };
  const F fr[] = {{"hydrophobic", hyd},
                  {"hydrophobic_sat", slot[SAT]},
                  {"hydrophobic_unsat", slot[UNS]},
                  {"polar", slot[POL]},
                  {"Hbond_all", hball},
                  {"Hbond_donor", don},
                  {"Hbond_acceptor", acc},
                  {"chargable_groups", chg},
                  {"positive_chargable_groups", pos_a},
                  {"negative_chargable_groups", neg_a}};
  for (const F& f : fr)
    d.push_back({std::string("Fraction_of_2D_VSA_") + f.nm,
                 tot ? f.v / tot : 0.0});
  return d;
}

}  // namespace gsi
