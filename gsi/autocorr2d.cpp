// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "autocorr2d.h"

#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "charge.h"
#include "estate.h"

namespace gsi {

namespace {

double look(const std::map<std::string, double>& t, const std::string& e,
            double dflt) {
  auto it = t.find(e);
  return it == t.end() ? dflt : it->second;
}

const std::map<std::string, double>& chi_tab() {
  static const std::map<std::string, double> T = {
      {"H", 2.20}, {"B", 2.04},  {"C", 2.55},  {"N", 3.04}, {"O", 3.44},
      {"F", 3.98}, {"Si", 1.90}, {"P", 2.19},  {"S", 2.58}, {"Cl", 3.16},
      {"Se", 2.55}, {"Br", 2.96}, {"I", 2.66}};
  return T;
}

// 2014 데이터에서 lag0 = sum w^2 로 직접 풀어낸 값
const std::map<std::string, double>& mass_tab() {
  static const std::map<std::string, double> T = {
      {"H", 1.00794},  {"B", 10.811},     {"C", 12.011},   {"N", 14.0067},
      {"O", 15.9994},  {"F", 18.998403},  {"Si", 28.0855}, {"P", 30.973762},
      {"S", 32.06},    {"Cl", 35.453},    {"Se", 78.96},   {"Br", 79.904},
      {"I", 126.90447}};
  return T;
}

// `charge_desc.VDW` 를 원소 이름으로 바로 끌어쓴다 (모르는 원소는 탄소)
const std::map<std::string, double>& vdw_tab() {
  static const std::map<std::string, double> T = {
      {"H", 1.2},  {"B", 2.08},  {"C", 1.85},  {"N", 1.54}, {"O", 1.4},
      {"F", 1.35}, {"Si", 2.0},  {"P", 1.9},   {"S", 1.85}, {"Cl", 1.81},
      {"Se", 2.0}, {"Br", 2.1},  {"I", 2.15}};
  return T;
}

// 원소별 Miller 편극률 상수 (하위 분기가 없는 것들)
const std::map<std::string, double>& pol_tab() {
  static const std::map<std::string, double> T = {
      {"He", 0.664}, {"Be", 0.007}, {"B", 1.280},  {"F", 0.296},
      {"Ne", 0.972}, {"Na", 0.187}, {"Al", 6.856}, {"Si", 3.360},
      {"P", 1.538},  {"Cl", 2.315}, {"Ar", 2.158}, {"Se", 2.251},
      {"Br", 3.013}, {"I", 5.415}};
  return T;
}

// 보조 코드 1 (아닐린형 N) 을 받는 원자 집합 — **편극률 전용** 지역
// 규칙이다. 공용 지도 `aux_code_map` 은 이 값을 주지 않으므로 같은 보조
// 코드라도 편극률과 다른 소비자(CATS · 수소결합) 가 보는 값이 다르다.
// 공용 지도(`aux_code_map`) 에 넣으면 피롤형 N 이 CATS 수용자에서 빠져 18
// 레코드가 어긋나고, 빼면 편극률이 어긋난다. 2014 출력은 두 쪽이 이 값을
// 서로 다르게 본 결과와 맞으므로 여기서만 쓴다. 아래 두 규칙(방향족
// 이웃 → 1, 아마이드/아미딘 N 은 제외) 을 합쳐야 176/176 이다.
std::set<int> polar_aux_one(const Mol& m) {
  std::set<int> one;
  for (const auto& b : m.bonds())
    for (int k = 0; k < 2; k++) {
      const int N = k ? b.second : b.first;
      const int Ar = k ? b.first : b.second;
      if (m.els()[N] != "N") continue;
      if (m.arclass(N) != 0 || m.auxclass(N) != 0) continue;
      bool allsingle = true;
      for (int x : m.nbr(N))
        if (m.order(N, x) != 1) { allsingle = false; break; }
      if (!allsingle) continue;
      if (m.arclass(Ar) > 0 || m.auxclass(Ar) == 1) one.insert(N);
    }
  // 아마이드/아미딘 N 은 `aux_code` 가 2 가 된다 -> 1 에서 빠진다
  for (const auto& b : m.bonds()) {
    if (m.order(b.first, b.second) != 1) continue;
    for (int k = 0; k < 2; k++) {
      const int N = k ? b.second : b.first;
      const int Cc = k ? b.first : b.second;
      if (m.els()[N] != "N" || m.els()[Cc] != "C") continue;
      std::vector<int> dbl;
      for (int x : m.nbr(Cc))
        if (m.order(Cc, x) == 2) dbl.push_back(x);
      if (dbl.size() == 1 && m.els()[dbl[0]] == "N") one.erase(N);
    }
  }
  return one;
}

std::vector<double> polarizability(const Mol& m, const TypeCodes& tc,
                                   const std::set<int>& aux_one) {
  std::map<int, int> nring;      // 등급 1~5 고리에 몇 번 들어가는가
  for (size_t ri = 0; ri < m.rings().size(); ri++) {
    const int cl = m.ringcls((int)ri);
    if (cl < 1 || cl > 5) continue;
    for (int v : m.rings()[ri]) nring[v]++;
  }
  std::vector<double> out;
  for (int a : m.heavy()) {
    const std::string& el = m.els()[a];
    int ns = 0, nd = 0, nt = 0;
    for (int x : m.nbr(a)) {
      const int ord = m.order(a, x);
      if (ord == 1) ns++;
      else if (ord == 2) nd++;
      else if (ord == 3) nt++;
    }
    double v;
    if (el == "C") {                                      // Z=6
      if (nt == 1) v = 1.283;
      else if (nring.count(a) && nring[a] >= 2) v = 1.896;  // 융합 고리 C
      else if (nd < 1) v = 1.061;
      else v = 1.352;
    } else if (el == "N") {                               // Z=7
      if (nt == 1) v = 0.956;
      else if (m.arclass(a) == 2 || aux_one.count(a)) v = 1.090;
      else if (nd < 1) v = 0.964;
      else v = 1.030;
    } else if (el == "O") {                               // Z=8
      if (m.arclass(a) == 2 || tc.type_code[a] == 0xa) v = 0.274;
      else if (nd == 1) v = 0.569;
      else v = 0.637;
    } else if (el == "S") {                               // Z=16
      if (m.arclass(a) < 1 && !(nd == 2 && ns == 0))
        v = (nd == 1 && ns == 0) ? 3.729 : 3.000;
      else v = 2.700;
    } else {
      v = look(pol_tab(), el, 0.0);
    }
    out.push_back(v);
  }
  return out;
}

}  // namespace

std::vector<double> polarizability_weights(const Mol& m,
                                           const TypeCodes& tc) {
  return polarizability(m, tc, polar_aux_one(m));
}

Desc autocorr2d_descriptors(const Mol& m, const TypeCodes& tc) {
  const auto D = heavy_dist(m);
  const auto& hv = m.heavy();
  const EState es = estate(m);
  Desc o;
  char nm[80];

  // 한 가중치의 43개를 찍는다. `Auto_Moran` 에 geary 를, `Auto_Geary` 에
  // moran 을 넣는다 — 2014 출력의 이름이 서로 바뀌어 있다 (머리 주석).
  auto emit = [&](const char* tag, const AutoCorr& ac, const MoranGeary& mg,
                  const AutoCorr* avg_src) {
    const AutoCorr& av = avg_src ? *avg_src : ac;
    for (int lag = 0; lag <= 10; lag++) {
      std::snprintf(nm, sizeof nm, "Auto_Moreau_Bruto_%02d_%s", lag, tag);
      o.push_back({nm, ac.tot[lag]});
      std::snprintf(nm, sizeof nm, "Auto_Moreau_Bruto_%02d_%s_average", lag,
                    tag);
      o.push_back({nm, av.avg[lag]});
      std::snprintf(nm, sizeof nm, "Auto_Moran_%02d_%s", lag, tag);
      o.push_back({nm, mg.geary[lag]});
      if (lag >= 1) {
        std::snprintf(nm, sizeof nm, "Auto_Geary_%02d_%s", lag, tag);
        o.push_back({nm, mg.moran[lag]});
      }
    }
  };

  std::vector<double> w;
  for (int a : hv) w.push_back(look(vdw_tab(), m.els()[a], 1.85));
  const AutoCorr acv = autocorr(w, D);
  const MoranGeary mgv = moran_geary(w, D);
  emit("VDW_radius", acv, mgv, nullptr);

  w.clear();
  for (int a : hv) w.push_back(look(chi_tab(), m.els()[a], 2.55));
  emit("electronegativity", autocorr(w, D), moran_geary(w, D), nullptr);

  w.clear();
  for (int a : hv) w.push_back(look(mass_tab(), m.els()[a], 12.011));
  emit("mass", autocorr(w, D), moran_geary(w, D), nullptr);

  // `E_state` 자리에는 vdW 자기상관을 찍는다 (머리 주석). `_average` 만
  // 진짜 E-state 다 (`Auto_Moreau_Bruto_NN_E_state_average`).
  const AutoCorr ace = autocorr(es.S, D);
  emit("E_state", acv, mgv, &ace);

  const auto wp = polarizability_weights(m, tc);
  emit("polarizability", autocorr(wp, D), moran_geary(wp, D), nullptr);
  return o;
}

}  // namespace gsi
