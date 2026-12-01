// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "bcut.h"

#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include "autocorr2d.h"
#include "charge.h"
#include "estate.h"
#include "slogp.h"

namespace gsi {

namespace {

double look(const std::map<std::string, double>& t, const std::string& e,
            double dflt) {
  auto it = t.find(e);
  return it == t.end() ? dflt : it->second;
}

}  // namespace

Desc bcut_descriptors(const Mol& m, const TypeCodes& tc) {
  // `autocorr2d.cpp` 와 같은 표를 쓴다 (질량의 Cl·S 가 비표준인 것 포함)
  static const std::map<std::string, double> MASS = {
      {"H", 1.00794},  {"B", 10.811},     {"C", 12.011},   {"N", 14.0067},
      {"O", 15.9994},  {"F", 18.998403},  {"Si", 28.0855}, {"P", 30.973762},
      {"S", 32.06},    {"Cl", 35.453},    {"Se", 78.96},   {"Br", 79.904},
      {"I", 126.90447}};
  static const std::map<std::string, double> VDW = {
      {"H", 1.2},  {"B", 2.08},  {"C", 1.85},  {"N", 1.54}, {"O", 1.4},
      {"F", 1.35}, {"Si", 2.0},  {"P", 1.9},   {"S", 1.85}, {"Cl", 1.81},
      {"Se", 2.0}, {"Br", 2.1},  {"I", 2.15}};
  static const std::map<std::string, double> CHI = {
      {"H", 2.20}, {"B", 2.04},  {"C", 2.55},  {"N", 3.04}, {"O", 3.44},
      {"F", 3.98}, {"Si", 1.90}, {"P", 2.19},  {"S", 2.58}, {"Cl", 3.16},
      {"Se", 2.55}, {"Br", 2.96}, {"I", 2.66}};

  const auto& hv = m.heavy();
  const int n = (int)hv.size();
  const EState es = estate(m);
  const SlogPContrib sc = slogp_contributions(m);

  std::vector<std::pair<const char*, std::vector<double>>> kinds;
  {
    std::vector<double> v;
    for (int a : hv) v.push_back(look(MASS, m.els()[a], 12.011));
    kinds.push_back({"mass", v});
  }
  kinds.push_back({"polarizability", polarizability_weights(m, tc)});
  {
    std::vector<double> v;
    for (int a : hv) v.push_back(look(VDW, m.els()[a], 1.85));
    kinds.push_back({"VDW_radius", v});
  }
  {
    std::vector<double> v;
    for (int a : hv) v.push_back(look(CHI, m.els()[a], 2.55));
    kinds.push_back({"electronegativity", v});
  }
  kinds.push_back({"E_state", es.S});
  {
    std::vector<double> v;
    for (int t = 0; t < n; t++)
      v.push_back(m.nH(hv[t]) * sc.slph[t] + sc.slp[t]);
    kinds.push_back({"SlogP", v});
  }
  {
    // 수소 기여 `smrh` 는 표준 표와 두 군데 다르다 — 질소의 수소는 H3 의
    // 1.112 가 아니라 0.9627, 알코올 O 의 수소는 H2 의 1.395 가 아니라
    // 1.112 다. 2014 출력의 SMR 자기상관·BCUT 이 이 값과 맞는다
    std::vector<double> v;
    for (int t = 0; t < n; t++)
      v.push_back(m.nH(hv[t]) * sc.smrh[t] + sc.smr[t]);
    kinds.push_back({"SMR", v});
  }

  const int half = n / 2;
  Desc o;
  char nm[64];
  for (const auto& k : kinds) {
    const auto ev = jacobi(burden(m, k.second));
    for (int t = 0; t < 5; t++) {
      if (t >= half) continue;
      std::snprintf(nm, sizeof nm, "BCUT_highest_eigenvalue_%02d_%s", t + 1,
                    k.first);
      o.push_back({nm, ev[ev.size() - 1 - t]});
      std::snprintf(nm, sizeof nm, "BCUT_lowest_eigenvalue_%02d_%s", t + 1,
                    k.first);
      o.push_back({nm, ev[t]});
    }
  }
  return o;
}

}  // namespace gsi
