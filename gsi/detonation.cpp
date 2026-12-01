// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "detonation.h"

#include <cmath>
#include <cstdio>
#include <map>

#include "ammon.h"
#include "benson.h"
#include "estate.h"
#include "tab3d.h"

namespace gsi {

namespace {
// 음수의 제곱근은 NaN 으로 둔다 (2014 출력은 `-1.#IND00` 을 찍는다)
double rsqrt(double x) { return x >= 0.0 ? std::sqrt(x) : std::nan(""); }

// 2014 출력의 `%f` 표기. 비유한값 표기가 glibc 와 다르다
std::string fmt(double v) {
  if (std::isnan(v)) return "-1.#IND00";
  if (std::isinf(v)) return v > 0 ? "1.#INF00" : "-1.#INF00";
  char b[64];
  std::snprintf(b, sizeof b, "%f", v);
  return b;
}

struct Prod {
  double n2, w, co, co2, cs, o2, extra;
};

// Kamlet-Jacobs 분해 생성물의 몰수
Prod products(int nC, int nH, int nN, int nO, int nF, int nCl) {
  Prod p = {nN * 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  if (nC < nO) {
    const int hrem = (nH - nF) - nCl;
    const int dO = nO - nC;
    if (dO < hrem / 2) {                    // 정수 나눗셈
      p.w = dO;
      p.co = nC;
      p.o2 = (hrem * 0.5 - nO) + p.co;
    } else {
      p.co = nO;
      p.w = hrem * 0.5;
      if (nC * 2 + p.w < p.co) {
        p.co2 = nC;
        p.cs = ((p.co * 2.0 - nH) + nF + nCl) * 0.25 - p.co2;
        p.co = 0.0;
      } else {
        p.co = (nC * 2.0 + p.w) - p.co;
        p.co2 = dO - p.w;
      }
    }
  } else {
    p.co = nO;
    p.o2 = ((nH - nF) - nCl) * 0.5;         // 물이 O2 칸에 들어간다
    p.extra = nC - nO;
  }
  return p;
}
}  // namespace

StrDesc detonation_descriptors(const Mol& m, const TypeCodes& tc) {
  StrDesc out;
  const HofResult B = benson_hof(m, tc);
  const HofResult S = salmon_hof(m, tc);
  if (!B.miss.empty()) {
    std::string s;
    for (const auto& g : group_strings(m, B.miss, B.code))
      s += (s.empty() ? "" : "\n") + g;
    out.push_back({"Benson_empty_atom_types", s});
  }
  if (!S.miss.empty()) {
    std::string s;
    for (const auto& g : group_strings(m, S.miss, S.code))
      s += (s.empty() ? "" : "\n") + g;
    out.push_back({"Salmon_empty_atom_types", s});
  }

  std::map<int, int> c;
  for (int a : m.heavy()) {
    c[znum(m.els()[a])] += 1;
    c[1] += m.nH(a);
  }
  if (c.count(0) && c[0]) return out;       // 알 수 없는 원소
  const int nC = c[6], nH = c[1], nN = c[7];
  const int nO = c[8], nF = c[9], nCl = c[17];
  if (nC + nN + nO + nF + nCl != (int)m.heavy().size()) return out;

  const Prod p = products(nC, nH, nN, nO, nF, nCl);
  double q = 0.0;
  q += p.n2 * 0.0;
  const double m_n2 = p.n2 * 29.0134;
  q -= p.w * 68.3174;
  q -= p.co * 26.4157;
  const double m_co = p.co * 28.0104;
  q -= p.co2 * 94.0518;
  const double m_co2 = p.co2 * 44.0098;
  q += p.cs * 0.0;
  const double m_c = p.cs * 12.011;
  q += p.o2 * 0.0;
  const double m_o2 = p.o2 * 31.9988;
  q -= nF * 63.2;
  const double m_f = nF * 2.0158;
  q -= nCl * 22.063;
  const double m_cl = nCl * 20.0063;
  q += p.extra * 0.0;
  const double gas =
      m_n2 + p.w * 18.0152 + m_co + m_co2 + m_c + m_o2 + m_f + m_cl;
  const double mtot = gas + p.extra * 36.4609;

  // Benson 생성열에는 Salmon 그룹 30 종의 기여가 더해진다 (머리 주석)
  const double hb = B.hof + salmon_stray(m, tc);
  const int bm = B.miss.empty() ? 0 : 1, sm = S.miss.empty() ? 0 : 1;
  if (bm == sm)
    q = ((q - (S.hof + hb) * 0.5) * 1000.0) / mtot;
  else if (bm == 0)
    q = ((q - hb) * 1000.0) / mtot;
  else
    q = ((q - S.hof) * 1000.0) / mtot;

  const double nmol =
      p.n2 + 0.0 + p.w + p.co + p.co2 + p.cs + p.o2 + nF + nCl;
  const double N = nmol / mtot;
  const double mbar = gas / nmol;
  const double rho = ammon_density_nv00(m, tc);
  const double phi = N * rsqrt(mbar) * rsqrt(-q);
  const double vel = rsqrt(phi) * 1.01 * (rho * 1.3 + 1.0);
  const double pres = rsqrt(mbar) * rho * 15.58 * rho * N * rsqrt(-q);
  const char* used[2][2] = {{"Ave. of Benson and Salmon", "Benson"},
                            {"Salmon",
                             "have missing type in Benson and Salmon method"}};
  const std::string suf = (bm && sm) ? "**" : "";
  out.push_back({"Detonation_velocity_AB", fmt(vel) + suf});
  out.push_back({"Detonation_pressure_AB", fmt(pres / 10.0) + suf});
  out.push_back({"HOF_used_in_DV", used[bm][sm]});
  return out;
}

}  // namespace gsi
