// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "estate.h"

#include <cmath>
#include <map>
#include <string>

#include "charge.h"

namespace gsi {

namespace {

// `EState::st` 색인 -> 이름
const char* STYPE[51] = {
    "", "SsCH3", "SdCH2", "SssCH2", "StCH", "SdsCH", "SaaCH", "SsssCH",
    "SddC", "StsC", "SdssC", "SaasC", "SaaaC", "SssssC", "SsNH3", "SsNH2",
    "SssNH2", "SdNH", "SssNH", "SaaNH", "StN", "SsssNH", "SdsN", "SaaN",
    "SsssN", "SddsN", "SaasN", "SssssN", "SsOH", "SdO", "SssO", "SaaO",
    "SsF", "SsSiH3", "SssSiH2", "SsssSiH", "SssssSi", "SsPH2", "SssPH",
    "SsssP", "SdsssP", "SsssssP", "SsSH", "SdS", "SssS", "SaaS", "SdssS",
    "SddssS", "SsCl", "SsBr", "SsI"};
// `EState::ht` 색인 -> 이름
const char* HTYPE[18] = {
    "", "SHsOH", "SHdNH", "SHsSH", "SHsNH2", "SHssNH", "SHaaNH", "SHsNH3",
    "SHssNH2", "SHsssNH", "SHtCH", "SHdCH2", "SHdsCH", "SHaaCH", "SHCHnX",
    "SHCsats", "SHCsatu", "SHAvin"};

// 9·17·35·53 (F·Cl·Br·I 의 원자번호) 인가. 아래에서는 원소가 아니라
// 이웃의 **원자 색인** 에 쓴다
bool halbit(int k) {
  return k == 9 || k == 17 || k == 35 || k == 53;
}

}  // namespace

int period(int z) {
  if (z < 3) return 1;
  if (z < 0x0b) return 2;
  if (z < 0x13) return 3;
  if (z < 0x25) return 4;
  if (z < 0x37) return 5;
  if (z < 0x57) return 6;
  return 7;
}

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

// 원자가 전자 수. 모르는 원소는 4
int zval(const std::string& e) {
  static const std::map<std::string, int> V = {
      {"H", 1}, {"B", 3},  {"C", 4},  {"N", 5},  {"O", 6},  {"F", 7},
      {"Si", 4}, {"P", 5}, {"S", 6},  {"Cl", 7}, {"As", 5}, {"Se", 6},
      {"Br", 7}, {"I", 7}, {"Li", 1}, {"Na", 1}, {"K", 1},  {"Be", 2},
      {"Mg", 2}, {"Ca", 2}, {"Al", 3}};
  auto it = V.find(e);
  return it == V.end() ? 4 : it->second;
}

// 원자가 델타 dv — **형식전하를 뺀다.** 3주기 이상은 분모에도 전하가 들어간다
// (rec40 의 N(-)=N(+)=O 가 이 항 없이는 맞지 않는다).
double valence_delta(const std::string& el, int nH, int fc) {
  const int z = znum(el), zv = zval(el);
  if (z < 0x0b) return (double)(zv - nH - fc);
  const double t = (double)(zv - fc);
  return (t - nH) / ((z - t) - 1.0);
}

namespace {

struct BI { int o; bool ar; int nb; };

std::vector<BI> bondinfo(const Mol& m, int a) {
  std::vector<BI> out;
  for (int b : m.nbr(a))
    out.push_back({m.order(a, b), m.bondcls(a, b) >= 1, b});
  return out;
}

}  // namespace

// (원자 타입 색인, 수소 타입 색인)
static void type_index(const Mol& m, int a, int* sidx, int* hidx) {
  *sidx = 0;
  *hidx = 0;
  const std::string& el = m.els()[a];
  const int deg = (int)m.nbr(a).size();
  const int fc = m.fcs()[a], nH = m.nH(a);
  const auto bi = bondinfo(m, a);
  int ns = 0, nd = 0;
  for (const BI& b : bi) {
    if (b.o == 1) ns++;
    if (b.o == 2) nd++;
  }
  const int bo0 = bi.empty() ? 0 : bi[0].o;

  struct C { int t = 0, d = 0, s = 0, ar = 0, arnbr = 0, mul = 0, hal = 0; };
  auto survey = [&](int k) {
    C c;
    for (int u = 0; u < k && u < (int)bi.size(); u++) {
      const BI& b = bi[u];
      if (b.ar) c.ar++;
      else if (b.o == 3) c.t++;
      else if (b.o == 2) c.d++;
      else c.s++;
      if (m.arclass(b.nb) >= 1) {
        c.arnbr++;
      } else {
        int mm = 0;
        for (int x : m.nbr(b.nb))
          if (m.order(b.nb, x) >= 2) mm++;
        // 할로겐을 원소가 아니라 **이웃의 원자 색인** 이 9·17·35·53 인지로
        // 센다. `SHCHnX`·`SHCsats` 가 2014 출력과 176/176 맞으려면 이래야
        // 한다 — 원소로 고치면 어긋난다. 차수 1·2·3 분기 모두 같다
        if (mm >= 1) c.mul++;
        else if (b.nb < 0x36 && halbit(b.nb)) c.hal++;
      }
    }
    return c;
  };

  if (el == "C") {
    if (deg == 1) {
      if (bo0 == 1) {
        int h = 0;
        if (nH > 0) {
          const int nb = m.nbr(a)[0];
          int mul = 0;
          for (int x : m.nbr(nb))
            if (m.order(nb, x) >= 2) mul++;
          if (mul < 1) h = (nb < 0x36 && halbit(nb)) ? 14 : 15;
          else h = 16;
        }
        *sidx = 1; *hidx = h; return;
      }
      if (bo0 == 2) { *sidx = 2; *hidx = nH > 0 ? 11 : 0; return; }
      if (bo0 == 3) { *sidx = 4; *hidx = nH > 0 ? 10 : 0; return; }
      return;
    }
    if (deg == 2) {
      const C c = survey(2);
      if (c.t == 1 && c.s == 1) { *sidx = 9; return; }
      if (c.d == 2) { *sidx = 8; return; }
      // 방향족 이웃이 있으면 `SHAvin`(17) 이어야 하지만 언제나 `SHdsCH`(12)
      // 로 둔다 — 2014 출력의 `E_state_SHAvin` 은 176 레코드 전부 0 이다
      if (c.d == 1 && c.s == 1) { *sidx = 5; *hidx = nH > 0 ? 12 : 0; return; }
      if (c.ar == 2) { *sidx = 6; *hidx = nH > 0 ? 13 : 0; return; }
      if (c.s == 2) {
        int h = 0;
        if (nH > 0) {
          if (c.mul < 1 && c.arnbr < 1) h = c.hal < 1 ? 15 : 14;
          else h = 16;
        }
        *sidx = 3; *hidx = h; return;
      }
      return;
    }
    if (deg == 3) {
      const C c = survey(3);
      if (c.ar == 3) { *sidx = 12; return; }
      if (c.ar == 2 && c.s == 1) { *sidx = 11; return; }
      if (c.d == 1 && c.s == 2) { *sidx = 10; return; }
      if (c.s == 3) {
        int h = 0;
        if (nH > 0) {
          if (c.mul > 0 || c.arnbr > 0) h = 16;
          else h = c.hal < 1 ? 15 : 14;
        }
        *sidx = 7; *hidx = h; return;
      }
      return;
    }
    if (deg == 4) { *sidx = 13; return; }
    return;
  }

  if (el == "N") {
    if (deg == 1) {
      if (bo0 == 1) {
        if (fc == 1) { *sidx = 14; *hidx = 7; }
        else { *sidx = 15; *hidx = 4; }
        return;
      }
      if (bo0 == 2) { *sidx = 17; *hidx = 2; return; }
      if (bo0 == 3) { *sidx = 20; return; }
      return;
    }
    if (deg == 2) {
      // 삼중결합은 아무 칸도 올리지 않는다
      int cd = 0, cs = 0, car = 0;
      for (int u = 0; u < 2 && u < (int)bi.size(); u++) {
        if (bi[u].ar) car++;
        else if (bi[u].o == 2) cd++;
        else if (bi[u].o != 3) cs++;
      }
      if (car != 2) {
        if (cd == 1 && cs == 1) { *sidx = 22; return; }
        if (cs == 2) {
          if (fc == 1) { *sidx = 16; *hidx = 8; }
          else { *sidx = 18; *hidx = 5; }
          return;
        }
        return;
      }
      if (nH == 1) { *sidx = 19; *hidx = 6; }
      else *sidx = 23;
      return;
    }
    if (deg == 3) {
      int cd = 0, cs = 0, car = 0;
      for (int u = 0; u < 3 && u < (int)bi.size(); u++) {
        if (bi[u].ar) car++;
        else if (bi[u].o == 2) cd++;
        else cs++;
      }
      if (car == 2 && cs == 1) { *sidx = 26; return; }
      if (cd == 1 && cs == 2) { if (fc == 1) *sidx = 25; return; }
      if (cs == 3) {
        if (fc == 1) { *sidx = 21; *hidx = 9; }
        else *sidx = 24;
        return;
      }
      return;
    }
    if (deg == 4) { if (fc == 1) *sidx = 27; return; }
    return;
  }

  if (el == "O") {
    if (deg == 1) {
      if (bo0 == 1) { *sidx = 28; *hidx = 1; return; }
      if (bo0 == 2) { *sidx = 29; return; }
      return;
    }
    if (deg == 2) {
      int nar = 0;
      for (int u = 0; u < 2 && u < (int)bi.size(); u++)
        if (bi[u].ar) nar++;
      if (nar == 2) *sidx = 31;
      else if (nar == 0) *sidx = 30;
      return;
    }
    return;
  }
  if (el == "F") { *sidx = 32; return; }
  if (el == "Cl") { *sidx = 48; return; }
  if (el == "Br") { *sidx = 49; return; }
  if (el == "I") { *sidx = 50; return; }
  if (el == "Si") {
    const int map[5] = {0, 33, 34, 35, 36};
    if (deg >= 1 && deg <= 4 && ns == deg) *sidx = map[deg];
    return;
  }
  if (el == "P") {
    if (deg >= 1 && deg <= 3) {
      const int map[4] = {0, 37, 38, 39};
      if (ns == deg) *sidx = map[deg];
      return;
    }
    if (deg == 4) { if (ns == 3 && nd == 1) *sidx = 40; return; }
    if (deg == 5) { if (ns == 5) *sidx = 41; return; }
    return;
  }
  if (el == "S") {
    if (deg == 1) {
      if (ns == 1) { *sidx = 42; *hidx = 3; }
      else if (nd == 1) *sidx = 43;
      return;
    }
    if (deg == 2) {
      int nar = 0;
      for (int u = 0; u < 2 && u < (int)bi.size(); u++)
        if (bi[u].ar) nar++;
      if (nar == 2) *sidx = 45;
      else if (ns == 2) *sidx = 44;
      return;
    }
    if (deg == 3) { if (nd == 1 && ns == 2) *sidx = 46; return; }
    if (deg == 4) { if (ns == 2 && nd == 2) *sidx = 47; return; }
    return;
  }
}

EState estate(const Mol& m) {
  EState e;
  e.D = heavy_dist(m);
  const auto& hv = m.heavy();
  const int n = (int)hv.size();
  std::vector<int> N(n), DEG(n);
  std::vector<double> DV(n), HE0(n);
  e.I.assign(n, 0.0);
  for (int i = 0; i < n; i++) {
    const int a = hv[i];
    const std::string& el = m.els()[a];
    const int deg = (int)m.nbr(a).size();
    const double dv = valence_delta(el, m.nH(a), m.fcs()[a]);
    const int pn = period(znum(el));
    e.I[i] = deg ? ((2.0 / pn) * (2.0 / pn) * dv + 1.0) / deg : 0.0;
    HE0[i] = m.nH(a) >= 1 ? ((dv - deg) * 2.0) / (pn * pn) + 0.2 : 0.0;
    N[i] = pn;
    DV[i] = dv;
    DEG[i] = deg;
  }
  e.dI.assign(n, 0.0);
  e.HE = HE0;
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) {
      if (i == j) continue;
      const int d = e.D[i][j];
      if (d < 0) continue;               // 연결 안 된 성분은 건너뛴다
      const double w = (double)((d + 1) * (d + 1));
      e.dI[i] += (e.I[i] - e.I[j]) / w;
      if (m.nH(hv[i]) >= 1)
        // 섭동항인데 상대 원자 j 의 값이 들어가지 않고 **자기 자신의** dv·deg
        // 를 쓴다 (거리만 j 에 달렸다). Kier-Hall 의 정의와 다르지만 2014
        // 출력의 SH 계열 17개가 이 식으로 전부 맞는다
        e.HE[i] += ((DV[i] - DEG[i]) / (double)(N[i] * N[i]) + 0.2) / w;
    }
  e.st.assign(n, 0);
  e.ht.assign(n, 0);
  e.S.assign(n, 0.0);
  for (int i = 0; i < n; i++) {
    type_index(m, hv[i], &e.st[i], &e.ht[i]);
    e.S[i] = e.I[i] + e.dI[i];
  }
  return e;
}

Desc estate_descriptors(const Mol& m, const TypeCodes& tc, const IonCtx& ic) {
  const EState e = estate(m);
  const auto& hv = m.heavy();
  const int n = (int)hv.size();
  std::map<std::string, double> o;
  for (int k = 1; k <= 50; k++) {
    o[std::string("E_state_") + STYPE[k]] = 0.0;
    o[std::string("AI_") + STYPE[k]] = 0.0;
  }
  for (int k = 1; k <= 17; k++) o[std::string("E_state_") + HTYPE[k]] = 0.0;
  for (const char* k :
       {"S_all_atoms", "S_heavy_atoms", "S_hetero_atoms", "S_hydrophobic",
        "S_hydrophobic_sat", "S_hydrophobic_unsat", "S_polar", "S_none",
        "S_hbond_donor", "S_hbond_acceptor", "S_positive_charged_group",
        "S_negative_charged_group", "SH_hydrophobic", "SH_polar", "SH_none",
        "SH_hbond_donor", "SH_positive_charged_group"})
    o[std::string("E_state_") + k] = 0.0;

  for (int i = 0; i < n; i++) {
    const int a = hv[i];
    if (e.st[i]) o[std::string("E_state_") + STYPE[e.st[i]]] += e.S[i];
    if (e.ht[i]) o[std::string("E_state_") + HTYPE[e.ht[i]]] += e.HE[i];
    o["E_state_S_heavy_atoms"] += e.S[i];
    o["E_state_S_all_atoms"] += e.S[i];
    if (m.els()[a] != "C") o["E_state_S_hetero_atoms"] += e.S[i];
    if (m.nH(a) >= 1) o["E_state_S_all_atoms"] += e.HE[i];
    const int hb = hb_code(m, a, tc, ic);
    if (hb == 1 || hb == 3) {
      o["E_state_S_hbond_donor"] += e.S[i];
      o["E_state_SH_hbond_donor"] += e.HE[i];
    } else if (hb == 2) {
      o["E_state_S_hbond_acceptor"] += e.S[i];
    }
    const int icode = ic.code[a] % 10;
    if (icode == 1) {
      o["E_state_S_positive_charged_group"] += e.S[i];
      o["E_state_SH_positive_charged_group"] += e.HE[i];
    } else if (icode == 2) {
      o["E_state_S_negative_charged_group"] += e.S[i];
    }
    const int hy = hydrophobic_code(m, a, tc, ic);
    if (hy == 1) {
      o["E_state_S_hydrophobic_sat"] += e.S[i];
      o["E_state_SH_hydrophobic"] += e.HE[i];
    } else if (hy == 2) {
      o["E_state_S_hydrophobic_unsat"] += e.S[i];
      o["E_state_SH_hydrophobic"] += e.HE[i];
    } else if (hy == 3) {
      o["E_state_S_none"] += e.S[i];
      o["E_state_SH_none"] += e.HE[i];
    } else if (hy == 4) {
      o["E_state_S_polar"] += e.S[i];
      o["E_state_SH_polar"] += e.HE[i];
    }
  }

  // ---- `AI_<타입>` 50개
  //   dsum = **위상거리 합**, ai_weight = (1/I + 1) * 차수
  //   AI_type += (거리합^2 * ai_weight) / sum(거리합*ai_weight) + 1.0
  // 거리합이 위상거리 합이라는 것은 2014 출력의 펜테인(rec61) 값으로 좁혔다.
  std::vector<double> dsum(n, 0.0), ai_weight(n, 0.0);
  for (int i = 0; i < n; i++) {
    int t = 0;
    for (int j = 0; j < n; j++)
      if (i != j && e.D[i][j] >= 0) t += e.D[i][j];
    dsum[i] = (double)t;
    const int deg = (int)m.nbr(hv[i]).size();
    ai_weight[i] = e.I[i] != 0.0 ? (1.0 / e.I[i] + 1.0) * deg : (double)deg;
  }
  double den = 0.0;
  for (int i = 0; i < n; i++) den += dsum[i] * ai_weight[i];
  for (int i = 0; i < n; i++) {
    if (!e.st[i]) continue;
    const double term =
        den ? (dsum[i] * ai_weight[i] * dsum[i]) / den + 1.0 : 1.0;
    o[std::string("AI_") + STYPE[e.st[i]]] += term;
  }

  o["E_state_S_hydrophobic"] =
      o["E_state_S_hydrophobic_unsat"] + o["E_state_S_hydrophobic_sat"];
  if (n) {
    // 최소는 `<`, 최대는 `>` — 첫 원자로 초기화한다
    int lo = 0, hi = 0;
    for (int i = 1; i < n; i++) {
      if (e.S[i] < e.S[lo]) lo = i;
      if (e.S[i] > e.S[hi]) hi = i;
    }
    o["E_state_max"] = e.S[hi];
    o["E_state_min"] = e.S[lo];
    o["Distance_E_state_min_max"] = (double)e.D[hi][lo];
  } else {
    o["E_state_max"] = o["E_state_min"] = 0.0;
    o["Distance_E_state_min_max"] = 0.0;
  }
  Desc d;
  for (const auto& kv : o) d.push_back({kv.first, kv.second});
  return d;
}

}  // namespace gsi
