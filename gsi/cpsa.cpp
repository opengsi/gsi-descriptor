// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "cpsa.h"

#include <cmath>
#include <map>
#include <string>
#include <vector>

#include "mpeoe.h"
#include "vsa.h"

namespace gsi {

namespace {

// 묶음 하나. 수소 묶음은 **전하와 면적의 배수가 서로 다르다** —
//   CPSA 전하 = nH * qh  ·  CHDH 전하 = qh (한 개 몫)
//   PPSA1 면적 = nH * Areas::h  ·  전체SA 면적 = Areas::h
struct Grp {
  double q;      // [0] CPSA 전하
  double a1;     // [1] PPSA1 쪽 면적 (수소는 nH 배)
  double a2;     // [2] 전체SA 쪽 면적
  double qg;     // [3] 원자 한 개 몫 전하
  bool acc;      // [4] 수소결합 수용자
  bool don;      // [5] 공여 수소
};

}  // namespace

Desc cpsa_descriptors(const Mol& m, const TypeCodes& tc, const IonCtx& ic) {
  const Charges ch = mpeoe(mpeoe_build(m, tc));
  const Areas ar = areas(m);
  std::vector<Grp> grp;
  for (int i : m.heavy()) {
    const int t = m.hpos(i);
    const int hbc = hb_code(m, i, tc, ic);
    grp.push_back({ch.q[t], ar.a[i], ar.a[i], ch.q[t],
                   hbc == 2 || hbc == 3, false});
    if (m.nH(i)) {
      const double qhv = ch.qh[t];
      grp.push_back({qhv * m.nH(i), m.nH(i) * ar.h[i], ar.h[i], qhv, false,
                     hbc == 1 || hbc == 3});
    }
  }
  double totSA = 0.0;
  for (const Grp& g : grp) totSA += g.a2;

  std::map<std::string, double> o;
  double pp1 = 0, pn1 = 0, qp = 0, qn = 0, pp3 = 0, pn3 = 0;
  for (const Grp& g : grp) {
    if (g.q > 0) {
      pp1 += g.a1;
      qp += g.q;
      pp3 += g.q * g.a2;
    } else {
      pn1 += g.a1;
      qn += g.q;
      pn3 += g.q * g.a2;
    }
  }
  o["PPSA1"] = pp1;
  o["PNSA1"] = pn1;
  o["PPSA2"] = qp * pp1;          // **나눗셈이 없다**
  o["PNSA2"] = qn * pn1;
  o["PPSA3"] = pp3;
  o["PNSA3"] = pn3;
  const double P[3] = {pp1, qp * pp1, pp3};
  const double N[3] = {pn1, qn * pn1, pn3};
  char nm[32];
  for (int k = 1; k <= 3; k++) {
    const double p = P[k - 1], nn = N[k - 1];
    std::snprintf(nm, sizeof nm, "DPSA%d", k); o[nm] = p - nn;
    std::snprintf(nm, sizeof nm, "FPSA%d", k); o[nm] = totSA ? p / totSA : 0.0;
    std::snprintf(nm, sizeof nm, "FNSA%d", k); o[nm] = totSA ? nn / totSA : 0.0;
    std::snprintf(nm, sizeof nm, "WPSA%d", k); o[nm] = p * totSA / 1000.0;
    std::snprintf(nm, sizeof nm, "WNSA%d", k); o[nm] = nn * totSA / 1000.0;
  }

  // ---- 상대 전하 표면적 — 면적은 **PPSA1 쪽(nH 배)** 을 쓴다.
  // 최대값은 **원자 하나의 전하**(qg) 로 고르고, RPCG 는 묶음 전하로 나눈다.
  o["RPCS"] = 0.0;
  o["RNCS"] = 0.0;
  {
    const Grp* gmax = nullptr;
    for (const Grp& g : grp)
      if (g.q > 0 && (!gmax || g.qg > gmax->qg)) gmax = &g;
    if (gmax && qp) {
      const double rpcg = gmax->q / qp;
      o["RPCS"] = rpcg ? gmax->a1 / rpcg : 0.0;
    }
    const Grp* gmin = nullptr;
    double sn = 0.0;
    for (const Grp& g : grp)
      if (g.q <= 0) {
        sn += std::fabs(g.q);
        if (!gmin || g.q < gmin->q) gmin = &g;
      }
    if (gmin && sn) {
      const double rncg = std::fabs(gmin->q) / sn;
      o["RNCS"] = rncg ? gmin->a1 / rncg : 0.0;
    }
  }

  // ---- 수소결합 계열. **`2` 변형은 그룹 개수로 나눈다** (전체 원자 수가 아니다)
  auto trio = [&](const char* suf, bool donor) {
    int c = 0;
    double sa = 0, qq = 0, cs = 0;
    for (const Grp& g : grp) {
      if (donor ? !g.don : !g.acc) continue;
      const double a = donor ? g.a1 : g.a2;
      c++;
      sa += a;
      qq += g.qg;
      cs += g.qg * a;
    }
    const char* tag[3] = {"SA", "SC", "CH"};
    const double v[3] = {sa, cs, qq};
    for (int t = 0; t < 3; t++) {
      std::snprintf(nm, sizeof nm, "%s%s1", tag[t], suf); o[nm] = v[t];
      std::snprintf(nm, sizeof nm, "%s%s2", tag[t], suf);
      o[nm] = c ? v[t] / c : 0.0;
      std::snprintf(nm, sizeof nm, "%s%s3", tag[t], suf);
      o[nm] = totSA ? v[t] / totSA : 0.0;
    }
  };
  trio("AA", false);
  trio("DH", true);

  // ---- 수소결합 상대 전하 표면적. RPCS 와 같은 규칙이다 —
  //   최대/최소는 **원자 하나의 전하** 로 고르고, 면적은 nH 배 쪽을 쓴다.
  //   `HRNCG`/`HRNCS` 는 **음전하 수용자만** 본다 (8 레코드를 갈랐다).
  o["HRPCG"] = o["HRPCS"] = o["HRNCG"] = o["HRNCS"] = 0.0;
  {
    // 분모는 **묶음마다 수소 하나 몫**(qg) 을 더한 값이다 (nH 배가 아니다)
    const Grp* mx = nullptr;
    double ss = 0.0;
    bool any = false;
    for (const Grp& g : grp)
      if (g.don) {
        any = true;
        ss += g.qg;
        if (!mx || g.qg > mx->qg) mx = &g;
      }
    if (any && ss) {
      o["HRPCG"] = mx->qg / ss;
      o["HRPCS"] = o["HRPCG"] ? mx->a1 / o["HRPCG"] : 0.0;
    }
    const Grp* mn = nullptr;
    double sa = 0.0;
    bool anyn = false;
    for (const Grp& g : grp)
      if (g.acc && g.q < 0) {
        anyn = true;
        sa += std::fabs(g.q);
        if (!mn || g.qg < mn->qg) mn = &g;
      }
    if (anyn && sa) {
      o["HRNCG"] = std::fabs(mn->qg) / sa;
      o["HRNCS"] = o["HRNCG"] ? mn->a1 / o["HRNCG"] : 0.0;
    }
  }

  Desc d;
  for (const auto& kv : o) d.push_back({kv.first, kv.second});
  return d;
}

}  // namespace gsi
