// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "mpeoe2.h"

#include <cmath>
#include <map>
#include <string>

#include "estate.h"

namespace gsi {

namespace {

const double TOL = 1e-10;
const int MAXIT = 4000;
const double CHI_PLUS_H = 3.389;   // 수소 chi+ (방향족 여부와 무관)

struct P2 {
  int i = 0, z = 0, fc = 0, deg = 0, nH = 0, hyb = 0;
  int arclass = 0, auxclass = 0, type_code = 0, nd = 0;
  bool next_to_multi = false;
  std::vector<int> nb;
};

// 두 번째 모델의 혼성 분류. 이중결합 0 · 단일결합 1 개 이상일 때의 형식전하
// 예외 두 곳이 1차와 **부호가 반대** 다 — 말단 O(-1) 은 이웃이 -1 이면 sp2,
// N(+1) 은 단일결합 이웃 중 +1 이 있으면 sp2. 그래서 나이트로·N-옥사이드의
// 말단 O(-1) 이 sp3 로 분류된다. 2014 출력은 이 분류로만 맞는다
std::map<int, int> hyb2(const Mol& m) {
  std::map<int, int> out;
  for (int i : m.heavy()) {
    const std::vector<int>& nb = m.nbr(i);
    int nd = 0, nt = 0, ns = 0;
    for (int j : nb) {
      const int o = m.order(i, j);
      if (o == 2) nd++;
      else if (o == 3) nt++;
      else if (o == 1) ns++;
    }
    const std::string& el = m.els()[i];
    const int fc = m.fcs()[i];
    if (nt >= 1 || nd >= 2) {
      out[i] = 1;
      continue;
    }
    if (nd == 1) {
      // 이 가지는 1차와 **같다**
      bool c1 = false, c2 = false;
      if (el == "N" && fc == 1)
        for (int j : nb)
          if (m.fcs()[j] == -1 && m.order(i, j) == 1) c1 = true;
      if (el == "N" && fc == -1)
        for (int j : nb)
          if (m.fcs()[j] == 1) c2 = true;
      out[i] = (c1 || c2) ? 1 : 2;
      continue;
    }
    if (ns < 1) { out[i] = 3; continue; }
    if (el == "O" && fc == -1 && nb.size() == 1 && m.fcs()[nb[0]] == -1) {
      out[i] = 2;                              // 1차는 == +1
      continue;
    }
    bool c3 = false;
    if (el == "N" && fc == 1)
      for (int j : nb)
        if (m.fcs()[j] == 1 && m.order(i, j) == 1) c3 = true;
    out[i] = c3 ? 2 : 3;                       // 1차는 == -1
  }
  return out;
}

// `j` 가 **나(`i`) 말고** 다른 sp2 를 단일결합으로 가지는가
bool conj(const Mol& m, int i, int j, const std::map<int, int>& H) {
  for (int k : m.nbr(j)) {
    auto it = H.find(k);
    if (it != H.end() && it->second == 2 && m.order(j, k) == 1 && k != i)
      return true;
  }
  return false;
}

struct AB { double a, b, aH, bH; };

// ---- 탄소
AB carbon(const Mol& m, const P2& p, const std::map<int, int>& H) {
  if (p.hyb == 1) return {10.0, 5.0, 5.1, 6.3};          // sp
  if (p.hyb == 2) {
    bool dblO = false;
    int nconj = 0;
    for (int x : p.nb) {
      const int o = m.order(p.i, x);
      if (m.els()[x] == "O" && o == 2) dblO = true;
      if (o == 2 && conj(m, p.i, x, H)) nconj++;
    }
    const bool plain = p.arclass < 1 && p.auxclass < 1;
    double a, b;
    if (plain) {
      if (dblO) { a = 8.218; b = 8.288; }                 // 카보닐
      else if (p.next_to_multi || nconj > 0) { a = 9.288; b = 7.919; }  // 공액
      else { a = 9.795; b = 25.159; }                     // 순수 올레핀
    } else {
      a = 9.288; b = 7.919;                               // 방향족
    }
    return {a, b, 7.428, 6.722};
  }
  // sp3 — 이웃 플래그. 우선순위 P/S > N+ > O-
  bool ps = false, nplus = false, ominus = false;
  for (int x : p.nb) {
    const int zx = znum(m.els()[x]), fcx = m.fcs()[x];
    if (zx == 15 || zx == 16) ps = true;
    else if (zx == 7 && fcx == 1) nplus = true;
    else if (zx == 8 && fcx == -1) ominus = true;
  }
  double a, b;
  if (ps) { a = 12.397; b = 6.667; }
  else if (nplus) { a = 8.660; b = 6.893; }
  else if (ominus) { a = 5.159; b = 3.005; }
  else { a = 7.967; b = 4.862; }
  if (nplus) return {a, b, 9.024, 9.962};
  return {a, b, 7.711, 31.958};
}

// ---- 질소
AB nitrogen(const Mol& m, const P2& p, const std::map<int, int>& H) {
  if (p.hyb == 1) {                       // sp — 수소 칸을 안 채운다
    static const std::map<int, std::pair<double, double>> SP = {
        {2, {10.0, 5.0}}, {5, {9.0, 4.0}}, {6, {7.0, 3.5}},
        {8, {7.0, 3.5}},  {9, {7.5, 3.0}}};
    auto it = SP.find(p.type_code);
    const auto v = it == SP.end() ? std::make_pair(15.5, 12.5) : it->second;
    return {v.first, v.second, 0.0, 0.0};
  }
  if (p.hyb == 2) {
    int n1 = 0, nconj = 0;
    for (int x : p.nb) {
      auto it = H.find(x);
      if (it == H.end() || it->second != 2) continue;
      const int o = m.order(p.i, x);
      if (o == 1) n1++;
      else if (o == 2 && conj(m, p.i, x, H)) nconj++;
    }
    double a, b;
    if (p.arclass == 2) { a = 12.941; b = 3.24; }
    else if (p.arclass == 3 || n1 > 0 || nconj > 0) { a = 15.13; b = 3.155; }
    else { a = 15.478; b = 11.914; }
    return {a, b, 7.428, 6.722};
  }
  bool ps = false;
  int nsp2 = 0;
  for (int x : p.nb) {
    const int zx = znum(m.els()[x]);
    if (zx == 15 || zx == 16) ps = true;
    auto it = H.find(x);
    if (it != H.end() && it->second == 2) nsp2++;
  }
  double a, b;
  if (p.fc == 1) { a = 15.722; b = 14.277; }
  else if (ps) { a = 14.385; b = 8.896; }
  else if (p.arclass != 2 && nsp2 != 2) {
    if (p.type_code == 7 && p.nH > 0) { a = 12.941; b = 3.24; }  // 아마이드
    else { a = 12.184; b = 13.558; }
  } else {
    a = 12.941; b = 3.24;
  }
  if (p.fc == 1) return {a, b, 7.067, 8.445};
  if (p.arclass == 2) return {a, b, 7.428, 6.722};
  return {a, b, 7.711, 31.958};
}

// ---- 산소. sp 산소용 매개변수는 없다 (여기서는 sp3 가지로 떨어진다)
AB oxygen(const Mol& m, const P2& p, const std::map<int, int>& H) {
  if (p.hyb == 2) {
    bool ps = false;
    int nconj = 0;
    for (int x : p.nb) {
      const int zx = znum(m.els()[x]);
      if (zx == 15 || zx == 16) ps = true;
      if (conj(m, p.i, x, H)) nconj++;      // 결합차수 조건이 **없다**
    }
    double a, b;
    if (p.deg > 0 && ps) { a = 15.409; b = 12.341; }
    else if (p.type_code == 10) { a = 13.0; b = 14.0; }   // 나이트로 O-
    else if (p.type_code == 0x11) { a = 16.5; b = 17.0; } // N-옥사이드 O-
    else if (nconj < 1) { a = 14.284; b = 13.537; }       // 카보닐
    else { a = 10.896; b = 11.136; }
    return {a, b, 7.428, 6.722};
  }
  bool ps = false;
  for (int x : p.nb) {
    const int zx = znum(m.els()[x]);
    if (zx == 15 || zx == 16) ps = true;
  }
  double a, b;
  if (p.fc == -1) { a = 14.664; b = 9.324; }
  else if (ps) { a = 13.685; b = 12.446; }
  else if (p.arclass != 2) { a = 12.184; b = 12.808; }
  else { a = 10.896; b = 11.136; }
  return {a, b, 7.711, 31.958};
}

AB sulfur(const P2& p) {                                  // 황
  const int tot = p.nH + p.deg;
  if (p.hyb == 1) return {4.861, 2.92, 7.428, 6.722};
  if (p.hyb == 2) {
    if (tot == 3) return {4.861, 2.92, 7.428, 6.722};
    return {9.34, 12.157, 7.428, 6.722};
  }
  if (p.arclass == 2) return {9.34, 12.157, 7.711, 31.958};  // 티오펜
  return {10.435, 5.126, 7.711, 31.958};
}

AB phosphorus(const P2& p) {                              // 인
  if (p.hyb == 2) return {4.664, 2.561, 7.428, 6.722};
  return {11.133, 17.7, 7.711, 31.958};
}

AB params(const Mol& m, const P2& p, const std::map<int, int>& H) {
  const std::string& el = m.els()[p.i];
  if (el == "C") return carbon(m, p, H);
  if (el == "N") return nitrogen(m, p, H);
  if (el == "O") return oxygen(m, p, H);
  if (el == "S") return sulfur(p);
  if (el == "P") return phosphorus(p);
  // 혼성을 보지 않는 원소
  if (el == "F") return {13.246, 16.57, 7.711, 31.958};
  if (el == "Si") return {4.042, 7.703, 9.097, 3.727};
  if (el == "Cl") return {11.861, 13.647, 7.711, 31.958};
  if (el == "Br") return {11.649, 13.388, 7.711, 31.958};
  if (el == "I") return {11.375, 17.898, 7.711, 31.958};
  return {0.0, 0.0, 0.0, 0.0};
}

// 원자별 수소 damping. 1차 모델과 값·분기가 같다
double h_damping2(const P2& p) {
  if (p.nH < 1) return 0.0;
  if (p.z == 7 && p.fc == 1) return 0.467;
  if (p.z == 14) return 0.501;
  if (p.arclass < 1 && p.auxclass < 1) {
    if (p.hyb == 2) return p.next_to_multi ? 0.549 : 0.569;
    if (p.hyb == 3) return 0.482;
    if (p.hyb == 1) return 0.21;
    return 0.0;
  }
  return 0.549;
}

// 결합 damping. 1차에 있는 `0.731` 분기가 **없다**
double bond_damping2(const Mol& m, const P2& pi, const P2& pj) {
  const int zi = pi.z, zj = pj.z;
  if (zi == 15 || zi == 16 || zj == 15 || zj == 16) return 0.699;
  if (zi == 14 || zj == 14) return 0.457;
  if ((zi == 7 && pi.nd == 0 && pi.fc == 1 && zj == 6) ||
      (zj == 7 && pj.nd == 0 && pj.fc == 1 && zi == 6))
    return 0.703;
  if ((pi.type_code == 0x20 && pj.type_code == 0x1e) ||
      (pi.type_code == 0x1e && pj.type_code == 0x20))
    return 0.683;
  if ((zi == 8 && pi.fc == -1 && zj == 6) ||
      (zj == 8 && pj.fc == -1 && zi == 6))
    return 0.466;
  // C=O 의 산소와 알파 탄소 코드 0x20 사이. 그 탄소가 음이온 이웃을
  // 가지면 0.466, 아니면 0.972 다.
  for (int t = 0; t < 2; t++) {
    const P2& x = t ? pj : pi;
    const P2& y = t ? pi : pj;
    if (x.z == 8 && x.nd == 1 && y.z == 6 && y.type_code == 0x20) {
      if (y.deg > 0)
        for (int k : y.nb)
          if (m.fcs()[k] == -1) return 0.466;
      return 0.972;
    }
  }
  const bool i_ar = pi.arclass > 0 || pi.auxclass > 0;
  const bool j_ar = pj.arclass > 0 || pj.auxclass > 0;
  if (i_ar && j_ar) return 0.441;
  if ((i_ar && (pj.arclass == 0 || pj.auxclass == 0)) ||
      (j_ar && (pi.arclass == 0 || pi.auxclass == 0)))
    return 0.664;
  const int hi = pi.hyb, hj = pj.hyb;
  if (hi == 2) {
    if (pi.next_to_multi && hj == 2 && pj.next_to_multi) return 0.441;
    if (pi.next_to_multi) return 0.664;
  }
  if (hj == 2 && pj.next_to_multi) return 0.664;
  static const std::map<std::pair<int, int>, double> HP = {
      {{3, 3}, 0.501}, {{2, 2}, 0.972}, {{3, 2}, 0.530}, {{2, 3}, 0.530},
      {{1, 2}, 0.980}, {{2, 1}, 0.980}, {{1, 3}, 0.554}, {{3, 1}, 0.554},
      {{1, 1}, 0.990}};
  auto it = HP.find({hi, hj});
  return it == HP.end() ? 0.0 : it->second;
}

}  // namespace

Charges2 mpeoe2(const Mol& m, const TypeCodes& tc) {
  const auto& hv = m.heavy();
  const int n = (int)hv.size();
  const auto H = hyb2(m);
  std::vector<P2> P(n);
  for (int t = 0; t < n; t++) {
    const int i = hv[t];
    P2& p = P[t];
    p.i = i;
    p.z = znum(m.els()[i]);
    p.fc = m.fcs()[i];
    p.nb = m.nbr(i);
    p.deg = (int)p.nb.size();
    p.nH = m.nH(i);
    p.hyb = H.at(i);
    p.arclass = m.arclass(i);
    p.auxclass = m.has_auxclass(i) ? 1 : 0;
    p.next_to_multi = m.next_to_multi(i);
    p.type_code = tc.type_code[i];
    for (int x : p.nb)
      if (m.order(i, x) == 2) p.nd++;
  }
  std::vector<double> a(n), b(n), aH(n), bH(n), cp(n);
  for (int t = 0; t < n; t++) {
    const AB v = params(m, P[t], H);
    a[t] = v.a; b[t] = v.b; aH[t] = v.aH; bH[t] = v.bH;
    cp[t] = v.a + v.b;
  }
  std::vector<std::pair<int, int>> bl;
  std::map<std::pair<int, int>, double> Dm;
  for (const auto& e : m.bonds()) {
    const int i = m.hpos(e.first), j = m.hpos(e.second);
    bl.push_back({i, j});
    const double d = bond_damping2(m, P[i], P[j]);
    Dm[{i, j}] = Dm[{j, i}] = d;
  }
  std::vector<double> dH(n);
  for (int t = 0; t < n; t++) dH[t] = h_damping2(P[t]);

  Charges2 out;
  out.q.assign(n, 0.0);
  out.qh.assign(n, 0.0);
  std::vector<double> chi = a, chiH = aH;
  int it = 1;
  for (; it <= MAXIT; it++) {
    double tot = 0.0;
    // 결합 루프 — 결합마다 양방향을 따로 더한다
    for (const auto& e : bl) {
      const double f = std::pow(Dm[{e.first, e.second}], (double)it);
      for (int s = 0; s < 2; s++) {
        const int x = s ? e.second : e.first;
        const int y = s ? e.first : e.second;
        double d;
        if (chi[x] <= chi[y]) d = (f * (chi[y] - chi[x])) / cp[x];
        else d = (f * -(chi[x] - chi[y])) / cp[y];
        out.q[x] += d;
        tot += std::fabs(d);
      }
    }
    // 수소 루프
    for (int t = 0; t < n; t++) {
      if (P[t].nH < 1) continue;
      const double f = std::pow(dH[t], (double)it);
      double dh = 0.0;
      for (int u = 0; u < P[t].nH; u++) {
        double dq;
        if (chi[t] <= chiH[t]) dq = (f * (chiH[t] - chi[t])) / cp[t];
        else dq = (f * -(chi[t] - chiH[t])) / CHI_PLUS_H;
        out.q[t] += dq;
        if (chiH[t] <= chi[t]) dh = (f * (chi[t] - chiH[t])) / CHI_PLUS_H;
        else dh = (f * -(chiH[t] - chi[t])) / cp[t];
        tot += std::fabs(dq) + std::fabs(dh);
      }
      // **수소 루프 밖** — 마지막 수소의 변화량 하나만 더한다
      // (수소 전하가 원자당 한 칸뿐이라서다)
      out.qh[t] += dh;
    }
    for (int t = 0; t < n; t++) {
      chi[t] = out.q[t] * b[t] + a[t];
      if (P[t].nH > 0) chiH[t] = out.qh[t] * bH[t] + aH[t];
    }
    if (tot <= TOL) break;
  }
  out.iters = it;
  return out;
}

}  // namespace gsi
