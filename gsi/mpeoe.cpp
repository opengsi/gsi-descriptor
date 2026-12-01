// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "mpeoe.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <utility>

namespace gsi {

namespace {

const double TOL = 1e-10;
const int MAXIT = 4000;

struct P6 { double a, b, aH, bH, q0, q0H; bool ok; };
const P6 BAD{0, 0, 0, 0, 0, 0, false};

bool one_of(const std::string& e, std::initializer_list<const char*> s) {
  for (const char* x : s)
    if (e == x) return true;
  return false;
}

// 탄소 파라미터. 혼성(sp/sp2/sp3)으로 먼저 갈린다.
P6 carbon(const Mol& m, int i) {
  const auto& nb = m.nbr(i);
  const auto& els = m.els();
  if (m.hyb(i) == 1) return {10.0, 5.0, 7.78, 20.0, 0.0, 0.0, true};
  if (m.hyb(i) == 2) {
    bool dblOS = false, anOS = false;
    int conj = 0;
    for (int j : nb) {
      if (one_of(els[j], {"O", "S"}) && m.order(i, j) == 2) dblOS = true;
      if (one_of(els[j], {"O", "S"}) && m.order(i, j) == 1 && m.fcs()[j] == -1)
        anOS = true;
    }
    for (int j : nb) {
      if (m.order(i, j) != 2) continue;
      for (int k : m.nbr(j))
        if (m.hyb(k) == 2 && m.order(j, k) == 1 && k != i) { conj++; break; }
    }
    const bool arm = m.arclass(i) >= 1 || m.auxclass(i) > 0;
    double a, b;
    if (arm) {
      a = 9.288; b = 7.919;
    } else if (!dblOS) {
      // C=O·C=S 가 없으면 `next_to_multi` 이거나 공액수>0 일 때 방향족과 같다
      if (m.next_to_multi(i) || conj > 0) { a = 9.288; b = 7.919; }
      else { a = 9.795; b = 25.159; }
    } else if (anOS) {
      a = 5.159; b = 3.005;
    } else {
      a = 8.218; b = 8.288;
    }
    // q0=0.2 는 카복실레이트 분기에만 붙는다 (phenoxide 가 0.2 어긋났다)
    const double q0 = (!arm && dblOS && anOS) ? 0.2 : 0.0;
    if (dblOS && anOS && nb.size() == 2)
      return {a, b, 7.963, 19.067, q0, 0.1, true};
    return {a, b, 7.428, 6.722, q0, 0.0, true};
  }
  bool hasPS = false, hasNp = false, hasSi = false;
  for (int j : nb) {
    if (one_of(els[j], {"P", "S"})) hasPS = true;
    if (els[j] == "N" && m.fcs()[j] == 1) hasNp = true;
    if (els[j] == "Si" && m.fcs()[j] == 0) hasSi = true;
  }
  if (hasPS) return {12.397, 6.667, 7.711, 31.958, 0.2, 0.0, true};
  if (!hasNp) {
    if (hasSi) return {7.711, 12.429, 9.097, 3.727, 0.0, 0.0, true};
    return {7.967, 4.862, 7.711, 31.958, 0.0, 0.0, true};
  }
  return {8.660, 6.893, 7.067, 8.445, 0.35, 0.35, true};
}

// 산소 파라미터
P6 oxygen(const Mol& m, int i, int type_code) {
  const auto& nb = m.nbr(i);
  const auto& els = m.els();
  bool hasPS = false, hasSi = false;
  for (int j : nb) {
    if (one_of(els[j], {"P", "S"})) hasPS = true;
    if (els[j] == "Si") hasSi = true;
  }
  if (m.hyb(i) == 2) {
    double a, b;
    if (hasPS) { a = 15.409; b = 12.341; }
    else if (type_code == 0x0a) { a = 13.000; b = 14.000; }  // 나이트로 산소
    else if (type_code == 0x11) { a = 16.500; b = 17.000; }  // N-옥사이드 산소
    else { a = 14.284; b = 13.537; }                         // 보통 카보닐
    return {a, b, 7.428, 6.722, 0.0, 0.0, true};
  }
  if (m.fcs()[i] == -1) {
    if (hasPS) return {17.692, 6.478, 7.711, 31.958, -0.6, 0.0, true};
    return {14.664, 9.324, 7.711, 31.958, -0.6, 0.0, true};
  }
  if (hasPS) return {13.685, 12.446, 7.711, 31.958, -0.6, 0.0, true};
  if (hasSi) return {7.767, 12.429, 7.711, 31.958, 0.0, 0.0, true};
  if (m.arclass(i) == 2) return {10.896, 11.136, 7.711, 31.958, 0.0, 0.0, true};
  return {12.941, 12.808, 7.711, 31.958, 0.0, 0.0, true};
}

// 질소 파라미터. 혼성(sp/sp2/sp3)으로 먼저 갈린다.
P6 nitrogen(const Mol& m, int i, int type_code) {
  const auto& nb = m.nbr(i);
  const auto& els = m.els();
  const int fc = m.fcs()[i], cls = m.arclass(i);
  if (m.hyb(i) == 1) {                    // sp — 타입 코드로만 갈린다
    double a = 15.5, b = 12.5;
    if (type_code == 2) { a = 10.0; b = 5.0; }
    else if (type_code == 5) { a = 9.0; b = 4.0; }
    else if (type_code == 6 || type_code == 8) { a = 8.0; b = 4.0; }
    else if (type_code == 9) { a = 7.5; b = 3.0; }
    return {a, b, 0.0, 0.0, 0.0, 0.0, true};   // sp N 은 H 칸을 안 세운다
  }
  if (m.hyb(i) == 2) {
    double a, b;
    if (cls == 2) { a = 12.941; b = 3.240; }   // 피롤형
    else {
      bool conj = (cls == 3);                  // 피리딘형
      for (int j : nb) {
        if (m.hyb(j) != 2) continue;
        const int o = m.order(i, j);
        if (o == 1) conj = true;
        else if (o == 2) {
          for (int k : m.nbr(j))
            if (m.hyb(k) == 2 && m.order(j, k) == 1 && k != i) conj = true;
        }
      }
      if (conj) { a = 15.130; b = 3.155; }
      else { a = 11.700; b = 31.000; }
    }
    return {a, b, 7.428, 6.722, 0.0, 0.0, true};
  }
  double aH, bH, q0H;
  if (fc == 1) { aH = 7.067; bH = 8.445; q0H = 0.35; }
  else if (cls == 2) { aH = 7.428; bH = 6.722; q0H = 0.0; }
  else { aH = 7.711; bH = 31.958; q0H = 0.0; }
  if (fc == 1) return {15.722, 14.277, aH, bH, -0.40, q0H, true};
  bool hasPS = false;
  for (int j : nb)
    if (one_of(els[j], {"P", "S"})) hasPS = true;
  if (hasPS) {
    if (fc == -1) return {14.615, 2.975, aH, bH, -0.40, q0H, true};
    return {14.385, 8.896, aH, bH, 0.0, q0H, true};
  }
  int nsp2 = 0;
  for (int j : nb)
    if (m.hyb(j) == 2) nsp2++;
  if (cls != 2 && nsp2 != 2) {
    if (type_code == 7) return {15.478, 11.914, aH, bH, 0.0, q0H, true};
    return {12.184, 13.558, aH, bH, 0.0, q0H, true};
  }
  return {12.941, 3.240, aH, bH, 0.0, q0H, true};
}

// 황 파라미터. 총 결합수(heavy+H)와 음이온 이웃으로 갈린다.
P6 sulfur(const Mol& m, int i) {
  const auto& nb = m.nbr(i);
  const int tot = m.nH(i) + (int)nb.size();
  bool anion = false;
  for (int j : nb)
    if (m.fcs()[j] == -1) anion = true;
  if (m.hyb(i) == 1) {                        // 설폰 계열 (이중결합 2개)
    if (tot != 4) return BAD;                 // 파라미터 없음 — 전하 계산 안 함
    if (anion) return {3.329, 8.156, 7.428, 6.722, 1.60, 0.0, true};
    return {4.861, 2.920, 7.428, 6.722, 0.0, 0.0, true};
  }
  if (m.hyb(i) == 2) {
    if (tot == 3) return {4.861, 2.920, 7.428, 6.722, 0.0, 0.0, true};
    return {9.340, 12.157, 7.428, 6.722, 0.0, 0.0, true};
  }
  if (m.hyb(i) == 3) {
    if (m.arclass(i) == 2) return {9.340, 12.157, 7.711, 31.958, 0.0, 0.0, true};
    return {10.435, 5.126, 7.711, 31.958, 0.0, 0.0, true};
  }
  return BAD;
}

// 인 파라미터
P6 phosphorus(const Mol& m, int i) {
  const auto& nb = m.nbr(i);
  if (m.hyb(i) == 2) {
    if (m.nH(i) + (int)nb.size() != 4) return BAD;
    for (int j : nb)
      if (m.fcs()[j] == -1)
        return {2.972, 6.209, 7.428, 6.722, 1.40, 0.0, true};
    return {4.664, 2.561, 7.428, 6.722, 0.0, 0.0, true};
  }
  if (m.hyb(i) == 3) return {11.133, 17.700, 7.711, 31.958, 0.0, 0.0, true};
  return BAD;
}

// 분기 없이 상수 하나뿐인 원소 (F · Si · Cl · Br · I)
bool simple_param(const std::string& e, P6* p) {
  static const std::map<std::string, P6> S = {
      {"F",  {13.246, 16.570, 7.711, 31.958, 0, 0, true}},
      {"Cl", {11.861, 13.647, 7.711, 31.958, 0, 0, true}},
      {"Br", {11.649, 13.388, 7.711, 31.958, 0, 0, true}},
      {"I",  {11.375, 17.898, 7.711, 31.958, 0, 0, true}},
      {"Si", { 4.042,  7.703, 9.097,  3.727, 0, 0, true}}};
  auto it = S.find(e);
  if (it == S.end()) return false;
  *p = it->second;
  return true;
}

// 원자별 수소 damping. 한 원자에 붙은 수소는
// 전부 같은 값을 쓴다.
double h_damping(const MAtom& a) {
  if (a.nH <= 0) return 0.0;
  if (a.elem == 7 && a.fc == 1) return 0.467;
  if (a.elem == 14) return 0.501;
  if (a.plain) {                        // 방향족 아님 (arclass·auxclass 둘 다 0)
    if (a.hyb == 2) return a.next_to_multi ? 0.549 : 0.569;
    if (a.hyb == 3) return 0.482;
    if (a.hyb == 1) return 0.21;
  }
  return 0.549;
}

// 결합별 damping. 분기 순서를 그대로 따른다.
double bond_damping(const MAtom& ai, const MAtom& aj) {
  static const std::map<std::pair<int, int>, double> HYB = {
      {{3, 3}, 0.501}, {{2, 2}, 0.972}, {{3, 2}, 0.530}, {{2, 3}, 0.530},
      {{1, 2}, 0.980}, {{2, 1}, 0.980}, {{1, 3}, 0.554}, {{3, 1}, 0.554},
      {{1, 1}, 0.990}};
  // 1) P(15) / S(16) 는 i 쪽을 먼저 본다
  for (int t = 0; t < 2; t++) {
    const MAtom& a = t ? aj : ai;
    if (a.elem == 15 || a.elem == 16)
      return (a.ion_mark == 5 || a.ion_mark == 6) ? 0.731 : 0.699;
  }
  if (ai.elem == 14 || aj.elem == 14) return 0.457;          // 2) Si
  // 3) C-N(+) (단 N 의 이중결합 수 `nd` 가 0)
  if ((ai.elem == 7 && ai.nd == 0 && ai.fc == 1 && aj.elem == 6) ||
      (aj.elem == 7 && aj.nd == 0 && aj.fc == 1 && ai.elem == 6))
    return 0.703;
  // 4) 타입코드 0x20 / 0x1e 쌍
  if ((ai.type_code == 0x20 && aj.type_code == 0x1e) ||
      (ai.type_code == 0x1e && aj.type_code == 0x20))
    return 0.683;
  // 5) C-O(-) 계열
  if ((ai.elem == 8 && ai.fc == -1 && aj.elem == 6) ||
      (aj.elem == 8 && aj.fc == -1 && ai.elem == 6) ||
      (ai.type_code == 0x20 && aj.type_code == 0x0c && aj.fc == -1) ||
      (ai.type_code == 0x0c && aj.type_code == 0x20 && ai.fc == -1))
    return 0.466;
  // 6) 방향족 플래그
  if (ai.plain && aj.plain) {
    if (ai.hyb == 2 && ai.next_to_multi && aj.hyb == 2 && aj.next_to_multi)
      return 0.441;
    if ((ai.hyb == 2 && ai.next_to_multi) || (aj.hyb == 2 && aj.next_to_multi))
      return 0.664;
    auto it = HYB.find({ai.hyb, aj.hyb});
    return it == HYB.end() ? 0.0 : it->second;
  }
  if (ai.plain || aj.plain) return 0.664;
  return 0.441;
}

}  // namespace

MInput mpeoe_build(const Mol& m, const TypeCodes& tc) {
  MInput in;
  const auto ion_mark = ion_mark_init(m);
  const auto& els = m.els();
  for (int i : m.heavy()) {
    P6 p;
    if (els[i] == "C") p = carbon(m, i);
    else if (els[i] == "N") p = nitrogen(m, i, tc.type_code[i]);
    else if (els[i] == "O") p = oxygen(m, i, tc.type_code[i]);
    else if (els[i] == "S") p = sulfur(m, i);
    else if (els[i] == "P") p = phosphorus(m, i);
    else if (!simple_param(els[i], &p)) { in.ok = false; return in; }
    if (!p.ok) { in.ok = false; return in; }
    MAtom at;
    at.elem = atomic_number(els[i]);
    at.hyb = m.hyb(i);
    at.a = p.a; at.b = p.b; at.aH = p.aH; at.bH = p.bH;
    at.nH = m.nH(i);
    at.fc = m.fcs()[i];
    at.q0 = p.q0; at.q0H = p.q0H;
    at.plain = (m.arclass(i) == 0 && m.auxclass(i) == 0);
    at.next_to_multi = m.next_to_multi(i);
    at.type_code = tc.type_code[i];
    at.ion_mark = ion_mark[i];
    int nd = 0;
    for (int j : m.nbr(i))
      if (m.order(i, j) == 2) nd++;
    at.nd = nd;
    in.atoms.push_back(at);
  }
  for (const auto& e : m.bonds())
    in.bonds.push_back({m.hpos(e.first), m.hpos(e.second)});
  return in;
}

Charges mpeoe(const MInput& in) {
  const int n = (int)in.atoms.size();
  Charges out;
  out.q.assign(n, 0.0);
  out.qh.assign(n, 0.0);
  if (!in.ok) return out;

  std::vector<std::vector<int>> nbrs(n);
  for (const auto& e : in.bonds) {
    nbrs[e.first].push_back(e.second);
    nbrs[e.second].push_back(e.first);
  }
  // 이웃 목록은 원자 번호 오름차순이다. 아래 비교가 이웃 **위치** 를
  // 원자 순번으로 쓰기 때문에 이 순서가 결과를 바꾼다. 결합 파일 순서로
  // 쌓으면 catechol·salicylate 가 2014 출력과 어긋난다.
  for (auto& x : nbrs) std::sort(x.begin(), x.end());

  std::vector<std::vector<double>> D(n, std::vector<double>(n, 0.0));
  for (const auto& e : in.bonds) {
    const double d = bond_damping(in.atoms[e.first], in.atoms[e.second]);
    D[e.first][e.second] = D[e.second][e.first] = d;
  }
  std::vector<double> dH(n), cp(n), cpH(n), chi(n), q(n);
  std::vector<std::vector<double>> qh(n), chiH(n);
  for (int i = 0; i < n; i++) {
    const MAtom& a = in.atoms[i];
    dH[i] = h_damping(a);
    cp[i] = a.a + a.b;
    cpH[i] = a.plain ? 3.389 : 13.594;
    chi[i] = a.a;
    q[i] = a.q0;
    qh[i].assign(a.nH, 0.0);
    chiH[i].assign(a.nH, a.aH);
  }

  int k = 1;
  for (; k <= MAXIT; k++) {
    double tot = 0.0;
    for (int i = 0; i < n; i++) {
      const MAtom& a = in.atoms[i];
      double s = 0.0;
      for (size_t pos = 0; pos < nbrs[i].size(); pos++) {
        const int j = nbrs[i][pos];
        const double f = std::pow(D[i][j], k);
        // 비교에 쓰는 chi 가 이웃 j 가 아니라 **위치 pos** 의 것이다 (`mpeoe.h`)
        const double left = chi[i], right = chi[pos];
        if (left <= right) s += f * ((chi[j] - chi[i]) / cp[i]);
        else s += f * -((chi[i] - chi[j]) / cp[j]);
      }
      if (a.nH) {
        const double fh = std::pow(dH[i], k);
        for (int t = 0; t < a.nH; t++) {
          if (chi[i] <= chiH[i][t])
            // 분자가 t 번째가 아니라 **항상 첫 수소** 다 (2014 출력)
            s += ((chiH[i][0] - chi[i]) * fh) / cp[i];
          else
            s += (-(chi[i] - chiH[i][t]) * fh) / cpH[i];
        }
      }
      q[i] += s;
      tot += std::fabs(s);
      if (a.nH) {
        const double fh = std::pow(dH[i], k);
        for (int t = 0; t < a.nH; t++) {
          double d;
          if (chiH[i][t] <= chi[i]) d = (fh * (chi[i] - chiH[i][t])) / cpH[i];
          else d = (fh * -(chiH[i][t] - chi[i])) / cp[i];
          qh[i][t] += d;
          tot += std::fabs(d);
        }
      }
    }
    for (int i = 0; i < n; i++) {
      const MAtom& a = in.atoms[i];
      chi[i] = q[i] * a.b + a.a;
      for (int t = 0; t < a.nH; t++) chiH[i][t] = a.bH * qh[i][t] + a.aH;
    }
    if (tot <= TOL) break;
  }

  // 수렴 뒤 수소 전하는 `(q0H + 수소 전하 합) / nH` 하나로 적는다.
  // `q0H` 는 반복에 안 들어가고 여기서 한 번만 더해지며, 그 평균 하나가
  // 그 원자의 수소 전부를 대표한다.
  for (int i = 0; i < n; i++) {
    const MAtom& a = in.atoms[i];
    if (!a.nH) continue;
    double s = a.q0H;
    for (double x : qh[i]) s += x;
    out.qh[i] = s / a.nH;
  }
  out.q = q;
  out.iters = k;
  return out;
}

}  // namespace gsi
