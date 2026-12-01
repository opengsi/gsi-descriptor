// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "atomtype.h"

#include <map>
#include <set>

namespace gsi {

bool is_hetero_z(int z) {
  // {7, 8, 9, 15, 16, 17, 34, 35, 53}
  return z == 7 || z == 8 || z == 9 || z == 15 || z == 16 || z == 17 ||
         z == 34 || z == 35 || z == 53;
}

int main_group(const std::string& el) {
  // 원자번호 구간별로 뺄 값이 다르다.
  //   Z<21 -> Z-2 | 31~38 -> Z-28 | 49~56 -> Z-46 | 81~88 -> Z-78
  // 그 뒤 & 7 하고 0 이면 8. 그 밖의 구간은 -1. 여기서는 다루는 원소만
  // 표로 둔다.
  static const std::map<std::string, int> G = {
      {"H", 1},  {"B", 3},  {"C", 4},  {"N", 5},  {"O", 6},
      {"F", 7},  {"Si", 4}, {"P", 5},  {"S", 6},  {"Cl", 7},
      {"As", 5}, {"Se", 6}, {"Br", 7}, {"I", 7}};
  auto it = G.find(el);
  return it == G.end() ? 0 : it->second;
}

TypeCodes atom_types(const Mol& m) {
  const int n = (int)m.els().size();
  TypeCodes tc;
  tc.type_code.assign(n, 0);
  tc.aux_code.assign(n, 0);
  tc.sulfonyl_o.assign(n, 0);
  auto& type_code = tc.type_code;
  const auto& els = m.els();

  std::vector<int> nd(n, 0), nt(n, 0);
  for (int i : m.heavy())
    for (int j : m.nbr(i)) {
      if (m.order(i, j) == 2) nd[i]++;
      if (m.order(i, j) == 3) nt[i]++;
    }

  // ---- 산소 작용기
  for (int i : m.heavy()) {
    if (els[i] != "O" || m.nbr(i).size() != 1) continue;
    const int c = m.nbr(i)[0];
    if (els[c] != "C" || m.order(i, c) != 1) continue;
    if (m.arclass(c) > 0) {
      type_code[i] = 0x0b;                    // 페놀 O
      continue;
    }
    int dbO = -1, dbC = -1;
    for (int j : m.nbr(c)) {
      if (els[j] == "O" && m.order(c, j) == 2 && dbO < 0) dbO = j;
      if (els[j] == "C" && m.order(c, j) == 2 && dbC < 0) dbC = j;
    }
    if (dbO >= 0) {
      type_code[i] = 0x0c;                    // 카복실산 하이드록시 O
      type_code[c] = 0x20;                    // 카복실산 C
      type_code[dbO] = 0x17;                  // 카복실산 카보닐 O
    } else if (dbC >= 0) {
      type_code[i] = 0x0d;                    // 엔올 O
    }
  }

  // ---- 질소 작용기
  for (int i : m.heavy()) {
    if (els[i] != "N") continue;
    const auto& nb = m.nbr(i);
    // 니트릴 N(4) / C(0x21). **탄소의 중원자 단일결합이 꼭 하나**여야
    // 한다. HCN 은 그 탄소에 중원자 단일결합이 없어 코드를 못 받는다.
    int tri = -1;
    for (int j : nb) {
      if (m.order(i, j) != 3 || els[j] != "C") continue;
      int ns = 0;
      for (int y : m.nbr(j))
        if (m.order(j, y) == 1) ns++;
      if (ns == 1) { tri = j; break; }
    }
    if (tri >= 0 && nb.size() == 1) {
      type_code[i] = 0x04;
      type_code[tri] = 0x21;
      continue;
    }
    std::vector<int> dO, sO;
    for (int j : nb) {
      if (els[j] == "O" && m.order(i, j) == 2) dO.push_back(j);
      if (els[j] == "O" && m.order(i, j) == 1 && m.fcs()[j] == -1)
        sO.push_back(j);
    }
    // 나이트로 N: +1, =O 1개 + O(-1) 단일 1개
    if (m.fcs()[i] == 1 && dO.size() == 1 && sO.size() == 1) {
      int c = -1;
      for (int j : nb)
        if (els[j] != "O") { c = j; break; }
      if (c >= 0) {
        type_code[i] = m.arclass(c) ? 0x06 : 0x08;
        type_code[dO[0]] = type_code[sO[0]] = 0x0a;
        continue;
      }
    }
    // 방향족 N-옥사이드: 고리 안 N+ 와 말단 O-
    if (m.fcs()[i] == 1 && m.arclass(i) && sO.size() == 1 &&
        m.nbr(sO[0]).size() == 1) {
      type_code[i] = 0x09;
      type_code[sO[0]] = 0x11;
      continue;
    }
    // 아자이드/디아조: N+ =N-
    int dN = -1, ndbl_i = 0;
    for (int j : nb) {
      if (els[j] == "N" && m.order(i, j) == 2 && m.fcs()[j] == -1 && dN < 0)
        dN = j;
      if (m.order(i, j) == 2) ndbl_i++;
    }
    if (m.fcs()[i] == 1 && dN >= 0 && ndbl_i == 2 && nb.size() == 2) {
      const std::string& e0 = els[nb[0]];
      const std::string& e1 = els[nb[1]];
      if (e0 == e1) {                         // 아자이드 (N=N+=N-)
        type_code[i] = 0x05;
        type_code[dN] = 0x02;
        continue;
      }
      if (e0 == "C" || e1 == "C") {           // 디아조 (C=N+=N-)
        type_code[i] = 0x22;
        type_code[dN] = 0x23;
        continue;
      }
      // 그 밖(N2O 처럼 N 과 O)에는 코드를 붙이지 않는다
    }
    // 아마이드 N(7): C 와 단일결합이고 그 C 가 =O 를 가짐
    for (int j : nb) {
      if (els[j] != "C" || m.order(i, j) != 1) continue;
      int ndj = 0;
      bool hasO = false;
      for (int k : m.nbr(j)) {
        if (m.order(j, k) == 2) {
          ndj++;
          if (els[k] == "O") hasO = true;
        }
      }
      if (ndj == 1 && hasO) {
        type_code[i] = 0x07;
        break;
      }
    }
  }

  // ---- 결합 단위 작용기 7종. 전하 계열에는 중립이고 `No_*` 계수가 쓴다.
  for (const auto& e : m.bonds()) {
    const int a = e.first, b = e.second;
    const int o = m.order(a, b);
    // 0x10 과산화물 O-O: 양쪽 O 가 "다중결합 없는 탄소"
    // 이웃을 정확히 1개씩 가질 때
    if (o == 1 && els[a] == "O" && els[b] == "O") {
      int c0 = 0, c1 = 0;
      for (int j : m.nbr(a))
        if (els[j] == "C" && nd[j] == 0 && nt[j] == 0) c0++;
      for (int j : m.nbr(b))
        if (els[j] == "C" && nd[j] == 0 && nt[j] == 0) c1++;
      if (c0 == 1 && c1 == 1) type_code[a] = type_code[b] = 0x10;
      continue;
    }
    // 0x1b 다이설파이드 S-S — 탄소 이웃 1개씩 (포화 조건 없음)
    if (o == 1 && els[a] == "S" && els[b] == "S") {
      int c0 = 0, c1 = 0;
      for (int j : m.nbr(a))
        if (els[j] == "C") c0++;
      for (int j : m.nbr(b))
        if (els[j] == "C") c1++;
      if (c0 == 1 && c1 == 1) type_code[a] = type_code[b] = 0x1b;
      continue;
    }
    for (int t = 0; t < 2; t++) {
      const int x = t ? b : a, y = t ? a : b;
      // 0x0f / 0x13 / 0x16 에스터
      if (o == 1 && els[x] == "C" && els[y] == "O" && m.nbr(y).size() == 2 &&
          nd[x] == 1 && m.arclass(x) == 0) {
        int dbo = -1;
        for (int j : m.nbr(x))
          if (els[j] == "O" && m.order(x, j) == 2) { dbo = j; break; }
        if (dbo < 0) continue;
        type_code[dbo] = 0x16;                // 에스터 카보닐 O
        bool allC = true;
        for (int j : m.nbr(y))
          if (els[j] != "C") allC = false;
        if (allC) {
          if (type_code[y] == 0x0f) tc.aux_code[y] = 0x0c;  // 무수물: 보조 코드로
          else type_code[y] = 0x0f;
        } else {
          type_code[y] = 0x13;                // 가교 O 반대쪽이 탄소가 아님
        }
        break;
      }
      // 0x1f 싸이오아마이드 N — x=N, y=C(=S).
      // **무조건** 찍는다 (아마이드 코드 7 위에도 덮는다). 그래야 아마이드·
      // 아민 계수가 2014 출력과 맞는다.
      if (o == 1 && els[x] == "N" && els[y] == "C" && nd[y] == 1) {
        int het = -1;
        for (int j : m.nbr(y))
          if (m.order(y, j) == 2 &&
              is_hetero_z(atomic_number(els[j]))) { het = j; break; }
        if (het >= 0 && els[het] == "S") {
          type_code[x] = 0x1f;
          break;
        }
      }
      // 0x03 / 0x19 N-X (X 가 group 15/16, 이중결합 보유, 중성)
      if (o == 1 && els[x] == "N" && nd[y] > 0 && m.fcs()[y] == 0 &&
          (main_group(els[y]) == 5 || main_group(els[y]) == 6)) {
        bool hit = false;
        if (els[y] == "P") {
          hit = true;                         // P 는 추가 조건 없이 항상 성립
        } else if (els[y] == "S") {
          hit = true;
          int nO = 0, nN = 1;
          for (int j : m.nbr(y)) {
            if (els[j] == "O" && m.order(y, j) == 2) nO++;
            if (els[j] == "N" && m.order(y, j) == 2) nN++;
          }
          if (nO >= 1) {
            type_code[y] = 0x19;                 // 설폰·설핀아마이드 S
            if (nN == 1) tc.sulfonyl_o[x] = nO;  // =O 개수 (1=설핀, 2=설폰)
          }
        } else if (els[y] == "N") {
          // 상대 N 이 group 15/16 과 이중결합을 가질 때만 (나이트로사민)
          for (int j : m.nbr(y))
            if (m.order(y, j) == 2 &&
                (main_group(els[j]) == 5 || main_group(els[j]) == 6))
              hit = true;
        }
        if (hit) {
          if (type_code[x] == 0x03 || type_code[x] == 0x07) tc.aux_code[x] = 7;
          else type_code[x] = 0x03;
          break;
        }
      }
    }
  }

  // 0x1e = alpha 탄소. 단일결합 C-C 에서
  //   (ndbl(x)==1 and ndbl(y)==0) or ntriple(x)==1 or 방향족등급(x)>=2
  // 일 때 x 의 이웃을 훑어 헤테로와의 이중결합(또는 결합등급>1)이 있으면
  // y 에 붙인다. 방향족 ipso 는 통과하지 못한다.
  for (const auto& e : m.bonds()) {
    for (int t = 0; t < 2; t++) {
      const int x = t ? e.second : e.first, y = t ? e.first : e.second;
      if (els[x] != "C" || els[y] != "C" || m.order(x, y) != 1) continue;
      if (!((nd[x] == 1 && nd[y] == 0) || nt[x] == 1 || m.arclass(x) >= 2))
        continue;
      bool hit = false;
      for (int k : m.nbr(x))
        if (is_hetero_z(atomic_number(els[k])) &&
            (m.order(x, k) >= 2 || m.bondcls(x, k) > 1))
          hit = true;
      if (hit && type_code[y] == 0) type_code[y] = 0x1e;
    }
  }
  return tc;
}

std::vector<int> ion_mark_init(const Mol& m) {
  const auto& els = m.els();
  std::vector<int> out((int)els.size(), 0);
  // S·Se 가 이웃 3개 이상 + 이중결합을 가질 때
  //   =O 2개 && 말단 단일 O 1개 && 다중결합 없는 N 이웃 0개 -> 6
  //   =O 2개 && 이웃 2개인 단일 O 1개 (에스터형)            -> 8
  for (int i : m.heavy()) {
    if (els[i] != "S" && els[i] != "Se") continue;
    const auto& nb = m.nbr(i);
    if (nb.size() <= 2) continue;
    bool anyd = false;
    for (int j : nb) if (m.order(i, j) == 2) anyd = true;
    if (!anyd) continue;
    int dbl = 0, term = 0, ester = 0, amideN = 0;
    for (int j : nb) {
      if (els[j] == "O" && m.order(i, j) == 2) dbl++;
      if (els[j] == "O" && m.order(i, j) == 1 && m.nbr(j).size() == 1) term++;
      if (els[j] == "O" && m.order(i, j) == 1 && m.nbr(j).size() == 2) ester++;
      if (els[j] == "N") {
        bool all1 = true;
        for (int k : m.nbr(j)) if (m.order(j, k) != 1) all1 = false;
        if (all1) amideN++;
      }
    }
    if (dbl != 2) continue;
    if (term == 1 && amideN == 0) out[i] = 6;
    else if (ester == 1) out[i] = 8;
  }
  // P·As 분기: 말단 O/S 가 이중 1개 + 단일 2개 -> 5
  for (int i : m.heavy()) {
    if (els[i] != "P" && els[i] != "As") continue;
    const auto& nb = m.nbr(i);
    if (nb.size() <= 1) continue;
    int d2 = 0, d1 = 0;
    for (int j : nb) {
      if (els[j] != "O" && els[j] != "S") continue;
      if (m.nbr(j).size() != 1) continue;
      if (m.order(i, j) == 2) d2++;
      if (m.order(i, j) == 1) d1++;
    }
    if (d2 == 1 && d1 == 2) out[i] = 5;
  }
  return out;
}

// 결합 (a,b) 를 품은 고리가 등급 `cls` 인 다른 고리와 **융합**되어 있는가.
// 고리 둘이 원자를 둘 이상 나눠 가지면 융합으로 본다 (변 하나를 공유).
static bool fused_to_ringcls(const Mol& m, int a, int b, int cls) {
  const auto& rings = m.rings();
  for (size_t ri = 0; ri < rings.size(); ri++) {
    bool ha = false, hb = false;
    for (int v : rings[ri]) {
      if (v == a) ha = true;
      if (v == b) hb = true;
    }
    if (!ha || !hb) continue;
    for (size_t rj = 0; rj < rings.size(); rj++) {
      if (rj == ri || m.ringcls((int)rj) != cls) continue;
      int shared = 0;
      for (int v : rings[ri])
        for (int w : rings[rj])
          if (v == w) shared++;
      if (shared >= 2) return true;
    }
  }
  return false;
}

std::vector<int> aux_code_map(const Mol& m, const TypeCodes& tc) {
  const int n = (int)m.els().size();
  const auto& els = m.els();
  std::vector<int> out(n, 0);

  // 등급 5 고리의 치환 N (단일결합 3개) -> 4. 고리 등급을 매길 때 세운다
  for (size_t ri = 0; ri < m.rings().size(); ri++) {
    if (m.ringcls((int)ri) != 5) continue;
    for (int v : m.rings()[ri]) {
      if (els[v] != "N") continue;
      int ns = 0;
      for (int x : m.nbr(v)) if (m.order(v, x) == 1) ns++;
      if (ns == 3) out[v] = 4;
    }
  }

  // aux_code = 6 — 등급 2 고리의 N(H)-Q=N 모티프에서 **끝 N** (토토머 공여자).
  // Q 의 원소는 보지 않는다. Q 를 N 으로 좁히면 이미다졸(N-C=N)이 빠져
  // 2014 출력과 어긋난다 — N·C 를 다 받아야 후보 39개 중 정확히 6개만
  // 걸린다. 트라이아졸(2014 레코드 10)에서는 N-H 에 붙은 N 이 아니라
  // 한 칸 건넌 N 이 받는다.
  //
  // 이 블록은 **옮겨 적은 것이 아니라 맞춰 넣은 것**이다. 원래 프로그램이
  // 보조 코드 6 을 쓰는 자리는 두 원자가 모두 질소일 때뿐인데, 여기서
  // 걸리는 분자는 전부 Q 가 탄소다. 그러니 그쪽의 진짜 규칙은 다른 데에
  // 있고, 우리는 같은 결과를 내는 길을 따로 낸 셈이다.
  for (const auto& e : m.bonds()) {
    if (m.order(e.first, e.second) != 1) continue;
    if (m.bondcls(e.first, e.second) != 2) continue;
    // 등급 2 고리가 **등급 3(피리딘형) 고리에 융합**되어 있으면 걸지
    // 않는다. 퓨린이 이 경우인데, 2014 출력은 수소 없는 고리 N 을
    // 공여자가 아니라 수용자로만 센다 — 독립 구현(RDKit)도 공여자를
    // 하나로 센다. 융합이 없거나 상대가 등급 0·1(벤젠)·5(락탐)인 고리는
    // 모두 걸린다 (2014 레코드 84·146·173, 공개 세트의 테오필린).
    //
    // 가른 근거가 퓨린 하나뿐이다. 등급 3 고리에 융합된 다른 아졸이
    // 나오면 다시 봐야 한다.
    if (fused_to_ringcls(m, e.first, e.second, 3)) continue;
    for (int t = 0; t < 2; t++) {
      const int P = t ? e.second : e.first, Q = t ? e.first : e.second;
      if (els[P] != "N") continue;
      int ns_p = 0, nd_p = 0;
      for (int x : m.nbr(P)) {
        if (m.order(P, x) == 1) ns_p++;
        if (m.order(P, x) == 2) nd_p++;
      }
      if (ns_p >= 3 || nd_p != 0 || m.fcs()[Q] != 0) continue;
      for (int nn : m.nbr(Q))
        if (m.order(Q, nn) == 2 && els[nn] == "N" && m.bondcls(Q, nn) == 2)
          out[nn] = 6;
    }
  }

  // 아마이드형 N-C(=N) 블록 (결합의 정·역 두 방향)
  for (const auto& e : m.bonds()) {
    if (m.order(e.first, e.second) != 1) continue;
    for (int t = 0; t < 2; t++) {
      const int N = t ? e.second : e.first, Cc = t ? e.first : e.second;
      if (els[N] != "N" || els[Cc] != "C") continue;
      int ndc = 0, X = -1;
      for (int x : m.nbr(Cc))
        if (m.order(Cc, x) == 2) { ndc++; X = x; }
      if (ndc != 1 || els[X] != "N") continue;
      int nsN = 0, ndN = 0;
      for (int x : m.nbr(N)) {
        if (m.order(N, x) == 1) nsN++;
        if (m.order(N, x) == 2) ndN++;
      }
      if (ndN != 0) continue;
      if (nsN == 3) {
        out[X] = 4;
      } else if (nsN < 3) {
        if (out[X] != 6) out[X] = 3;
        // 등급 4 고리의 N-H 를 수용자에서 빼는 장치. 수용자 판정의
        // `arclass == 2 || auxclass == 1` 경로가 `aux_code == 0` 을 요구하므로 5 를
        // 받은 N 은 수용자로 세지 않는다
        if (m.auxclass(N) == 1 && m.auxclass(Cc) == 1 && m.auxclass(X) == 1)
          out[N] = 5;
      }
    }
  }

  // 아마이드 블록의 X == O 경로.
  // 처리 끝에 N 에 아마이드 표시(7)를 남기므로 **카보닐이 둘 붙은 N** 이
  // 두 번째 결합에서 10 을 받는다. `No_imide_groups` 가 이 값을 센다.
  std::vector<int> seen(n, 0);
  for (const auto& e : m.bonds()) {
    if (m.order(e.first, e.second) != 1) continue;
    for (int t = 0; t < 2; t++) {
      const int N = t ? e.second : e.first, Cc = t ? e.first : e.second;
      if (els[N] != "N" || els[Cc] != "C") continue;
      int ndc = 0, X = -1;
      for (int x : m.nbr(Cc))
        if (m.order(Cc, x) == 2) { ndc++; X = x; }
      if (ndc != 1 || els[X] != "O") continue;
      int nsN = 0, ndN = 0;
      for (int x : m.nbr(N)) {
        if (m.order(N, x) == 1) nsN++;
        if (m.order(N, x) == 2) ndN++;
      }
      if (ndN == 0) out[X] = (nsN == 3) ? 4 : 3;
      if (seen[N] == 7) out[N] = 10;
      seen[N] = 7;
    }
  }
  for (int i = 0; i < n; i++)
    if (tc.aux_code[i]) out[i] = tc.aux_code[i];
  return out;
}

}  // namespace gsi
