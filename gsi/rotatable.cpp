// 회전가능 결합 수.
//
// 결합마다 아래 배제 조건을 **차례로** 검사해 하나도 걸리지 않은 결합만
// 센다. 양끝 중 카복실산 탄소(타입 코드 0x20)가 있는 결합은 처음부터
// 뺀다. 앞 분기가 판정을 끝내면 뒤 분기는 보지 않으므로 분기 순서를
// 바꾸면 2014 출력과 어긋난다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include <map>
#include <set>
#include <string>

#include "counts.h"

namespace gsi {

namespace {

bool is_one_of(const std::string& e, std::initializer_list<const char*> s) {
  for (const char* x : s)
    if (e == x) return true;
  return false;
}

int ndbl(const Mol& m, int v) {
  int n = 0;
  for (int x : m.nbr(v))
    if (m.order(v, x) == 2) n++;
  return n;
}

bool nomul(const Mol& m, int v) {
  for (int x : m.nbr(v))
    if (m.order(v, x) != 1) return false;
  return true;
}

bool arom(const Mol& m, int v) {            // 방향족 등급 또는 등급 4 고리
  return m.arclass(v) >= 1 || m.auxclass(v) == 1;
}

bool nonarN(const Mol& m, int v) {          // 고리 등급이 없는 N
  return m.els()[v] == "N" && m.arclass(v) == 0 && m.auxclass(v) == 0;
}

// 타입 코드 0x20 — 카복실산 탄소. 비방향족 탄소이고 이중결합이 정확히
// 1개이며 그 상대가 O 이고, 말단 O 와 단일결합으로 이어져 있다. 양끝 중
// 하나라도 이 탄소면 그 결합은 세지 않는다.
bool acid_c(const Mol& m, int v) {
  if (m.els()[v] != "C" || m.arclass(v) >= 1) return false;
  int nd = 0, d0 = -1;
  for (int x : m.nbr(v))
    if (m.order(v, x) == 2) { nd++; d0 = x; }
  if (nd != 1 || m.els()[d0] != "O") return false;
  for (int x : m.nbr(v))
    if (m.els()[x] == "O" && m.order(v, x) == 1 && m.nbr(x).size() == 1)
      return true;
  return false;
}

}  // namespace

int rotatable(const Mol& m) {
  int n = 0;
  for (const auto& e : m.bonds()) {
    const int a = e.first, b = e.second;
    const int o = m.order(a, b);
    // 양끝 중 카복실산 탄소가 있으면 제외
    if (acid_c(m, a) || acid_c(m, b)) continue;
    if (o != 1) continue;                   // 다중결합
    if (m.rbond(a, b)) continue;            // 고리 결합
    const int degA = (int)m.nbr(a).size(), degB = (int)m.nbr(b).size();
    // 말단 원자에 걸친 결합은 제외. 말단은 **중원자 이웃이 하나뿐인가**
    // 가 전부이고 명시적 수소 수는 더하지 않는다 — 수소를 적어 넣은
    // 입력에서도 2014 소프트웨어 3.0 은 에테인(C2H6) C-C 를 세지 않는다 (프로페인
    // 0, 뷰테인 1). 2014 입력에는 명시적 수소가 없어 출력으로는 드러나지
    // 않는다.
    if (degA == 1 || degB == 1) continue;
    const std::string& ea = m.els()[a];
    const std::string& eb = m.els()[b];
    const int nda = ndbl(m, a), ndb = ndbl(m, b);

    // 다중결합 없는 비방향족 N 이 방향족 원자와 이어지면
    // 회전 불가 (아닐린형)
    if ((nonarN(m, a) && nomul(m, a) && arom(m, b)) ||
        (nonarN(m, b) && nomul(m, b) && arom(m, a)))
      continue;

    // N-C 단일결합이고 그 C 가 O·N·S 와 이중결합
    // (아마이드·에스터·아미딘·싸이오아마이드)
    bool amide = false;
    for (int t = 0; t < 2; t++) {
      const int v = t ? b : a, w = t ? a : b;
      if (m.els()[v] == "N" && m.els()[w] == "C" && ndbl(m, w) == 1) {
        for (int x : m.nbr(w))
          if (m.order(w, x) == 2) {
            // 이중결합 상대가 전기음성 원소라도 O·N·S 일 때만 회전
            // 불가로 본다
            if (is_one_of(m.els()[x], {"O", "N", "S"})) amide = true;
            break;
          }
      }
    }
    if (amide) continue;

    // N-S 단일결합에서 S 가 전하 0 이고 =O 를 가지는 **S** 일 때만 회전
    // 불가 (설폰아마이드). N-N(=O) 는 안 걸려 회전 가능이다.
    bool sulfonamide = false;
    for (int t = 0; t < 2; t++) {
      const int v = t ? b : a, w = t ? a : b;
      if (m.els()[v] != "N" || m.els()[w] != "S") continue;
      if (m.fcs()[w] != 0) continue;
      bool any_d = false, has_o = false;
      for (int x : m.nbr(w))
        if (m.order(w, x) == 2) {
          any_d = true;
          if (m.els()[x] == "O") has_o = true;
        }
      if (any_d && has_o) sulfonamide = true;
    }
    if (sulfonamide) continue;

    // 나이트로기의 N-X 단일결합
    auto nitro_n = [&](int v, int w) {
      if (m.els()[v] != "N" || m.fcs()[v] != 1 || m.fcs()[w] != 0) return false;
      int ns = 0, nd = 0;
      for (int x : m.nbr(v)) {
        if (m.order(v, x) == 1) ns++;
        if (m.order(v, x) == 2) nd++;
      }
      if (ns != 2 || nd != 1) return false;
      int n2 = 0, nm = 0;
      for (int x : m.nbr(v)) {
        if (m.nbr(x).size() != 1 || m.els()[x] != "O") continue;
        if (m.order(v, x) == 2) n2++;
        else if (m.fcs()[x] == -1) nm++;
      }
      return n2 == 1 && nm == 1;
    };
    if (nitro_n(a, b) || nitro_n(b, a)) continue;

    // 단일결합 4개인 탄소에 **말단** 이웃이 같은 원소로 3개
    // (tert-부틸 · CF3 · CCl3 · CBr3 · CI3). a 가 조건을 채우면 a 만,
    // 아니면 b 만 본다 (대칭이 아니다).
    auto tri_terminal = [&](int v, bool* applies) {
      *applies = false;
      if (m.els()[v] != "C") return false;
      int ns = 0;
      for (int x : m.nbr(v))
        if (m.order(v, x) == 1) ns++;
      if (ns != 4) return false;
      *applies = true;
      std::map<std::string, int> cnt;
      for (int x : m.nbr(v))
        if (m.nbr(x).size() == 1 &&
            is_one_of(m.els()[x], {"C", "F", "Cl", "Br", "I"}))
          cnt[m.els()[x]]++;
      for (const auto& kv : cnt)
        if (kv.second == 3) return true;
      return false;
    };
    {
      bool applies = false;
      bool t = tri_terminal(a, &applies);
      if (!applies) t = tri_terminal(b, &applies);
      if (applies && t) continue;
    }

    // 양쪽이 이중결합 1개를 가진 탄소
    if (ea == "C" && nda == 1 && eb == "C" && ndb == 1) {
      int cnt = 0;
      for (int t = 0; t < 2; t++) {
        const int v = t ? b : a;
        for (int x : m.nbr(v))
          if (m.order(v, x) == 2 && m.nbr(x).size() == 1 &&
              is_one_of(m.els()[x], {"O", "S"}))
            cnt++;
      }
      if (cnt == 2) continue;               // 1,2-다이카보닐
      n++;
      continue;
    }
    // P·S·As·Se 가 4배위면 말단 O 를 센다
    int term_o = -1;
    if (is_one_of(ea, {"P", "S", "As", "Se"}) && degA == 4) {
      term_o = 0;
      for (int x : m.nbr(a))
        if (m.nbr(x).size() == 1 && m.els()[x] == "O" && x != b) term_o++;
    } else if (is_one_of(eb, {"P", "S", "As", "Se"}) && degB == 4) {
      term_o = 0;
      for (int x : m.nbr(b))
        if (m.nbr(x).size() == 1 && m.els()[x] == "O" && x != a) term_o++;
    }
    if (term_o >= 0) {
      if (term_o > 2) continue;             // 설포닐·포스페이트
      n++;
      continue;
    }
    // 비방향족 N(이중결합 보유) - 방향족 상대 -> 회전 불가
    auto amN = [&](int v) {                 // 고리 등급 없는 N, 이중결합 보유
      return nonarN(m, v) && ndbl(m, v) >= 1;
    };
    if (amN(a) && arom(m, b)) continue;
    if (!amN(b)) {
      n++;
      continue;
    }
    if (m.arclass(a) >= 1) continue;
    if (m.auxclass(a) == 1) continue;
    n++;
  }
  return n;
}

}  // namespace gsi
