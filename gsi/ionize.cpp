// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "ionize.h"

#include <algorithm>
#include <string>

namespace gsi {

namespace {

const int METAL[] = {3, 4, 11, 12, 19, 20, 37, 38, 55, 56, 87, 88};
const int HALO4[] = {9, 17, 35, 53};

bool in_list(int z, const int* a, int n) {
  for (int i = 0; i < n; i++)
    if (a[i] == z) return true;
  return false;
}

bool is_metal(int z) { return in_list(z, METAL, 12); }
bool is_halo4(int z) { return in_list(z, HALO4, 4); }

// 16족의 O·S (Se 는 들지 않는다)
bool is_g68(const std::string& e) { return e == "O" || e == "S"; }

bool nomul(const Mol& m, int v) {
  for (int x : m.nbr(v))
    if (m.order(v, x) != 1) return false;
  return true;
}

int nd_of(const Mol& m, int v) {
  int n = 0;
  for (int x : m.nbr(v))
    if (m.order(v, x) == 2) n++;
  return n;
}

}  // namespace

std::vector<std::vector<int>> topo_dist(const Mol& m) {
  const int n = (int)m.els().size();
  std::vector<std::vector<int>> D(n, std::vector<int>(n, -1));
  for (int s : m.heavy()) {
    std::vector<int> q{s};
    D[s][s] = 0;
    for (size_t h = 0; h < q.size(); h++) {
      const int u = q[h];
      for (int w : m.nbr(u))
        if (D[s][w] < 0) {
          D[s][w] = D[s][u] + 1;
          q.push_back(w);
        }
    }
  }
  return D;
}

IonCtx ionize(const Mol& m, const TypeCodes& tc) {
  const auto& els = m.els();
  const int n = (int)els.size();
  IonCtx ic;
  ic.aux_map = aux_code_map(m, tc);
  ic.ion_mark = ion_mark_init(m);
  ic.ion_charge.assign(n, 0);
  ic.code.assign(n, 0);
  for (int i : m.heavy()) ic.ion_charge[i] = m.fcs()[i];
  auto& ion_charge = ic.ion_charge;
  auto& code = ic.code;
  auto& ion_mark = ic.ion_mark;
  auto deg = [&](int v) { return (int)m.nbr(v).size(); };

  for (int i : m.heavy()) {
    const std::string& el = els[i];
    const auto& nb = m.nbr(i);
    int nd = 0, ns = 0;
    for (int x : nb) {
      if (m.order(i, x) == 2) nd++;
      if (m.order(i, x) == 1) ns++;
    }

    if (el == "N") {                                   // 아민(+1) · 산성 N(-1)
      if (nomul(m, i)) {
        if (ic.aux_map[i] == 0x0b || m.next_to_multi(i)) {
          if (ic.aux_map[i] == 7 && deg(i) < 3) {
            ion_charge[i] = -1;
            code[i] = 0x70;
          }
        } else {
          bool allC = true;
          for (int x : nb)
            if (els[x] != "C") allC = false;
          if (allC) {
            ion_charge[i] = 1;
            code[i] = 0x6f;
          }
        }
      }
    } else if (el == "C") {                            // 아미딘·구아니딘·카복실산
      if (!(deg(i) < 4 && m.arclass(i) == 0 && m.auxclass(i) == 0 &&
            m.fcs()[i] == 0 && ns > 1 && nd == 1))
        continue;
      std::vector<int> dN, sN, dO, sO;
      int cf = 0, dq = 0;
      for (int x : nb) {
        const int bo = m.order(i, x);
        if (els[x] == "N" && m.arclass(x) == 0 && m.auxclass(x) == 0) {
          if (bo == 2) {
            bool skip = false;
            for (int y : m.nbr(x))
              if (m.auxclass(y) == 2) skip = true;
            if (skip) continue;
            if (!m.next_to_multi(x)) dN.push_back(x);
          } else if (bo == 1 && ion_mark[x] != 1) {
            bool bump = false;
            for (int y : m.nbr(x))
              if (m.arclass(y) == 2 || m.auxclass(y) > 1) bump = true;
            if (bump) { dq++; continue; }
            sN.push_back(x);
          }
        } else if (is_g68(els[x]) && deg(x) == 1) {
          if (bo == 2) dO.push_back(x);
          else if (bo == 1) sO.push_back(x);
        } else if (els[x] == "C" && ion_mark[x] == 4) {
          cf++;
        }
      }
      if (dN.size() == 1 && sN.size() == 1 && dq == 0 &&
          ion_mark[sN[0]] != 2) {                      // 아미딘
        if (cf == 0) ion_charge[dN[0]] = 1;
        if (deg(sN[0]) == 3) code[dN[0]] = 0x6f;
        else code[dN[0]] = code[sN[0]] = 0x79;
        ion_mark[sN[0]] = 2;
        ion_mark[i] = 4;
        continue;
      }
      if (dN.size() == 1 && sN.size() == 2 && dq == 0) {  // 구아니딘
        const int A = sN[0], B = sN[1];
        if (ion_mark[A] != 2 && ion_mark[B] != 2) ion_charge[dN[0]] = 1;
        const int dA = deg(A), dB = deg(B);
        if (dA == 3 && dB == 3) code[dN[0]] = 0x6f;
        else if (dA == 3) code[dN[0]] = code[B] = 0x79;
        else if (dB == 3) code[dN[0]] = code[A] = 0x79;
        else code[dN[0]] = code[A] = code[B] = 0x83;
        ion_mark[A] = ion_mark[B] = 2;
        continue;
      }
      if (dO.size() == 1 && sO.size() == 1) {          // 카복실산
        ion_charge[sO[0]] = -1;
        code[dO[0]] = code[sO[0]] = 0x7a;
      }
    }
    // 말단 싸이올(S–H)은 음이온으로 두지 않는다. 2014 출력에는 싸이올이
    // 들어 있는 분자가 없어 오랫동안 판정할 수 없었는데, 공개 세트의
    // 싸이오페놀에서 2014 소프트웨어는 이 S 를 **전하기로 세지 않는다**
    // (`2D_VSA_chargable_groups` 가 0 이고 CATS 의 Neg 도 전부 0 이다).
    // 방향족에 붙은 싸이올 하나로 확인한 것이라, 지방족 싸이올이 어떻게
    // 되는지는 아직 모른다.
    //
    // **화학적으로는 2014 쪽이 틀렸다.** 싸이오페놀의 S-H 는 pKa 6.6 으로
    // 페놀(9.95)보다도 센 산이다. 값을 맞추려고 따라가는 것이지 옳아서가
    // 아니다 — 올바른 값을 내는 구현이라면 여기서 음이온으로 두어야 한다.

    if ((el == "P" || el == "As") && deg(i) > 1) {     // 인산·아르손산
      std::vector<int> dO, sO;
      for (int x : nb) {
        if (!is_g68(els[x]) || deg(x) != 1) continue;
        if (m.order(i, x) == 2) dO.push_back(x);
        if (m.order(i, x) == 1) sO.push_back(x);
      }
      if (dO.empty()) {
        if (sO.size() == 2 && deg(i) < 4) {
          ion_charge[sO[0]] = -1;
          code[sO[0]] = code[sO[1]] = 0x7a;
        }
      } else if (dO.size() == 1) {
        if (sO.size() == 1) {
          ion_charge[sO[0]] = -1;
          code[dO[0]] = code[sO[0]] = 0x7a;
        } else if (sO.size() == 2) {
          ion_charge[sO[0]] = ion_charge[sO[1]] = -1;
          code[sO[0]] = code[sO[1]] = code[dO[0]] = 0xe8;
        }
      }
    }

    if ((el == "S" || el == "Se") && deg(i) > 2 && nd > 0) {  // 설폰산·설페이트계
      std::vector<int> dO, sO;
      int brO = 0, nN = 0;
      for (int x : nb) {
        const int bo = m.order(i, x);
        if (is_g68(els[x])) {
          if (bo == 2 && deg(x) == 1) dO.push_back(x);
          else if (bo == 1) {
            if (deg(x) == 1) sO.push_back(x);
            else if (deg(x) == 2) brO++;
          }
        } else if (els[x] == "N" && nomul(m, x)) {
          nN++;
        }
      }
      if (dO.size() == 1) {
        if (sO.size() == 1) {
          ion_charge[sO[0]] = -1;
          code[dO[0]] = code[sO[0]] = 0x7a;
        }
      } else if (dO.size() == 2) {
        if (sO.size() == 1 && nN == 0) {
          ion_charge[sO[0]] = -1;
          code[sO[0]] = code[dO[0]] = code[dO[1]] = 0x84;
        } else if (brO == 1) {
          ion_mark[i] = 8;
        } else if (sO.size() == 2) {
          ion_charge[sO[0]] = ion_charge[sO[1]] = -1;
          code[sO[0]] = code[sO[1]] = 0x8e;
          code[dO[0]] = code[dO[1]] = 0x8e;
        }
        if (brO != 1) ion_mark[i] = 6;
      }
    }

    if ((el == "F" || el == "Cl" || el == "Br" || el == "I") &&
        deg(i) == 0) {                                 // 할로겐화 음이온
      ion_charge[i] = -1;
      code[i] = 0x70;
    }
  }

  // ---- 마무리. **이온화 자리를 줄인다.**
  std::vector<int> amines, carbox, mark5;
  for (int i : m.heavy()) {
    if (els[i] == "N" && ion_charge[i] == 1 && nd_of(m, i) == 0 &&
        code[i] == 0x6f)
      amines.push_back(i);
    if (els[i] == "O" && m.nbr(i).size() == 1 &&
        m.order(i, m.nbr(i)[0]) == 1 && els[m.nbr(i)[0]] == "C" &&
        code[i] == 0x7a)
      carbox.push_back(i);
    if (ion_mark[i] == 5) mark5.push_back(i);
  }
  auto zero_terminal = [&](int v) {
    for (int x : m.nbr(v))
      if (is_g68(els[x]) && m.nbr(x).size() == 1 && ion_charge[x] == -1)
        ion_charge[x] = 0;
  };
  // (1) `ion_mark == 5` 인 P·As (인산계) 의 말단 O/S 에서 -1 을 지운다
  int consumed = 0, t = 0, ahead = 1;
  while (!mark5.empty() && t < (int)mark5.size()) {
    if (t < (int)carbox.size()) {
      zero_terminal(mark5[t]);
    } else if (ahead < (int)mark5.size()) {
      zero_terminal(mark5[t]);
      consumed++;
      ahead++;
      t++;
    }
    t++;
    consumed++;
    ahead++;
  }
  // (2) 카복실레이트 O 목록의 **앞 절반**을 0 으로. 다이카복실산이면 하나만
  //     이온화 상태로 남는다
  for (int k = consumed; k < (int)carbox.size() / 2; k++)
    ion_charge[carbox[k]] = 0;
  // (3) 위상거리 2~3 인 양전하 아민 쌍은 한쪽이 전하를 잃는다 (피페라진형).
  //     차수가 큰 쪽이 잃고(같으면 뒤쪽), 둘 다 코드가 0x79 가 된다.
  if (amines.size() > 1) {
    const auto D = topo_dist(m);
    for (size_t xi = 0; xi < amines.size(); xi++)
      for (size_t yi = xi + 1; yi < amines.size(); yi++) {
        const int i = amines[xi], j = amines[yi];
        const int d = D[i][j];
        if (!(d >= 2 && d <= 3)) continue;
        if (code[i] == 0x6f && code[j] == 0x6f && m.nbr(i).size() != 4 &&
            m.nbr(j).size() != 4) {
          if (m.nbr(j).size() < m.nbr(i).size()) ion_charge[i] = 0;
          else ion_charge[j] = 0;
          code[i] = code[j] = 0x79;
        }
      }
  }
  return ic;
}

int hb_code(const Mol& m, int a, const TypeCodes& tc, const IonCtx& ic) {
  const std::string& el = m.els()[a];
  const int fc = ic.ion_charge[a];
  const auto& nb = m.nbr(a);
  int ns = 0, nd = 0, nt = 0, bos = 0;
  for (int x : nb) {
    const int o = m.order(a, x);
    if (o == 1) ns++;
    if (o == 2) nd++;
    if (o == 3) nt++;
    bos += o;
  }
  const int nHi = m.nH(a);
  int code = 0;
  auto arom = [&](int v) { return m.arclass(v) >= 1 || m.auxclass(v) == 1; };

  // ---- 공여자 (+1)
  bool don = false;
  if (el == "O") {
    const bool A = (bos > 1) || (ns != bos) || (fc != 0);
    const bool B = ((nd != 1 || ns != 0) || (!(!nb.empty() && arom(nb[0]))) ||
                    (ic.aux_map[a] == 4 || fc != 0));
    don = !(A && B);
  } else if (el == "N") {
    if (bos < 3 && nHi > 0 && fc == 0) {
      don = true;
    } else if (nd == 1 && ns == 1 && fc == 0) {
      if (m.arclass(a) == 2 && ic.aux_map[a] == 6) {
        don = true;
      } else if (m.auxclass(a) == 0 && ic.aux_map[a] == 6) {
        for (int x : nb)
          if (m.order(a, x) == 2 && m.auxclass(x) == 1) don = true;
      }
    } else if (bos < 4 && fc == 1) {
      don = true;
    }
  } else if (el == "F") {
    don = nHi > 0;
  }
  if (don) code += 1;

  // ---- 수용자 (+2)
  bool acc = false;
  if (el == "O") {
    acc = (bos == ns) || (nd == 1);
  } else if (el == "N") {
    if ((nt == 1 && fc == 0) ||
        (nd == 1 && ((ns == 0 && fc >= -1 && fc <= 0) ||
                     (ns == 1 && fc == 0 && tc.type_code[a] != 1)))) {
      acc = true;
    } else if (bos == ns && fc == 0) {
      if (m.arclass(a) == 2 || m.auxclass(a) == 1) {
        acc = ic.aux_map[a] == 0;
      } else if (tc.type_code[a] == 0 && ic.aux_map[a] == 0 &&
                 !m.next_to_multi(a)) {
        acc = true;
      }
    }
  } else if (el == "S") {
    acc = (!nb.empty() && m.order(a, nb[0]) == 2 && m.els()[nb[0]] == "C" &&
           nb.size() == 1);
  }
  if (acc) code += 2;
  return code;
}

int hydrophobic_code(const Mol& m, int a, const TypeCodes& tc,
                     const IonCtx& ic) {
  (void)tc;
  const int Z = atomic_number(m.els()[a]);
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
  // 총 수소 수다. 명시적 수소를 빼지 않는다 — 2014 출력은 명시적 수소를
  // 따로 세지 않은 값이다.
  const int nHi = m.nH(a);
  auto si_tail = [&]() { return (nd > 0 || nt > 0) ? 2 : 1; };
  auto has_no = [&]() {
    for (int x : nb)
      if (m.els()[x] == "N" || m.els()[x] == "O") return true;
    return false;
  };

  if (Z == 2) return pc == 0 ? 1 : 3;
  if (is_metal(Z)) return 4;
  if (Z == 6) {
    if (pc != 0) return 4;
    const bool arom = m.arclass(a) >= 1 || m.auxclass(a) == 1;
    if (arom && deg == 3 && nHi == 0) return has_no() ? 3 : 2;
    if (nd == 1 && deg == 3 && nHi == 0) return has_no() ? 3 : 2;
    if ((nd != 2 && (nt != 1 || ns != 1)) || nHi != 0) return si_tail();
    return 3;
  }
  if (Z == 7) {
    if ((nd != 2 && (nt != 1 || ns != 1)) || pc != 1) return 4;
    return 3;
  }
  if (Z == 8) return 4;
  if (is_halo4(Z)) return (pc == 0 && deg == 1) ? 1 : 4;
  if (Z == 10 || Z == 36) return pc == 0 ? 1 : 3;
  if (Z == 14) return pc == 0 ? si_tail() : 4;
  if (Z == 15 || Z == 33) {
    if (nd < 1 && nt < 1) return pc == 0 ? 1 : 4;
    return pc == 0 ? 2 : 4;
  }
  if (Z == 16 || Z == 34) {
    if (nd == 1 && pc == 0) return 2;
    if (nd != 2 && (nt != 1 || ns != 1)) return pc == 0 ? 1 : 4;
    return pc != 0 ? 4 : 3;
  }
  if (Z == 18 || Z == 54 || Z == 86) return pc == 0 ? 1 : 3;
  return 3;
}

}  // namespace gsi
