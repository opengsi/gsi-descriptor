// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "benson.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <vector>

#include "benson_table.h"
#include "estate.h"
#include "salmon_stray_table.h"
#include "salmon_table.h"

namespace gsi {

namespace {

// Benson 코드 `benson_code` · Salmon 코드 `salmon_code` 사전 설정.
// 결합을 **파일 순서로** 한 번 훑으며 이중·삼중결합 패턴을 찍는다. 순서가
// 중요하다 — SO -> SO2 승격이 앞서 찍힌 `0x61` 을 보고 결정된다.
void presets(const Mol& m, std::map<int, int>* benson_code,
             std::map<int, int>* salmon_code) {
  for (int i : m.heavy()) { (*benson_code)[i] = 0; (*salmon_code)[i] = 0; }
  for (const auto& e : m.bonds()) {
    const int a = e.first, b = e.second;
    const int zi = znum(m.els()[a]), zj = znum(m.els()[b]);
    const int o = m.order(a, b);
    const int fi = m.fcs()[a], fj = m.fcs()[b];
    const int da = (int)m.nbr(a).size(), db = (int)m.nbr(b).size();
    if (zi == 6 && zj == 8 && o == 2) {                 // C=O
      (*salmon_code)[a] = (*benson_code)[a] = 0x11;
      continue;
    }
    if (zi == 8 && zj == 6 && o == 2) {
      (*salmon_code)[b] = (*benson_code)[b] = 0x11;
      continue;
    }
    if (zi == 6 && zj == 7 && o == 3) {                 // C#N
      if (!(fi == -1 && fj == 1)) (*salmon_code)[a] = (*benson_code)[a] = 0x13;
      continue;
    }
    if (zi == 7 && zj == 6 && o == 3) {
      if (!(fj == -1 && fi == 1)) (*salmon_code)[b] = (*benson_code)[b] = 0x13;
      continue;
    }
    if (zi == 6 && zj == 0x10 && db == 1 && o == 2) {   // C=S
      (*salmon_code)[a] = (*benson_code)[a] = 0x17;
      continue;
    }
    if (zi == 0x10 && zj == 6 && da == 1 && o == 2) {
      (*salmon_code)[b] = (*benson_code)[b] = 0x17;
      continue;
    }
    if (zi == 6 && zj == 7 && o == 2) {                 // C=N
      (*salmon_code)[b] = (*benson_code)[b] = 0x1f;
      (*salmon_code)[a] = 0xa7;             // CI 는 Salmon 코드에만 찍힌다
      continue;
    }
    if (zi == 7 && zj == 6 && o == 2) {
      (*salmon_code)[a] = (*benson_code)[a] = 0x1f;
      (*salmon_code)[b] = 0xa7;
      continue;
    }
    if (zi == 7 && zj == 7 && o == 2 && fi == 0 && fj == 0) {   // N=N
      (*salmon_code)[a] = (*benson_code)[a] = 0x25;
      (*salmon_code)[b] = (*benson_code)[b] = 0x25;
      continue;
    }
    if (zi == 8 && zj == 7 && o == 2 && fj == 0) {      // O=N
      (*salmon_code)[b] = (*benson_code)[b] = 0x29;
      continue;
    }
    if (zi == 7 && zj == 8 && o == 2 && fi == 0) {
      (*salmon_code)[a] = (*benson_code)[a] = 0x29;
      continue;
    }
    if (zi == 0xf && zj == 7 && o == 2) {               // P=N
      (*salmon_code)[a] = (*benson_code)[a] = 0x4f;
      (*salmon_code)[b] = (*benson_code)[b] = 0x2f;
      continue;
    }
    if (zi == 7 && zj == 0xf && o == 2) {
      (*salmon_code)[b] = (*benson_code)[b] = 0x4f;
      (*salmon_code)[a] = (*benson_code)[a] = 0x2f;
      continue;
    }
    if (zi == 0xf && zj == 8 && o == 2) {               // P=O
      (*salmon_code)[b] = (*benson_code)[b] = 0x53;
      continue;
    }
    if (zi == 8 && zj == 0xf && o == 2) {
      (*salmon_code)[a] = (*benson_code)[a] = 0x53;
      continue;
    }
    if (zi == 8 && zj == 0x10 && o == 2) {              // O=S
      if ((*benson_code)[b] == 0x61 || (*salmon_code)[b] == 0x61)
        (*salmon_code)[b] = (*benson_code)[b] = 0x65;
      else (*salmon_code)[b] = (*benson_code)[b] = 0x61;
      continue;
    }
    if (zi == 0x10 && zj == 8 && o == 2) {
      // 두 번째 절은 자기 것이 아니라 **상대(산소) 의 `salmon_code`** 를 본다.
      // 어색하지만 2014 출력에 맞춘 동작이다
      if ((*benson_code)[a] == 0x61 || (*salmon_code)[b] == 0x61)
        (*salmon_code)[a] = (*benson_code)[a] = 0x65;
      else (*salmon_code)[a] = (*benson_code)[a] = 0x61;
      continue;
    }
  }
}

// `nar` = 이 원자가 든 **등급 1(벤젠형) 고리** 의 수
std::map<int, int> nar_map(const Mol& m) {
  std::map<int, int> nar;
  for (int i : m.heavy()) nar[i] = 0;
  for (size_t ri = 0; ri < m.rings().size(); ri++)
    if (m.ringcls((int)ri) == 1)
      for (int v : m.rings()[ri]) nar[v]++;
  return nar;
}

int fixed_code(int z) {
  static const std::map<int, int> F = {
      {9, 0x3b},    {0xd, 0x7f}, {0x1e, 0x7f}, {0x11, 0x3d}, {0x16, 0x83},
      {0x17, 0x89}, {0x18, 0x71}, {0x20, 0x97}, {0x23, 0x43}, {0x30, 0x8b},
      {0x32, 0x6d}, {0x35, 0x47}, {0x50, 0x9d}, {0x52, 0xa3}};
  auto it = F.find(z);
  return it == F.end() ? -1 : it->second;
}

struct Degs { int ns = 0, nd = 0, nt = 0; };
Degs degs(const Mol& m, int i) {
  Degs d;
  for (int x : m.nbr(i)) {
    const int o = m.order(i, x);
    if (o == 1) d.ns++;
    else if (o == 2) d.nd++;
    else if (o == 3) d.nt++;
  }
  return d;
}

// ---- Benson 코드 채우기. 원자 번호 순서로 돈다 —
// 황 분기가 **이웃의 코드** 를 보므로 순서가 중요하다
void fill_codes_b(const Mol& m, const TypeCodes& tc,
                  std::map<int, int>& benson_code,
                  const std::map<int, int>& nar) {
  for (int i : m.heavy()) {
    const int z = znum(m.els()[i]);
    const std::vector<int>& nb = m.nbr(i);
    const Degs d = degs(m, i);
    if (z == 5) {                                       // 붕소
      int nO = 0;
      for (int x : nb)
        if (znum(m.els()[x]) == 8) nO++;
      benson_code[i] = (nb.size() == 4 && nO == 3) ? 0x6b : 0x67;
    } else if (z == 6) {
      if (benson_code[i] == 0) {
        if (nar.at(i) >= 2) benson_code[i] = 0xd;       // Cbf (융합 방향족)
        else if (nar.at(i) == 1) benson_code[i] = 0xb;  // Cb
        else if (d.nt >= 1) benson_code[i] = 7;         // Ct
        else if (d.nd == 2) benson_code[i] = 5;         // Ca (알렌)
        else benson_code[i] = d.nd == 1 ? 3 : 2;        // Cdd / C
      }
    } else if (z == 7) {
      if (benson_code[i] == 0) {
        const int b = tc.type_code[i];
        if (b == 6 || b == 8) benson_code[i] = 0x2b;       // NO2
        else if (b == 5 || b == 2) benson_code[i] = 0xb5;  // N3
        else benson_code[i] = 0x1d;                        // N
      }
      if (m.fcs()[i] == 0 && d.nd == 1 && d.ns > 0)
        for (int x : nb)
          if (tc.type_code[x] == 5) { benson_code[i] = 0xb5; break; }
    } else if (z == 8) {
      if (d.nd == 0 && tc.type_code[i] != 10) benson_code[i] = 0x35;  // O
    } else if (z == 0xf) {
      if (benson_code[i] == 0) benson_code[i] = 0x49;   // P
    } else if (z == 0x10) {
      if (!(nb.size() == 1 && benson_code[nb[0]] == 0x17) &&
          benson_code[i] == 0)
        benson_code[i] = 0x59;                          // S
    } else {
      const int f = fixed_code(z);
      if (f >= 0) benson_code[i] = f;
    }
  }
}

// ---- Salmon 코드 채우기. Benson 과 **질소만** 다르다
void fill_codes_s(const Mol& m, const TypeCodes& tc,
                  std::map<int, int>& salmon_code,
                  std::map<int, int>& salmon_aux,
                  const std::map<int, int>& nar) {
  for (int i : m.heavy()) {
    const int z = znum(m.els()[i]);
    const std::vector<int>& nb = m.nbr(i);
    const Degs d = degs(m, i);
    if (z == 5) {
      int nO = 0;
      for (int x : nb)
        if (znum(m.els()[x]) == 8) nO++;
      salmon_code[i] = (nb.size() == 4 && nO == 3) ? 0x6b : 0x67;
    } else if (z == 6) {
      if (salmon_code[i] == 0) {
        if (nar.at(i) >= 2) salmon_code[i] = 0xd;
        else if (nar.at(i) == 1) salmon_code[i] = 0xb;
        else if (d.nt >= 1) salmon_code[i] = 7;
        else if (d.nd == 2) salmon_code[i] = 5;
        else salmon_code[i] = d.nd == 1 ? 3 : 2;
      }
    } else if (z == 7) {
      if (salmon_code[i] == 0) {
        const int b = tc.type_code[i];
        if (b == 6 || b == 8) salmon_code[i] = 0x2b;
        else if (b == 5 || b == 2) salmon_code[i] = 0xb5;
        else salmon_code[i] = 0x1d;
      }
      const int fc = m.fcs()[i];
      // 보조 코드 `salmon_aux` 는 원자마다 0 에서 시작하고 두 분기가 **같은 칸** 에 쓴다
      if (fc == 1 && d.nd == 1 && d.ns > 0) {
        int n_om = 0, n_ar = 0, n_ox2 = 0;
        for (int x : nb) {
          if (znum(m.els()[x]) == 8) {
            if (m.fcs()[x] == -1 && m.nbr(x).size() == 1) n_om++;
            else if (m.fcs()[x] == 0 && m.nbr(x).size() == 2) n_ox2++;
          } else if (nar.at(x) == 1) {
            n_ar++;
          }
        }
        if (!nb.empty()) {
          if (n_om == 1 && n_ox2 == 1) salmon_aux[i] = 0xb3;  // 나이트레이트 에스터
          else if (n_ar > 1) salmon_aux[i] = 0xad;
        }
      } else if (fc == 0 && d.nd == 1 && d.ns > 0 && !nb.empty()) {
        for (int x : nb)
          if (tc.type_code[x] == 5) { salmon_code[i] = 0xb5; break; }
      }
    } else if (z == 8) {
      if (d.nd == 0 && tc.type_code[i] != 10) salmon_code[i] = 0x35;
    } else if (z == 0xf) {
      if (salmon_code[i] == 0) salmon_code[i] = 0x49;
    } else if (z == 0x10) {
      if (!(nb.size() == 1 && salmon_code[nb[0]] == 0x17) &&
          salmon_code[i] == 0)
        salmon_code[i] = 0x59;
    } else {
      const int f = fixed_code(z);
      if (f >= 0) salmon_code[i] = f;
    }
  }
}

// Benson 이웃 코드들의 곱. 방향족 Cb 의 **등급 1 결합**
// 은 빼고 단일결합만 센다. 단 융합 Cbf 는 등급 1 결합도 넣는다.
int product_b(const Mol& m, int i, const std::map<int, int>& benson_code) {
  int p = 1;
  for (int x : m.nbr(i)) {
    const int cls = m.bondcls(i, x);
    if (benson_code.at(i) == 0xb && cls == 1) continue;
    if (m.order(i, x) == 1 || (benson_code.at(i) == 0xd && cls == 1))
      p *= benson_code.at(x);
  }
  return p;
}

// Salmon 이웃 코드들의 곱. Benson 과 달리 **CI(0xa7)=NI(0x1f) 쌍을 빼는
// 절** 이 둘 더 있다. 그 두 절은 `ci == 0xd` 와 AND 로 묶여 있어 실제로는
// 동작에 영향이 없지만 괄호 묶음째 그대로 둔다.
int product_s(const Mol& m, int i, const std::map<int, int>& salmon_code) {
  int p = 1;
  const int ci = salmon_code.at(i);
  for (int x : m.nbr(i)) {
    const int cls = m.bondcls(i, x);
    const int o = m.order(i, x);
    const int cx = salmon_code.at(x);
    if (ci == 0xb && cls == 1) continue;
    const bool take =
        (o == 1 ||
         ((((ci != 0xa7 || o != 2) || cx != 0x1f) &&
           ((ci != 0x1f || o != 2) || cx != 0xa7)) &&
          (ci == 0xd && cls == 1)));
    if (take) p *= cx;
  }
  return p;
}

struct RC {
  int n = 0, n_C = 0, n_CO = 0, n_N = 0, n_O = 0, n_S = 0, n_SO2 = 0;
  int n_arCC = 0, n_sing = 0, n_sing2d = 0, n_dblCC = 0, n_other = 0;
};

// 고리 하나의 계수 — Benson 은 `with_s` = true, Salmon 은 false
// (Salmon 고리 보정에는 황 계수가 없다)
RC ring_counts(const Mol& m, const std::vector<int>& cyc,
               const std::map<int, int>& code, bool with_s) {
  RC r;
  r.n = (int)cyc.size();
  for (int v : cyc) {
    const int z = znum(m.els()[v]);
    if (z == 6) {
      if (code.at(v) == 0x11) r.n_CO++;
      else r.n_C++;
    } else if (z == 7) {
      r.n_N++;
    } else if (z == 8) {
      r.n_O++;
    } else if (z == 0x10 && with_s) {
      if (code.at(v) == 0x59) r.n_S++;
      else if (code.at(v) == 0x65) r.n_SO2++;
    }
  }
  for (int t = 0; t < r.n; t++) {
    const int a = cyc[t], b = cyc[(t + 1) % r.n];
    const int cls = m.bondcls(a, b);
    const int za = znum(m.els()[a]), zb = znum(m.els()[b]);
    const int o = m.order(a, b);
    if (cls == 1 && za == 6 && zb == 6) {
      r.n_arCC++;
    } else if (o == 1) {
      r.n_sing++;
      int nda = 0, ndb = 0;
      for (int x : m.nbr(a))
        if (m.order(a, x) == 2) nda++;
      for (int x : m.nbr(b))
        if (m.order(b, x) == 2) ndb++;
      if (nda > 0 && ndb > 0) r.n_sing2d++;
    } else if (o == 2 && za == 6 && zb == 6) {
      r.n_dblCC++;
    } else {
      r.n_other++;
    }
  }
  return r;
}

}  // namespace

HofResult benson_hof(const Mol& m, const TypeCodes& tc) {
  HofResult r;
  std::map<int, int> salmon_code;
  presets(m, &r.code, &salmon_code);
  const auto nar = nar_map(m);
  fill_codes_b(m, tc, r.code, nar);
  for (int i : m.heavy()) {
    const double d = benson_table::atom_delta(
        znum(m.els()[i]), r.code[i], product_b(m, i, r.code), tc.type_code[i]);
    if (std::isnan(d))
      r.miss.push_back(i);             // NAN = 표에 없는 원자
    else
      r.hof += d;
  }
  for (const auto& cyc : m.rings()) {
    const RC c = ring_counts(m, cyc, r.code, true);
    r.hof += benson_table::ring_delta(c.n, c.n_C, c.n_CO, c.n_N, c.n_O, c.n_S,
                                      c.n_SO2, c.n_arCC, c.n_sing, c.n_sing2d,
                                      c.n_dblCC, c.n_other);
  }
  return r;
}

namespace {
// Salmon 쪽 코드·salmon_aux 를 세워 준다 (`salmon_hof` 와 `salmon_stray` 공용)
void salmon_setup(const Mol& m, const TypeCodes& tc,
                  std::map<int, int>* salmon_code,
                  std::map<int, int>* salmon_aux) {
  std::map<int, int> benson_code;
  presets(m, &benson_code, salmon_code);
  for (int i : m.heavy()) (*salmon_aux)[i] = 0;
  fill_codes_s(m, tc, *salmon_code, *salmon_aux, nar_map(m));
}
}  // namespace

HofResult salmon_hof(const Mol& m, const TypeCodes& tc) {
  HofResult r;
  std::map<int, int> salmon_aux;
  salmon_setup(m, tc, &r.code, &salmon_aux);
  for (int i : m.heavy()) {
    const double d = salmon_table::atom_delta(
        znum(m.els()[i]), r.code[i], product_s(m, i, r.code), tc.type_code[i],
        salmon_aux[i]);
    if (std::isnan(d))
      r.miss.push_back(i);
    else
      r.hof += d;
  }
  for (const auto& cyc : m.rings()) {
    const RC c = ring_counts(m, cyc, r.code, false);
    r.hof += salmon_table::ring_delta(c.n, c.n_C, c.n_CO, c.n_N, c.n_O,
                                      c.n_arCC, c.n_sing, c.n_sing2d,
                                      c.n_dblCC, c.n_other);
  }
  return r;
}

double salmon_stray(const Mol& m, const TypeCodes& tc) {
  std::map<int, int> salmon_code, salmon_aux;
  salmon_setup(m, tc, &salmon_code, &salmon_aux);
  double tot = 0.0;
  for (int i : m.heavy()) {
    const double d = salmon_stray_table::atom_delta(
        znum(m.els()[i]), salmon_code[i], product_s(m, i, salmon_code),
        tc.type_code[i], salmon_aux[i]);
    if (!std::isnan(d)) tot += d;
  }
  for (const auto& cyc : m.rings()) {
    const RC c = ring_counts(m, cyc, salmon_code, false);
    tot += salmon_stray_table::ring_delta(c.n, c.n_C, c.n_CO, c.n_N, c.n_O,
                                          c.n_arCC, c.n_sing, c.n_sing2d,
                                          c.n_dblCC, c.n_other);
  }
  return tot;
}

std::vector<std::string> group_strings(const Mol& m,
                                       const std::vector<int>& miss,
                                       const std::map<int, int>& code) {
  // 그룹 이름표. 표에 없는 코드는 직전 이름을 그대로 쓴다 (`benson.h` 참고)
  static const std::map<int, const char*> NAME = {
      {1, "H"}, {2, "C"}, {3, "Cdd"}, {5, "Ca"},
      {7, "Ct"}, {11, "Cb"}, {13, "Cbf"}, {17, "CO"},
      {19, "CN"}, {23, "CS"}, {29, "N"}, {31, "NI"},
      {37, "NA"}, {41, "NO"}, {43, "NO2"}, {47, "NP"},
      {53, "O"}, {59, "F"}, {61, "Cl"}, {67, "Br"},
      {71, "I"}, {73, "P"}, {79, "PN"}, {83, "PO"},
      {89, "S"}, {97, "SO"}, {101, "SO2"}, {103, "B"},
      {107, "BO3"}, {109, "Sn"}, {113, "Cr"}, {127, "Zn"},
      {131, "Ti"}, {137, "V"}, {139, "Cd"}, {149, "Al"},
      {151, "Ge"}, {157, "Hg"}, {163, "Pb"}, {167, "CI"},
      {181, "N3"}};
  std::string buf;                      // 직전 이름. 분자마다 하나
  auto nm = [&](int c) {
    auto it = NAME.find(c);
    if (it != NAME.end()) buf = it->second;
    return buf;
  };
  std::vector<std::string> out;
  for (int i : miss) {
    const int ci = code.count(i) ? code.at(i) : 0;
    std::string s = nm(ci) + "-";
    std::vector<int> nb = m.nbr(i);
    std::sort(nb.begin(), nb.end());
    for (int x : nb) {
      const int cls = m.bondcls(i, x);
      if (ci == 0xb && cls == 1) continue;
      if (m.order(i, x) == 1 || (ci == 0xd && cls == 1)) {
        const int cx = code.count(x) ? code.at(x) : 0;
        s += "(" + nm(cx) + ")";
      }
    }
    if (m.nH(i) > 0) s += "(H)" + std::to_string(m.nH(i));
    out.push_back(s);
  }
  return out;
}

Desc benson_descriptors(const Mol& m, const TypeCodes& tc) {
  Desc o;
  o.push_back({"HOF_Benson", benson_hof(m, tc).hof});
  return o;
}

Desc salmon_descriptors(const Mol& m, const TypeCodes& tc) {
  Desc o;
  o.push_back({"HOF_Salmon", salmon_hof(m, tc).hof});
  return o;
}

}  // namespace gsi
