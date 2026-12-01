// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "ammon.h"

#include "geom3d.h"   // div0 — 0 나눗셈 (2014 출력의 `-1.#IND00` 을 재현한다)

#include <algorithm>
#include <map>
#include <vector>

#include "ammon_table.h"
#include "estate.h"

namespace gsi {

namespace {

// 원자별 보조 값. `type_code` 는 `TypeCodes::type_code`, `aux_map` 은
// `aux_code_map`, `ion_mark` 는 `ion_mark_init` 의 값이다. `oxo_code` 는
// 여기서 따로 센다.
struct AC {
  int z = 0, fc = 0, deg = 0, nH = 0;
  int ns = 0, nd = 0, nt = 0, bosum = 0, arom = 0, nring = 0;
  int type_code = 0, ion_mark = 0, oxo_code = 0, aux_map = 0;
  bool ring = false;
  std::vector<int> nb, bo, rings;
};

std::map<int, AC> make_ctx(const Mol& m, const TypeCodes& tc) {
  const auto aux_map = aux_code_map(m, tc);
  const auto ion_mark = ion_mark_init(m);
  // `oxo_code` 는 여기서 직접 센다. **말단 =O 를 가진 탄소는 5**, 황은 =O
  // 개수에 따라 1개면 3 · 2개면 4 다 (`TypeCodes::sulfonyl_o` 는 설핀 · 설폰을
  // 1·2 로 저장해 값이 다르다).
  std::map<int, int> oxo_code;
  for (int x : m.heavy()) {
    const int zx = znum(m.els()[x]);
    if (zx == 6) {
      for (int y : m.nbr(x))
        if (m.order(x, y) == 2 && znum(m.els()[y]) == 8 &&
            m.nbr(y).size() == 1) { oxo_code[x] = 5; break; }
    } else if (zx == 16) {
      int nO = 0;
      for (int y : m.nbr(x))
        if (m.order(x, y) == 2 && znum(m.els()[y]) == 8) nO++;
      if (nO == 1) oxo_code[x] = 3;
      else if (nO == 2) oxo_code[x] = 4;
    }
  }
  // 원자의 첫 고리 `rings[0]` 으로 그룹이 갈리므로 고리 **순서** 가 2014 출력과
  // 같아야 한다. `m.rings()` 의 SSSR 순서 그대로면 rec147 과 rec150 이 서로
  // 반대로 틀린다. 두 레코드를 동시에 맞추는 것은 **고리 원자 번호 튜플의
  // 사전순** 이다.
  std::vector<std::vector<int>> key;
  for (const auto& r : m.rings()) {
    std::vector<int> s = r;
    std::sort(s.begin(), s.end());
    key.push_back(s);
  }
  std::map<int, AC> X;
  for (int a : m.heavy()) {
    AC c;
    c.z = znum(m.els()[a]);
    c.fc = m.fcs()[a];
    c.nb = m.nbr(a);
    c.deg = (int)c.nb.size();
    c.nH = m.nH(a);
    c.arom = m.arclass(a);
    c.type_code = tc.type_code[a];
    c.ion_mark = ion_mark[a];
    c.aux_map = aux_map[a];
    c.oxo_code = oxo_code.count(a) ? oxo_code[a] : 0;
    for (int x : c.nb) {
      const int o = m.order(a, x);
      c.bo.push_back(o);
      if (o == 1) c.ns++;
      else if (o == 2) c.nd++;
      else if (o == 3) c.nt++;
      c.bosum += o;
    }
    for (size_t ri = 0; ri < m.rings().size(); ri++) {
      const auto& r = m.rings()[ri];
      if (std::find(r.begin(), r.end(), a) != r.end()) c.rings.push_back((int)ri);
    }
    std::stable_sort(c.rings.begin(), c.rings.end(),
                     [&](int p, int q) { return key[p] < key[q]; });
    c.nring = (int)c.rings.size();
    c.ring = c.nring > 0;
    X[a] = c;
  }
  return X;
}

int ringsz_slot(int sz) {       // 고리 크기 -> sp3 CH2 슬롯
  switch (sz) {
    case 3: return 0x1a;
    case 4: return 0x1b;
    case 5: return 0x1c;
    case 6: return 0x1d;
    case 7: return 0x1e;
    case 8: return 0x1f;
    default: return 0x20;
  }
}

// ---- Ammon2000 의 96 종 히스토그램
std::vector<long long> groups00(const Mol& m, const TypeCodes& tc) {
  const auto X = make_ctx(m, tc);
  std::vector<long long> G(97, 0);
  std::vector<int> rsz;
  for (const auto& r : m.rings()) rsz.push_back((int)r.size());

  for (int i : m.heavy()) {
    const AC& a = X.at(i);
    const int z = a.z, fc = a.fc, deg = a.deg, nH = a.nH;
    std::vector<const AC*> N;
    for (int x : a.nb) N.push_back(&X.at(x));

    // ---- 탄소
    if (z == 6) {
      if (a.nt == 1) {
        const bool c1 = deg > 0 && a.bo[0] == 3 && N[0]->z == 7 &&
                        N[0]->deg == 1;
        const bool c2 = deg > 1 && a.bo[1] == 3 && N[1]->z == 7 &&
                        N[1]->deg == 1;
        if (!c1 && !c2) G[a.ring ? 9 : 8]++;
        G[1] += nH;
        continue;
      }
      if (a.nd == 2) {
        // 이웃 0 이 S 면 아무것도 세지 않는다 (C=S=? 는 그룹이 없다)
        if (deg > 0 && N[0]->z != 16)
          if (!(deg > 1 && N[1]->z == 16)) G[0xb]++;
        continue;
      }
      if (a.nd == 1) {
        if (!a.ring) {
          int v = 0, w = 0;
          for (size_t k = 0; k < N.size(); k++) {
            const AC* x = N[k];
            if (x->z == 7 && a.bo[k] == 2) v = x->type_code == 0x22 ? 2 : 1;
            else if (x->z == 16 && a.bo[k] == 2) v = 3;
            else if (x->z == 8 && a.bo[k] == 2) v = 4;
            else if (x->z == 6 && a.bo[k] == 2) v = x->nd == 2 ? 6 : 5;
            else if (a.bo[k] == 2) v = 7;
            else if (a.bo[k] == 1) {
              if (x->z == 8 && x->type_code == 0xc) w = 1;
              else if (x->z == 7 && x->type_code == 7) w = 2;
            }
          }
          if (v == 1 || v == 5) G[0xc]++;
          else if (v == 2 || v == 3) { /* 그룹 없음 */ }
          else if (v == 4) G[w == 1 ? 0x4e : (w == 2 ? 0x51 : 0x4f)]++;
          else if (v == 6) G[10]++;
          else G[0]++;
          G[2] += nH;
          continue;
        }
        if (a.arom > 0) {
          if (deg == 2) {
            G[0x10]++;
          } else {
            int cnt = 0;
            for (int x : a.nb)
              if (m.bondcls(i, x) > 0) cnt++;
            G[cnt == 3 ? 0x12 : 0x11]++;
          }
          G[3] += nH;
          continue;
        }
        int v = 0, w = 0;
        for (size_t k = 0; k < N.size(); k++) {
          const AC* x = N[k];
          if (x->z == 6 && a.bo[k] == 2) v = 1;
          else if (x->z == 7 && a.bo[k] == 2) v = x->type_code == 0x22 ? 6 : 2;
          else if (x->z == 8 && a.bo[k] == 2) v = 3;
          else if (x->z == 16 && a.bo[k] == 2 && x->deg == 1) v = 4;
          else if (a.bo[k] == 2) v = 5;
          else if (x->z == 7 && a.bo[k] == 1) w++;
        }
        if (v == 1 || v == 2) G[deg == 2 ? 0xe : 0xf]++;
        else if (v == 3) G[w == 1 ? 0x51 : 0x50]++;
        else if (v != 4 && v != 6) G[deg == 2 ? 0xd : 0xf]++;
        G[2] += nH;
        continue;
      }
      // nd == 0 (sp3)
      if (!a.ring) {
        if (deg == 1) {
          const int zx = N[0]->z;
          if (zx == 6) G[0x16]++;            // CH3-C (수소 포함 질량)
          else if (zx == 7) G[0x17]++;
          else if (zx == 8) G[0x18]++;
          else if (zx == 16) G[0x19]++;
          else G[0]++;
        } else if (deg == 2) {
          G[0x15]++;                         // CH2
        } else if (deg == 3) {
          G[0x14]++;                         // CH
        } else {
          G[0x13]++;
          G[4] += nH;
        }
        continue;
      }
      if (deg == 2) {
        G[ringsz_slot(a.rings.empty() ? 0 : rsz[a.rings[0]])]++;
        G[4] += nH;
      } else if (deg == 3) {
        if (a.nring != 3) {
          G[0x21]++;
          G[4] += nH;
        } else {
          int c4 = 0;
          for (int t = 0; t < 3 && t < (int)a.rings.size(); t++)
            if (rsz[a.rings[t]] == 4) c4++;
          if (c4 != 3) {
            G[0x21]++;
            G[4] += nH;
          } else {
            G[0x23]++;
            G[5] += nH;
          }
        }
      } else if (deg == 4) {
        if (a.nring != 3) {
          G[0x22]++;
        } else {
          int c4 = 0;
          for (int t = 0; t < 3 && t < (int)a.rings.size(); t++)
            if (rsz[a.rings[t]] == 4) c4++;
          G[c4 == 3 ? 0x23 : 0x22]++;
        }
      } else {
        G[0]++;
        G[4] += nH;
      }
      continue;
    }

    // ---- 질소
    if (z == 7) {
      const int ar = a.arom;
      if (ar != 0) {
        if (ar == 3) { G[a.type_code == 9 ? 0x5c : 0x2f]++; continue; }
        if (ar != 2) { G[0]++; continue; }
        bool done = false;
        if (!a.rings.empty() && rsz[a.rings[0]] > 0) {
          int cntN = 0;
          for (int x : m.rings()[a.rings[0]])
            if (X.at(x).z == 7) cntN++;
          if (cntN > 1) {
            G[a.type_code == 9 ? 0x5c : 0x2f]++;
            done = true;
          }
        }
        if (!done) {
          if (a.type_code == 9) G[0x5c]++;
          else if (a.nring == 1) G[0x2d]++;
          else G[0x2e]++;
        }
        G[6] += nH;
        continue;
      }
      if (a.nt == 1) {
        if (a.type_code != 4) G[0]++;
        else G[0x5a]++;
        continue;
      }
      if (a.nd == 0) {
        if (a.oxo_code != 2) {
          if (a.type_code == 7) {            // 아마이드 N
            G[0x2c]++;
            G[7] += nH;
            continue;
          }
          if (deg == 3) {
            int v = 0, w = 0, u = 0;
            for (int t = 0; t < 3 && t < (int)N.size(); t++) {
              const AC* x = N[t];
              if (x->z == 6 && x->nd > 0) v++;
              else if (x->z == 8 && x->fc == -1) w++;
              else if (x->type_code != 0x19 && x->z == 9) u++;
            }
            if (a.nring == 0) {
              if (w < 1 || fc != 1) {
                if (v < 1) G[u == 2 ? 0x28 : 0x24]++;
                else G[u == 2 ? 0x29 : 0x25]++;
              } else {
                G[0x5e]++;
              }
            } else if (a.nring == 1) {
              G[0x26]++;
            } else {
              G[0x27]++;
            }
          } else if (deg < 1) {
            G[0x28]++;
          } else {
            int v = 0, w = 0, u = 0;
            for (const AC* x : N) {
              if (x->fc == -1 && x->z == 8) v++;
              else if (x->fc == 1 && x->z == 7) w++;
              else if (x->z == 6 && x->nd > 0) u++;
            }
            if (v >= 1 && fc == 1) G[0x5d]++;
            else if (w >= 1 && fc == -1) { /* 그룹 없음 */ }
            else if (u >= 1) G[0x29]++;
            else G[0x28]++;
          }
          G[6] += nH;
          continue;
        }
        // oxo_code == 2 : 설폰아마이드 N
        if (deg < 1) { G[0]++; continue; }
        int cnt = 0, cnt2 = 0;
        for (size_t k = 0; k < N.size(); k++)
          if (N[k]->z == 16 && a.bo[k] == 1 && N[k]->oxo_code == 4) {
            cnt++;
            if (N[k]->ion_mark == 8) cnt2++;
          }
        if (cnt == 1) {
          G[7] += nH;
          if (cnt2 == 1) G[0x2c]++;
        } else if (cnt == 2) {
          G[7] += nH;
          G[0x59]--;
          G[0x57]++;
        } else if (cnt == 3) {
          G[7] += nH;
          G[0x59] -= 2;
          G[0x57] += 2;
        } else {
          G[0]++;
        }
        continue;
      }
      if (a.nd == 1) {
        if (fc == 1) {
          if (a.type_code == 6 || a.type_code == 8) {
            const AC* last = nullptr;
            int cnt4 = 0;
            for (const AC* x : N)
              if (x->type_code != 10) {
                last = x;
                if (x->ring) {
                  cnt4++;
                  for (int ri : x->rings)
                    if (rsz[ri] == 4) cnt4++;
                }
              }
            if (last) {
              if (last->z == 6) {
                if (cnt4 == 4) G[0x48]++;
                else if (last->nd < 1) G[0x46]++;
                else G[0x47]++;
              } else if (last->z == 7) {
                G[cnt4 > 0 ? 0x4a : 0x49]++;
              } else if (last->z == 8) {
                G[0x4b]++;
              }
            }
            continue;
          }
          if (deg < 1) {
            G[0]++;
          } else {
            int v = 0, w = 0, u = 0, t = 0, s = 0;
            for (size_t k = 0; k < N.size(); k++) {
              const AC* x = N[k];
              if (x->z == 8 && a.bo[k] == 1 && x->fc == -1) v++;
              else if (x->z == 7) {
                if (a.bo[k] == 2) w++;
                else if (x->fc == -1) u++;
              } else if (x->z == 6) {
                if (a.bo[k] == 2) t++;
                else s++;
              }
            }
            bool hit = false;
            if (v == 1) {
              if (t == 1 && s == 1) { G[0x5c]++; hit = true; }
              else if (w == 1) { G[0x5b]++; hit = true; }
            } else if (w == 1 && u == 1 && s == 1) {
              G[0x5f]++;
              hit = true;
            }
            if (!hit) {
              if (t != 1 || s < 1) G[0]++;
              else if (a.nring < 1) G[0x2a]++;
              else G[0x2b]++;
            }
          }
          G[6] += nH;
          continue;
        }
        if (fc != 0) {
          if (fc != -1) G[0]++;
          G[6] += nH;
          continue;
        }
        int v = 0, w = 0, u = 0, t = 0;
        for (size_t k = 0; k < N.size(); k++) {
          const AC* x = N[k];
          if (x->z == 6 && a.bo[k] == 2) v++;
          else if (x->z == 7 && a.bo[k] == 2) {
            w++;
            if (x->type_code == 5) u++;
          } else if (x->z == 8 && a.bo[k] == 2) {
            t++;
          }
        }
        if (t == 1) G[0x4c]++;
        else if (v == 1) G[a.ring ? 0x2b : 0x2a]++;
        else if (u != 1) {
          if (w != 1) G[0]++;
          else G[0x31]++;
        }
        G[6] += nH;
        continue;
      }
      if (a.nd == 2) {
        if (deg < 1) { G[0]++; continue; }
        int v = 0, w = 0, u = 0;
        for (const AC* x : N) {
          if (x->z == 6) v++;
          else if (x->z == 7) { if (x->fc == -1) w++; else u++; }
        }
        if (v == 1) {
          if (w != 1) G[0]++;
          else G[0x4d]++;
        } else {
          if (w != 1 || u != 1) G[0]++;
          else G[0x60]++;
        }
        continue;
      }
      G[0]++;
      continue;
    }

    // ---- 산소
    if (z == 8) {
      if (deg == 1) {
        if (fc == -1) {
          if (!(N[0]->z == 7 && N[0]->fc == 1))
            if (a.type_code != 0xc) G[0]++;
          continue;
        }
        if (a.nd == 1) {
          const int zx = N[0]->z;
          if (zx == 6) {
            if (N[0]->nd == 2) G[0x39]++;
          } else if (zx != 7 && zx != 16) {
            G[0]++;
          }
          continue;
        }
        if (a.type_code != 0xc) {
          if (N[0]->z == 6 && N[0]->nd == 1) G[0x54]++;   // COOH 의 OH
          else G[0x53]++;                                 // 알코올 OH
        }
        continue;
      }
      if (deg == 2) {
        int v = 0, w = 0, u = 0, t = 0, s = 0;
        for (int k = 0; k < 2 && k < (int)N.size(); k++) {
          const AC* x = N[k];
          if (x->z == 16 && a.bo[k] == 1 && x->oxo_code == 4) v++;
          else if (x->z == 6 && a.bo[k] == 1) {
            w++;
            if (x->oxo_code == 5) u++;
          } else if (x->z == 7 && a.bo[k] == 1) {
            t++;
          } else if (x->z == 8 && a.bo[k] == 1) {
            s++;
          }
        }
        if (v < 1) {
          if (u > 0) {
            G[a.ring ? 0x35 : 0x34]++;
          } else if (s < 1) {
            if (t + w == 2) {
              if (a.arom < 1) {
                if (!a.ring) G[0x32]++;
                else if (!a.rings.empty() && rsz[a.rings[0]] == 3) G[0x36]++;
                else G[0x33]++;
              } else {
                G[0x37]++;
              }
            } else {
              G[0]++;
            }
          } else {
            G[0x38]++;
          }
        }
      }
      continue;
    }

    // ---- 불소
    if (z == 9) {
      if (deg != 1) { G[0]++; continue; }
      const int zx = N[0]->z;
      if (zx == 6) G[N[0]->nd < 1 ? 0x40 : 0x3f]++;
      else if (zx == 7) G[0x41]++;
      else G[0]++;
      continue;
    }

    // ---- 인
    if (z == 15) {
      if (a.nd == 0) G[0x3a]++;
      else G[0]++;
      G[0] += nH;                      // P 의 수소는 그룹이 없다
      continue;
    }

    // ---- 황
    if (z == 16) {
      if (a.nd == 0) {
        if (deg == 1) {
          G[0x55]++;                   // SH
        } else if (a.arom < 1) {
          if (deg < 1) {
            G[0]++;
          } else {
            int cS = 0, cC = 0;
            for (const AC* x : N) {
              if (x->z == 16) cS++;
              if (x->z == 6) cC++;
            }
            if (cS == 2) G[0x3e]++;
            else if (cS == 1 && cC == 1) G[0x3d]++;
            else if (cC == 2) G[0x3c]++;
            else G[0]++;
          }
        } else {
          G[0x3b]++;
        }
        continue;
      }
      if (a.nd == 1) {
        bool hit = false;
        if (deg >= 1) {
          int cO = 0, cC = 0;
          for (size_t k = 0; k < N.size(); k++) {
            if (N[k]->z == 8 && a.bo[k] == 2) cO++;
            if (N[k]->z == 6 && a.bo[k] == 2) cC++;
          }
          if (cO > 0) { G[0x56]++; hit = true; }
          else if (cC > 0) { G[0x52]++; hit = true; }
        }
        if (!hit) G[0]++;
        continue;
      }
      if (a.nd == 2) {
        if (deg < 1) { G[0]++; continue; }
        int v = 0, w = 0, u = 0;
        for (size_t k = 0; k < N.size(); k++) {
          const AC* x = N[k];
          if (x->z == 8 && a.bo[k] == 2) v++;
          else if (x->z == 8 && a.bo[k] == 1 && x->deg == 2) w++;
          else if (x->z == 7 && a.bo[k] == 1 && x->bosum == x->ns) u++;
        }
        if (v == 2) {
          if (w == 1) G[0x58]++;
          else if (w == 2) G[0]++;
          else if (u == 1) G[0x59]++;
          else if (u == 2) { G[0x59]++; G[0x2c]++; }
          else G[0x57]++;
        } else {
          G[0]++;
        }
        continue;
      }
      G[0]++;
      continue;
    }

    // ---- 염소 · 브로민
    if (z == 17) {
      if (deg != 1 || N[0]->z != 6) G[0]++;
      else G[N[0]->nd < 1 ? 0x45 : 0x44]++;
      continue;
    }
    if (z == 35) {
      if (deg != 1 || N[0]->z != 6) G[0]++;
      else G[N[0]->nd < 1 ? 0x42 : 0x43]++;
      continue;
    }
    G[0]++;                            // 나머지 원소는 전부 배정 실패
  }
  return G;
}

// ---- Ammon2008 의 110 종 히스토그램.
// 2000 과 같은 결정트리의 세분화판이다. 다른 점
//   * **슬롯 k 가 표 색인 k** 다
//   * 수소 슬롯이 1~6 여섯 개. 사슬 G[1] · 방향족 G[2] · sp3 G[3] ·
//     큐베인 G[4] · 질소 G[5]·G[6] · 고립 N G[0x68]
//   * 말단 알카인은 `HC#C` 하나로 묶어 G[9] 에 **수소 수** 를 더한다
//   * 아이오딘과 할로젠 음이온 · 황 3배위 · 알콕사이드 · 고립 질소 추가
std::vector<long long> groups08(const Mol& m, const TypeCodes& tc) {
  const auto X = make_ctx(m, tc);
  std::vector<long long> G(110, 0);
  std::vector<int> rsz;
  for (const auto& r : m.rings()) rsz.push_back((int)r.size());

  for (int i : m.heavy()) {
    const AC& a = X.at(i);
    const int z = a.z, fc = a.fc, deg = a.deg, nH = a.nH;
    std::vector<const AC*> N;
    for (int x : a.nb) N.push_back(&X.at(x));

    // ---- 탄소
    if (z == 6) {
      if (a.nt == 1) {
        const bool c1 = deg > 0 && a.bo[0] == 3 && N[0]->z == 7 &&
                        N[0]->deg == 1;
        const bool c2 = deg > 1 && a.bo[1] == 3 && N[1]->z == 7 &&
                        N[1]->deg == 1;
        if (c1 || c2) continue;
        if (!a.ring) {
          if (deg == 1 && N[0]->z == 6) {
            G[9] += nH;                // HC#C 묶음 (질량에 H 포함)
          } else {
            const bool skip =
                deg == 2 &&
                ((N[0]->z == 6 && a.bo[0] == 3 && N[0]->deg == 1) ||
                 (N[1]->z == 6 && a.bo[1] == 3 && N[1]->deg == 1));
            if (!skip) G[7]++;
          }
        } else {
          G[8]++;
        }
        continue;
      }
      if (a.nd == 2) {
        if (deg > 0 && N[0]->z != 16)
          if (!(deg > 1 && N[1]->z == 16)) G[0xb]++;
        continue;
      }
      if (a.nd == 1) {
        if (!a.ring) {
          int v = 0, w = 0, u = 0;
          for (size_t k = 0; k < N.size(); k++) {
            const AC* x = N[k];
            if (x->z == 7 && a.bo[k] == 2) v = x->type_code == 0x22 ? 2 : 1;
            else if (x->z == 16 && a.bo[k] == 2) v = 3;
            else if (x->z == 8 && a.bo[k] == 2) v = 4;
            else if (x->z == 6 && a.bo[k] == 2) v = x->nd == 2 ? 6 : 5;
            else if (a.bo[k] == 2) v = 7;
            else if (a.bo[k] == 1) {
              if (x->z == 7 && x->type_code == 7) {
                if (x->aux_map == 10 && x->deg == 2) w++;
                else u = 1;
              } else if (x->z == 8 && x->type_code == 0xc) {
                u = 3 + (x->fc == -1 ? 1 : 0);
              }
            }
          }
          if (v == 1 || v == 5) {
            G[0xc]++;
          } else if (v == 2 || v == 3) {
            /* 그룹 없음 */
          } else if (v == 4) {
            if (w == 1) { /* 그룹 없음 */ }
            else if (w == 2) { G[0x54]--; G[0x53]++; G[0x2c]++; G[6]++; }
            else if (u == 1) G[0x53]++;
            else if (u == 3) G[0x50]++;
            else if (u == 4) G[0x6a]++;
            else G[0x51]++;
          } else if (v == 6) {
            G[10]++;
          } else {
            G[0]++;
          }
          G[1] += nH;
          continue;
        }
        if (a.arom > 0) {
          if (deg == 2) {
            G[0x10]++;
          } else {
            int cnt = 0;
            for (int x : a.nb)
              if (m.bondcls(i, x) > 0) cnt++;
            G[cnt == 3 ? 0x12 : 0x11]++;
          }
          G[2] += nH;
          continue;
        }
        int v = 0, w = 0, u = 0, t = 0;
        for (size_t k = 0; k < N.size(); k++) {
          const AC* x = N[k];
          if (x->z == 6 && a.bo[k] == 2) {
            v = 1;
          } else if (x->z == 7 && a.bo[k] == 2) {
            v = x->type_code == 0x22 ? 6 : 2;
            if (x->oxo_code == 2) t = 1;
          } else if (x->z == 8 && a.bo[k] == 2) {
            v = 3;
          } else if (x->z == 16 && a.bo[k] == 2 && x->deg == 1) {
            v = 4;
          } else if (a.bo[k] == 2) {
            v = 5;
          } else if (x->z == 7 && a.bo[k] == 1) {
            u++;
            if (x->aux_map == 10 && x->deg == 2) w++;
          }
        }
        if (v == 1) {
          G[deg == 2 ? 0xe : 0xf]++;
        } else if (v == 2) {
          if (t != 1) G[deg == 2 ? 0xe : 0xf]++;
        } else if (v == 3) {
          if (w == 1) { /* 그룹 없음 */ }
          else if (w == 2) { G[0x54]--; G[0x53]++; G[0x2c]++; G[6]++; }
          else if (u == 1) G[0x53]++;
          else G[0x52]++;
        } else if (v != 4 && v != 6) {
          G[deg == 2 ? 0xd : 0xf]++;
        }
        G[1] += nH;
        continue;
      }
      // nd == 0 (sp3)
      if (!a.ring) {
        if (deg == 1) {
          const int zx = N[0]->z;
          if (zx == 6) G[0x16]++;
          else if (zx == 7) G[0x17]++;
          else if (zx == 8) G[0x18]++;
          else if (zx == 16) G[0x19]++;
          else G[0]++;
        } else if (deg == 2) {
          G[0x15]++;
        } else if (deg == 3) {
          G[0x14]++;
        } else {
          G[0x13]++;
          G[3] += nH;
        }
        continue;
      }
      if (deg == 2) {
        G[ringsz_slot(a.rings.empty() ? 0 : rsz[a.rings[0]])]++;
        G[3] += nH;
      } else if (deg == 3) {
        G[0x21]++;
        G[3] += nH;
      } else if (deg == 4) {
        if (a.nring == 3) {
          int c4 = 0;
          for (int t = 0; t < 3 && t < (int)a.rings.size(); t++)
            if (rsz[a.rings[t]] == 4) c4++;
          if (c4 == 3) { G[0x23]++; G[4] += nH; }
          else { G[0x22]++; G[3] += nH; }
        } else {
          G[0x22]++;
        }
      } else {
        G[0]++;
        G[3] += nH;
      }
      continue;
    }

    // ---- 질소
    if (z == 7) {
      const int ar = a.arom;
      if (ar != 0) {
        if (ar == 3) { G[a.type_code == 9 ? 0x60 : 0x2f]++; continue; }
        if (ar != 2) { G[0]++; continue; }
        bool done = false;
        if (!a.rings.empty() && rsz[a.rings[0]] > 0) {
          int cntN = 0;
          for (int x : m.rings()[a.rings[0]])
            if (X.at(x).z == 7) cntN++;
          if (cntN > 1) { G[a.type_code == 9 ? 0x60 : 0x2f]++; done = true; }
        }
        if (!done) {
          if (a.type_code == 9) G[0x60]++;
          else if (a.nring == 1) G[0x2d]++;
          else G[0x2e]++;
        }
        G[5] += nH;
        continue;
      }
      if (a.nt == 1) {
        if (a.type_code != 4) G[0]++;
        else G[0x5e]++;
        continue;
      }
      if (a.nd == 0) {
        if (a.oxo_code == 2) {
          if (deg < 1) { G[0]++; continue; }
          int cnt = 0, cnt2 = 0;
          for (size_t k = 0; k < N.size(); k++)
            if (N[k]->z == 16 && a.bo[k] == 1 && N[k]->oxo_code == 4) {
              cnt++;
              if (N[k]->ion_mark == 8) cnt2++;
            }
          if (cnt == 1) {
            G[6] += nH;
            if (cnt2 == 1) G[0x2c]++;
          } else if (cnt == 2) {
            G[6] += nH;
            G[0x5c]--;
            G[0x5a]++;
          } else if (cnt == 3) {
            G[6] += nH;
            G[0x5c] -= 2;
            G[0x5a] += 2;
          } else {
            G[0]++;
          }
          continue;
        }
        if (a.type_code == 7) {
          if (a.aux_map == 10 && deg == 2) {
            G[0x54]++;
          } else {
            G[0x2c]++;
            G[6] += nH;
          }
          continue;
        }
        if (deg == 0) {
          if (fc == 1) G[0x69]++;
          else G[0]++;
          G[0x68] += nH;
          continue;
        }
        if (deg == 3) {
          int v = 0, w = 0, u = 0;
          for (int t = 0; t < 3 && t < (int)N.size(); t++) {
            const AC* x = N[t];
            if (x->z == 6 && x->nd > 0) v++;
            else if (x->z == 8 && x->fc == -1) w++;
            else if (x->type_code != 0x19 && x->z == 9) u++;
          }
          if (a.nring == 0) {
            if (w < 1 || fc != 1) {
              if (v < 1) G[u == 2 ? 0x28 : 0x24]++;
              else G[u == 2 ? 0x29 : 0x25]++;
            } else {
              G[0x62]++;
            }
          } else if (a.nring == 1) {
            G[0x26]++;
          } else {
            G[0x27]++;
          }
          G[5] += nH;
          continue;
        }
        int v = 0, w = 0, u = 0;
        for (const AC* x : N) {
          if (x->fc == -1 && x->z == 8) v++;
          else if (x->fc == 1 && x->z == 7) w++;
          else if (x->z == 6 && x->nd > 0) u++;
        }
        if (v >= 1 && fc == 1) G[0x61]++;
        else if (w >= 1 && fc == -1) { /* 그룹 없음 */ }
        else if (u >= 1) G[0x29]++;
        else G[0x28]++;
        G[5] += nH;
        continue;
      }
      if (a.nd == 1) {
        if (fc == 1) {
          if (a.type_code == 6 || a.type_code == 8) {
            const AC* last = nullptr;
            int lastnd = 0, cnt4 = 0;
            for (const AC* x : N)
              if (x->type_code != 10) {
                last = x;
                lastnd = x->nd;
                if (x->ring) {
                  cnt4++;
                  for (int ri : x->rings)
                    if (rsz[ri] == 4) cnt4++;
                }
              }
            if (last) {
              if (last->z == 6) {
                if (cnt4 == 4) G[0x4a]++;
                else if (lastnd < 1) G[0x49]++;
                else G[0x48]++;
              } else if (last->z == 7) {
                G[cnt4 > 0 ? 0x4c : 0x4b]++;
              } else if (last->z == 8) {
                G[0x4d]++;
              }
            }
            continue;
          }
          if (deg < 1) {
            G[0]++;
          } else {
            int v = 0, w = 0, u = 0, t = 0, s = 0;
            for (size_t k = 0; k < N.size(); k++) {
              const AC* x = N[k];
              if (x->z == 8 && a.bo[k] == 1 && x->fc == -1) v++;
              else if (x->z == 7) {
                if (a.bo[k] == 2) s++;
                else if (x->fc == -1) u++;
              } else if (x->z == 6) {
                if (a.bo[k] == 2) w++;
                else t++;
              }
            }
            bool hit = false;
            if (v == 1) {
              if (w == 1 && t == 1) { G[0x60]++; hit = true; }
              else if (s == 1) { G[0x5f]++; hit = true; }
            } else if (s == 1 && u == 1 && t == 1) {
              G[99]++;
              hit = true;
            }
            if (!hit) {
              if (w != 1 || t < 1) G[0]++;
              else if (a.nring < 1) G[0x2a]++;
              else G[0x2b]++;
            }
          }
          G[5] += nH;
          continue;
        }
        if (fc == 0) {
          int v = 0, w = 0, u = 0, t = 0, s = 0;
          for (size_t k = 0; k < N.size(); k++) {
            const AC* x = N[k];
            if (x->z == 6 && a.bo[k] == 2) v++;
            else if (x->z == 7 && a.bo[k] == 2) {
              w++;
              if (x->type_code == 5) u++;
            } else if (x->z == 8 && a.bo[k] == 2) {
              t++;
            } else if (x->z == 16 && a.bo[k] == 1 && x->oxo_code == 4) {
              s++;
            }
          }
          if (t == 1) {
            G[0x4e]++;
          } else if (v == 1) {
            if (s == 1) G[0x5d]++;
            else if (!a.ring) G[0x2a]++;
            else G[0x2b]++;
          } else if (u != 1 && s != 1) {
            if (w == 1) G[0x31]++;
            else G[0]++;
          }
          G[5] += nH;
          continue;
        }
        if (fc != -1) G[0]++;
        G[5] += nH;
        continue;
      }
      if (a.nd == 2) {
        if (deg < 1) { G[0]++; continue; }
        int v = 0, w = 0, u = 0;
        for (const AC* x : N) {
          if (x->z == 6) v++;
          else if (x->z == 7) { if (x->fc == -1) w++; else u++; }
        }
        if (v == 1) {
          if (w != 1) G[0]++;
          else G[0x4f]++;
        } else {
          if (w != 1 || u != 1) G[0]++;
          else G[100]++;
        }
        continue;
      }
      G[0]++;
      continue;
    }

    // ---- 산소
    if (z == 8) {
      if (deg == 1) {
        if (fc == -1) {
          if (!(N[0]->z == 7 && N[0]->fc == 1) && a.type_code != 0xc) {
            if (a.type_code == 0xb) G[0x67]++; // 알콕사이드
            else G[0]++;
          }
          continue;
        }
        if (a.nd == 1) {
          const int zx = N[0]->z;
          if (zx == 6) {
            if (N[0]->nd == 2) G[0x39]++;
          } else if (zx != 7 && zx != 16) {
            G[0]++;
          }
          continue;
        }
        if (a.type_code != 0xc) {
          if (N[0]->z == 6 && N[0]->nd == 1) G[0x56]++;
          else G[0x55]++;
        }
        continue;
      }
      if (deg == 2) {
        int v = 0, w = 0, u = 0, t = 0, s = 0;
        for (int k = 0; k < 2 && k < (int)N.size(); k++) {
          const AC* x = N[k];
          if (x->z == 16 && a.bo[k] == 1 && x->oxo_code == 4) v++;
          else if (x->z == 6 && a.bo[k] == 1) {
            w++;
            if (x->oxo_code == 5) u++;
          } else if (x->z == 7 && a.bo[k] == 1) {
            t++;
          } else if (x->z == 8 && a.bo[k] == 1) {
            s++;
          }
        }
        if (v < 1) {
          if (u > 0) {
            G[a.ring ? 0x35 : 0x34]++;
          } else if (s < 1) {
            if (t + w == 2) {
              if (a.arom > 0) {
                G[0x37]++;
              } else if (a.ring) {
                G[(!a.rings.empty() && rsz[a.rings[0]] == 3) ? 0x36 : 0x33]++;
              } else {
                G[0x32]++;
              }
            } else {
              G[0]++;
            }
          } else {
            G[0x38]++;
          }
        }
      }
      continue;
    }

    // ---- 불소
    if (z == 9) {
      if (deg != 1) { G[0]++; continue; }
      const int zx = N[0]->z;
      if (zx == 6) G[N[0]->nd < 1 ? 0x40 : 0x3f]++;
      else if (zx == 7) G[0x41]++;
      else G[0]++;
      continue;
    }

    // ---- 인
    if (z == 15) {
      if (a.nd == 0) G[0x3a]++;
      else G[0]++;
      G[0] += nH;
      continue;
    }

    // ---- 황
    if (z == 16) {
      if (a.nd == 0) {
        if (deg == 1) {
          G[0x58]++;
        } else if (deg == 2) {
          if (a.arom < 1) {
            int cS = 0, cC = 0;
            for (int k = 0; k < 2 && k < (int)N.size(); k++) {
              if (N[k]->z == 16) cS++;
              if (N[k]->z == 6) cC++;
            }
            if (cS == 2) G[0x3e]++;
            else if (cS == 1 && cC == 1) G[0x3d]++;
            else if (cC == 2) G[0x3c]++;
            else G[0]++;
          } else {
            G[0x3b]++;
          }
        } else if (deg == 3) {
          int sat = 0, uns = 0;
          for (int k = 0; k < 3 && k < (int)N.size(); k++)
            if (N[k]->z == 6) {
              if (N[k]->ns == N[k]->bosum) sat++;
              else uns++;
            }
          if (sat == 3) G[0x65]++;
          else if (sat + uns == 3) G[0x66]++;
          else G[0]++;
        } else {
          G[0]++;
        }
        continue;
      }
      if (a.nd == 1) {
        if (deg < 1) { G[0]++; continue; }
        int cO = 0, cC = 0;
        for (size_t k = 0; k < N.size(); k++) {
          if (N[k]->z == 8 && a.bo[k] == 2) cO++;
          if (N[k]->z == 6 && a.bo[k] == 2) cC++;
        }
        if (cO >= 1) G[0x59]++;
        else if (cC >= 1) G[0x57]++;
        else G[0]++;
        continue;
      }
      if (a.nd == 2) {
        if (deg < 1) { G[0]++; continue; }
        int v = 0, s = 0, t = 0, u = 0;
        for (size_t k = 0; k < N.size(); k++) {
          const AC* x = N[k];
          if (x->z == 8 && a.bo[k] == 2) v++;
          else if (x->z == 8 && a.bo[k] == 1 && x->deg == 2) s++;
          else if (x->z == 7 && a.bo[k] == 1) {
            t++;
            if (x->bosum == x->ns) u++;
          }
        }
        if (v == 2) {
          if (s == 1) G[0x5b]++;
          else if (s == 2) G[0]++;
          else if (t < 1) G[0x5a]++;
          else if (u == 1) G[0x5c]++;
          else if (u == 2) { G[0x5c]++; G[0x2c]++; }
          else G[0x5a]++;
        } else {
          G[0]++;
        }
        continue;
      }
      G[0]++;
      continue;
    }

    // ---- 염소 · 브로민 · 아이오딘
    if (z == 17 || z == 35 || z == 53) {
      const int base = z == 17 ? 0x42 : (z == 35 ? 0x44 : 0x46);
      const int anion = z == 17 ? 0x6b : (z == 35 ? 0x6c : 0x6d);
      if (deg == 1 && N[0]->z == 6) G[base + (N[0]->nd < 1 ? 1 : 0)]++;
      else if (deg == 0 && fc == -1) G[anion]++;
      else G[0]++;
      continue;
    }
    G[0]++;
  }
  return G;
}

}  // namespace

double ammon_density_nv00(const Mol& m, const TypeCodes& tc) {
  for (const auto& kv : ammon_descriptors(m, tc))
    if (kv.first == "Crystal_density_NV_Ammon00") return kv.second;
  return 0.0;
}

Desc ammon_descriptors(const Mol& m, const TypeCodes& tc) {
  using namespace ammon_table;
  const auto G = groups00(m, tc);
  double mw = 0, lv = 0, nv = 0, ld = 0;
  for (int k = 0; k < 96; k++) {
    mw += G[k + 1] * MASS00[k];
    lv += G[k + 1] * VLV00[k];
    nv += G[k + 1] * VNV00[k];
    ld += G[k + 1] * VLD00[k];
  }
  Desc o;
  o.push_back({"Ammon2000_atom_group_types", (double)G[0]});
  o.push_back({"MW_in_density_A00", mw});
  o.push_back({"Crystal_density_LV_Ammon00", div0(mw, lv * 0.6022)});
  o.push_back({"Crystal_density_NV_Ammon00", div0(mw, nv * 0.6022)});
  o.push_back({"Crystal_density_LD_Ammon00", div0(ld, mw)});

  // ---- Ammon2008. **슬롯 k 가 표 색인 k** 다 (2000 과 다르다)
  const auto H = groups08(m, tc);
  double mw8 = 0, lv8 = 0, nv8 = 0, ld8 = 0;
  for (int k = 1; k < 110; k++) {
    mw8 += H[k] * MASS08[k];
    lv8 += H[k] * VLV08[k];
    nv8 += H[k] * VNV08[k];
    ld8 += H[k] * VLD08[k];
  }
  o.push_back({"Ammon2008_atom_group_types", (double)H[0]});
  o.push_back({"MW_in_density_A08", mw8});
  o.push_back({"Crystal_density_LV_Ammon08", div0(mw8, lv8 * 0.6022)});
  o.push_back({"Crystal_density_NV_Ammon08", div0(mw8, nv8 * 0.6022)});
  o.push_back({"Crystal_density_LD_Ammon08", div0(ld8, mw8)});
  return o;
}

}  // namespace gsi
