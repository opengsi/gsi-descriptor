// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "alogp98.h"

#include <cstdio>
#include <map>
#include <set>
#include <string>

#include "estate.h"

namespace gsi {

namespace {

bool hetero(int z) {
  return z == 7 || z == 8 || z == 9 || z == 15 || z == 16 || z == 17 ||
         z == 34 || z == 35 || z == 53;
}

// 할로젠 네 종이 같은 결정트리를 쓰고 슬롯만 다르다.
//   (기준, 이중결합, oxnum=2, oxnum=3, 헤테로/기타, 음이온·고립)
struct HalSlots { int base, dbl, two, three, het, anion; };
bool hal_slots(int z, HalSlots* s) {
  if (z == 9)  { *s = {81, 84, 82, 83, 85, 101}; return true; }
  if (z == 17) { *s = {86, 89, 87, 88, 90, 102}; return true; }
  if (z == 35) { *s = {91, 94, 92, 93, 95, 103}; return true; }
  if (z == 53) { *s = {96, 99, 97, 98, 100, 104}; return true; }
  return false;
}

// 원자 하나의 문맥
struct Ctx {
  int i = 0, z = 0, fc = 0, deg = 0, nH = 0;
  int ns = 0, nd = 0, nt = 0, bosum = 0, arom = 0, type_code = 0, oxnum = 0;
  int n_noncarbon = 0;
  std::vector<int> nb, bo;
};

// 탄소의 형식 산화수 `oxnum`. 탄소만 0 이 아니다
int oxnum(const Mol& m, const TypeCodes& tc, int a) {
  if (znum(m.els()[a]) != 6) return 0;
  if (tc.type_code[a] == 0x14) {                // 방향족 탄소
    int v = 0;
    for (int x : m.nbr(a))
      if (hetero(znum(m.els()[x]))) v += m.order(a, x) == 2 ? 2 : 1;
    return v;
  }
  int ar = 0, s = 0;
  for (int x : m.nbr(a)) {
    if (!hetero(znum(m.els()[x]))) continue;
    if (m.bondcls(a, x) >= 1) ar++;
    else s += m.order(a, x);
  }
  const int add[5] = {0, 2, 3, 5, 6};
  return s + (ar >= 0 && ar <= 4 ? add[ar] : 0);
}

std::map<int, Ctx> make_ctx(const Mol& m, const TypeCodes& tc) {
  std::map<int, Ctx> X;
  for (int a : m.heavy()) {
    Ctx c;
    c.i = a;
    c.z = znum(m.els()[a]);
    c.fc = m.fcs()[a];
    c.nb = m.nbr(a);
    c.deg = (int)c.nb.size();
    c.nH = m.nH(a);
    c.arom = m.arclass(a);
    c.type_code = tc.type_code[a];
    c.oxnum = oxnum(m, tc, a);
    for (int x : c.nb) {
      const int ord = m.order(a, x);
      c.bo.push_back(ord);
      if (ord == 1) c.ns++;
      else if (ord == 2) c.nd++;
      else if (ord == 3) c.nt++;
      c.bosum += ord;
      if (znum(m.els()[x]) != 6) c.n_noncarbon++;
    }
    X[a] = c;
  }
  return X;
}

// 계수 배열 증가를 **원자별로** 기록하는 누적기. 기여는 표 `TAB` 에
// 있고 **타입 칸** 과 **수소 칸** 두 색인으로
// 꺼내므로 둘을 따로 모은다 (수소 칸 46~55 는 `+= nH` 라 증분이 1 일 수
// 있어 색인으로 갈라야 한다).
struct Acc {
  long long p[125] = {0};
  int cur = -1;
  std::map<int, std::vector<int>> hits, hslot;
  void add(int k, long long v) {
    if (v > 0 && cur >= 0) {
      if (k >= 46 && k <= 55) hslot[cur].push_back(k);
      else if (v == 1) hits[cur].push_back(k);
    }
    p[k] += v;
  }
};

void halogen(Acc& P, const Ctx& a, const std::vector<const Ctx*>& N, int z) {
  HalSlots s = {0, 0, 0, 0, 0, 0};
  hal_slots(z, &s);
  if (a.fc == -1 || a.deg == 0) { P.add(s.anion, 1); return; }
  const Ctx* nb0 = N[0];
  if (hetero(nb0->z)) { P.add(s.het, 1); return; }
  if (a.bosum == 0) { P.add(0, 1); return; }
  const int v = nb0->oxnum;
  if (v == 1) {
    if (nb0->nt == 1) P.add(s.het, 1);
    else if (nb0->nd == 1) P.add(s.dbl, 1);
    else P.add(s.base, 1);
  } else if (v == 2) {
    P.add(nb0->nd == 1 ? s.het : s.two, 1);
  } else if (v == 3) {
    P.add(nb0->nd != 1 ? s.three : s.het, 1);
  } else if (v == 4) {
    P.add(s.het, 1);
  } else {
    P.add(0, 1);
  }
}

// ---- 고리 등급 1 (벤젠형) 탄소. 타입 24·25·26
void c_ar1(Acc& P, const Ctx& a, const std::vector<const Ctx*>& N,
           const Mol& m) {
  const int nH = a.nH;
  if (a.deg < 1) { P.add(0, 1); return; }
  int aromC = 0, sglC = 0, sglHet = 0;
  for (size_t k = 0; k < N.size(); k++) {
    const Ctx* x = N[k];
    if (x->z == 6) {
      if (m.bondcls(a.i, x->i) == 1) { aromC++; continue; }
      if (a.bo[k] == 1) { sglC++; continue; }
    }
    if (hetero(x->z) && a.bo[k] == 1) sglHet++;
  }
  if (aromC == 3) {
    P.add(25, 1);
  } else if (aromC == 2) {
    if (sglC == 1) {
      if (sglHet == 0) P.add(25, 1);
      else P.add(0, 1);
    } else if (sglC == 0) {
      if (sglHet == 1) P.add(26, 1);
      else if (sglHet == 0) { P.add(24, 1); P.add(47, nH); }
      else P.add(0, 1);
    } else {
      P.add(0, 1);
    }
  } else {
    P.add(0, 1);
  }
}

// ---- 고리 등급 2 탄소. 이웃을 여덟 갈래로 세고 그 정수 조합으로 고른다.
// 여러 갈래가 같은 마무리 판정을 함께 쓰고, 한 경로(`D=1 · E+C=2`) 는
// `F` 를 1 줄여서 그 판정에 들어가므로 판정을 람다로 둔다. 람다 이름
// `tryNN` 의 NN 은 붙이는 타입 번호다.
void c_ar2(Acc& P, const Ctx& a, const std::vector<const Ctx*>& N,
           const Mol& m) {
  const int nH = a.nH;
  int A = 0, B = 0, C = 0, D = 0, E = 0, F = 0, G = 0, H = 0;
  static const std::set<int> AR2_MASK = {7, 8, 16, 34, 52};
  for (size_t k = 0; k < N.size(); k++) {
    const Ctx* x = N[k];
    const int bc = m.bondcls(a.i, x->i);
    const bool het = hetero(x->z);
    if (AR2_MASK.count(x->z) && x->ns == x->bosum && bc == 2) A++;
    else if (x->z == 6 && a.bo[k] == 1 && bc == 2) B++;
    else if (het && a.bo[k] == 1 && bc == 2 && x->nd == 1) C++;
    else if (x->z == 6 && a.bo[k] == 2 && bc == 2) D++;
    else if (het && a.bo[k] == 2 && bc == 2) E++;
    else if (x->z == 6) F++;
    else if (het) { if (bc == 3) G++; else H++; }
  }
  auto try31 = [&](int f) {
    if (f == 0 && H + G == 0) { P.add(31, 1); return true; }
    return false;
  };
  auto try28 = [&](int f) {
    if (f == 0 && H + G == 0) { P.add(28, 1); return true; }
    return false;
  };
  auto try25 = [&](int f) {
    if (f == 0 && H + G == 0) { P.add(25, 1); return true; }
    return false;
  };

  if (A == 0) {
    const int d = D + B, ec = E + C;
    if (d == 0) {
      if (ec == 2) {
        if (F == 0) {
          if (H + G == 0) { P.add(30, 1); P.add(49, nH); return; }
          if (H + G == 1) { P.add(32, 1); return; }
        } else if (try31(F - 1)) {
          return;
        }
      }
    } else if (d == 1) {
      if (ec == 1) {
        if (F == 0) {
          if (H + G == 0) { P.add(27, 1); P.add(49, nH); return; }
          if (G == 1) {
            if (H == 0) { P.add(31, 1); return; }
          } else if (G == 0 && H == 1) { P.add(29, 1); return; }
        } else if (try28(F - 1)) {
          return;
        }
      } else if (ec == 2 && try31(F)) {
        return;
      }
    } else if (d == 2) {
      if (ec == 0) {
        if (F != 0) {
          if (try25(F - 1)) return;
        } else if (H + G == 0) {
          P.add(24, 1); P.add(47, nH); return;
        } else if (G == 1) {
          if (H == 0) { P.add(28, 1); return; }
        } else if (G == 0 && H == 1) {
          P.add(26, 1); return;
        }
      } else if (ec == 1 && try28(F)) {
        return;
      }
    } else if (d == 3 && ec == 0) {
      if (try25(F)) return;
    }
    P.add(0, 1);
    return;
  }

  if (A == 1) {
    auto try34 = [&]() {
      if (H + G == 0) { P.add(34, 1); return true; }
      return false;
    };
    auto try43 = [&](int h) {
      if (h == 0) { P.add(43, 1); return true; }
      return false;
    };
    auto try44 = [&](bool flag) {
      if (flag) { P.add(44, 1); return true; }
      return false;
    };
    auto try35 = [&](int h) {
      if (h == 0) { P.add(35, 1); return true; }
      return false;
    };
    if (B == 0) {
      if (C == 0) {
        if (D == 1) {
          if (E == 0) {
            if (F != 0) {
              if (F == 1 && try34()) return;
            } else if (H + G == 0) {
              P.add(33, 1); P.add(48, nH); return;
            } else if (G == 1) {
              if (try43(H)) return;
            } else if (G == 0 && H == 1) {
              P.add(35, 1); return;
            }
          }
        } else if (D == 0 && E == 1) {
          if (F != 0) {
            if (F == 1 && try43(H + G)) return;
          } else if (H + G == 0) {
            P.add(42, 1); P.add(49, nH); return;
          } else if (try44(H + G == 1)) {
            return;
          }
        }
      } else if (C == 1) {
        if (D == 1) {
          if (E == 0 && F == 0 && try35(H + G)) return;
        } else if (D == 0) {
          if (E == 0) {
            if (F == 1) {
              if (try43(H + G)) return;
            } else if (F == 0 && try44(H + G == 1)) {
              return;
            }
          } else if (E == 1 && F == 0 && try44(H + G == 0)) {
            return;
          }
        }
      }
    } else if (B == 1 && C == 0) {
      if (D == 1) {
        if (E == 0 && F == 0 && try34()) return;
      } else if (D == 0) {
        if (E == 1) {
          if (F == 0 && try43(H + G)) return;
        } else if (E == 0) {
          if (F == 1) {
            if (try34()) return;
          } else if (F == 0) {
            if (G == 1) {
              if (try43(H)) return;
            } else if (G == 0 && try35(H - 1)) {
              return;
            }
          }
        }
      }
    }
    P.add(0, 1);
    return;
  }

  if (A == 2) {
    if (D == 1 && H + G + F + E + C + B == 0) { P.add(43, 1); return; }
    if (E == 1 && H + G + F + D + C + B == 0) { P.add(44, 1); return; }
  }
  P.add(0, 1);
}

// ---- 고리 등급 3 탄소. 등급 2 와 계수 정의가 다르다
void c_ar3(Acc& P, const Ctx& a, const std::vector<const Ctx*>& N,
           const Mol& m) {
  const int nH = a.nH;
  int A = 0, B = 0, C = 0, D = 0, E = 0, F = 0, G = 0, H = 0;
  for (size_t k = 0; k < N.size(); k++) {
    const Ctx* x = N[k];
    const int bc = m.bondcls(a.i, x->i);
    const bool het = hetero(x->z);
    if (x->z == 6 && bc == 3) A++;
    else if ((x->z == 7 && bc == 3 && x->bosum == x->ns) ||
             ((x->z == 15 || x->z == 16) && bc == 3 && x->ns == 2 &&
              x->nd > 0)) G++;
    else if (x->fc == 1 && het && bc == 3) E++;
    else if (het && bc == 3) B++;
    else if (x->z == 6) { if (a.bo[k] == 1) C++; else if (a.bo[k] == 2) D++; }
    else if (het) { if (a.bo[k] == 1) F++; else if (a.bo[k] == 2) H++; }
  }

  if (F + H == 0) {
    const int cd = C + D;
    if (cd == 0) {
      if (A == 0) {
        if (B == 0) {
          if (E == 1 && G == 1) { P.add(42, 1); P.add(49, nH); }
          else P.add(0, 1);
        } else if (B == 1) {
          if (E == 1 && G == 0) { P.add(30, 1); P.add(49, nH); }
          else if (E == 0 && G == 1) { P.add(42, 1); P.add(49, nH); }
          else P.add(0, 1);
        } else if (B == 2) {
          if (E == 1 && G == 0) P.add(32, 1);
          else if (E == 0 && G == 1) P.add(44, 1);
          else { P.add(30, 1); P.add(49, nH); }
        } else if (B == 3) {
          P.add(32, 1);
        } else {
          P.add(0, 1);
        }
      } else if (A == 1) {
        if (B == 0) {
          if (E == 1) {
            if (G == 0) { P.add(27, 1); P.add(49, nH); }
            else if (G == 1) P.add(43, 1);
            else P.add(0, 1);
          } else if (E == 0 && G == 1) {
            P.add(33, 1); P.add(48, nH);
          } else {
            P.add(0, 1);
          }
        } else if (B == 1) {
          if (E == 1 && G == 0) P.add(31, 1);
          else if (E == 0 && G == 1) P.add(43, 1);
          else { P.add(27, 1); P.add(49, nH); }
        } else if (B == 2) {
          P.add(31, 1);
        } else {
          P.add(0, 1);
        }
      } else if (A == 2) {
        if (B == 0) {
          if (E == 1 && G == 0) P.add(28, 1);
          else if (E == 0 && G == 1) P.add(43, 1);
          else { P.add(24, 1); P.add(47, nH); }
        } else if (B == 1) {
          P.add(28, 1);
        } else {
          P.add(0, 1);
        }
      } else if (A == 3) {
        if (B == 0) P.add(25, 1);
        else P.add(0, 1);
      } else {
        P.add(0, 1);
      }
      return;
    }
    if (cd == 1) {
      if (A == 2) {
        if (E + B != 0) P.add(0, 1);
        else P.add(25, 1);
      } else if (A == 1) {
        if (E + B == 1) P.add(28, 1);
        else if (G == 1) P.add(34, 1);
        else P.add(0, 1);
      } else if (A == 0) {
        if (E + B == 2) P.add(31, 1);
        else if (E + B == 1 && G == 1) P.add(43, 1);
        else P.add(0, 1);
      } else {
        P.add(0, 1);
      }
      return;
    }
    P.add(31, 1);
    return;
  }

  if (F == 1) {
    if (H != 0) return;
    if (A == 2) {
      if (E + B != 0) P.add(0, 1);
      else P.add(26, 1);
    } else if (A == 1) {
      if (G == 1) P.add(35, 1);
      else if (E + B == 1) P.add(29, 1);
      else P.add(0, 1);
    } else if (A == 0) {
      if (E + B == 2) P.add(32, 1);
      else if (E + B == 1 && G == 1) P.add(44, 1);
      else P.add(0, 1);
    } else {
      P.add(0, 1);
    }
    return;
  }

  if (F == 0 && H == 1) {
    bool ok;
    if (A == 2) ok = (E + B == 0);
    else if (A == 1) ok = G == 1 ? true : (E + B == 1);
    else if (A == 0) {
      if (E + B == 2) ok = true;
      else if (E + B == 1) ok = (G == 1);
      else ok = false;
    } else {
      ok = false;
    }
    if (ok) P.add(39, 1);
    else P.add(0, 1);
  }
}

// ---- 탄소. 고리 등급(`arclass`) 으로 네 갈래다
void carbon(Acc& P, const Ctx& a, const std::vector<const Ctx*>& N,
            const Mol& m) {
  const int deg = a.deg, nH = a.nH, type_code = a.type_code;
  if (a.arom != 0) {
    if (a.arom == 1) c_ar1(P, a, N, m);
    else if (a.arom == 2) c_ar2(P, a, N, m);
    else if (a.arom == 3) c_ar3(P, a, N, m);
    else P.add(0, 1);
    return;
  }

  // ---- 삼중결합 (sp)
  if (a.nt == 1) {
    if (deg < 1) { P.add(0, 1); return; }
    int sglC = 0, sglHet = 0, triC = 0, triHet = 0;
    for (size_t k = 0; k < N.size(); k++) {
      if (a.bo[k] == 1) {
        if (N[k]->z == 6) sglC++;
        else if (hetero(N[k]->z)) sglHet++;
      } else if (a.bo[k] == 3) {
        if (N[k]->z == 6) triC++;
        else if (hetero(N[k]->z)) triHet++;
      }
    }
    if (sglC == 1 && triHet == 1) P.add(40, 1);
    else if (sglHet == 1 && (triHet == 1 || triC == 1)) P.add(23, 1);
    else if (sglC == 1) { if (triC == 1) P.add(22, 1); else P.add(0, 1); }
    else if (triC == 1 && sglC == 0 && sglHet == 0 && triHet == 0) {
      P.add(21, 1); P.add(48, nH);
    } else {
      P.add(0, 1);
    }
    return;
  }

  // ---- 누적 이중결합 두 개
  if (a.nd == 2) {
    if (deg < 1) { P.add(0, 1); return; }
    int nC2 = 0, nHet2 = 0;
    for (const Ctx* x : N) {
      if (x->z == 6) nC2++;
      if (hetero(x->z)) nHet2++;
    }
    if (nC2 == 2) P.add(22, 1);
    else if (nHet2 == 2) P.add(40, 1);
    else P.add(0, 1);
    return;
  }

  // ---- sp2 (이중결합 한 개)
  if (a.nd == 1) {
    if (deg < 1) return;                      // 아무 칸에도 안 센다
    int A = 0, B = 0, C = 0, D = 0, E = 0, F = 0, G = 0;
    for (size_t k = 0; k < N.size(); k++) {
      const Ctx* x = N[k];
      const bool het = hetero(x->z);
      if (x->z == 6 && a.bo[k] == 2) A++;
      else if (het && a.bo[k] == 2) B++;
      else if (x->z == 6) {
        if (a.bo[k] == 1 && x->arom > 0) C++;
        else if (a.bo[k] == 1) D++;
        else G++;                   // C 인데 bo 가 1·2 가 아니다
      } else if (het) {
        if (a.bo[k] == 1 && x->arom > 0) E++;
        else if (a.bo[k] == 1) F++;
        else G++;
      } else {
        G++;
      }
    }
    if (A == 1 && G == 0) {
      const int dd = D + C, ff = F + E;
      if (dd == 0) {
        if (ff == 0) { P.add(15, 1); P.add(47, nH); }
        else if (ff == 1) { P.add(18, 1); P.add(48, nH); }
        else if (ff == 2) P.add(20, 1);
        else P.add(0, 1);
      } else if (dd == 1) {
        if (ff == 0) { P.add(16, 1); P.add(type_code == 0x1e ? 51 : 47, nH); }
        else if (ff == 1) P.add(19, 1);
        else P.add(0, 1);
      } else if (dd == 2) {
        P.add(17, 1);
      } else {
        P.add(0, 1);
      }
      return;
    }
    if (B != 1 || G != 0) return;             // 아무 칸에도 안 센다
    // 헤테로 이중결합 (카보닐·이민 등)
    if (D == 0) {
      if (C == 0) {
        if (F == 0) {
          if (E == 1) { P.add(37, 1); P.add(49, nH); }
          else if (E != 0) { if (E == 2) P.add(41, 1); else P.add(0, 1); }
          else { P.add(15, 1); P.add(49, nH); }
        } else if (F == 1) {
          if (E == 1) P.add(37, 1);
          else if (E != 0) P.add(0, 1);
          else { P.add(18, 1); P.add(49, nH); }
        } else if (F == 2) {
          P.add(41, 1);
        } else {
          P.add(0, 1);
        }
      } else if (C == 1) {
        const int v = F != 0 ? F : E;
        if (v == 0) { P.add(37, 1); P.add(49, nH); }
        else if (v == 1) P.add(40, 1);
        else P.add(0, 1);
      } else if (C == 2) {
        P.add(39, 1);
      } else {
        P.add(0, 1);
      }
    } else if (D == 1) {
      if (C == 0) {
        const int v = F != 0 ? F : E;
        if (F == 0 && E == 0) { P.add(36, 1); P.add(49, nH); }
        else if (v == 1) P.add(40, 1);
        else P.add(0, 1);
      } else if (C == 1) {
        P.add(39, 1);
      } else {
        P.add(0, 1);
      }
    } else if (D == 2) {
      P.add(38, 1);
    } else {
      P.add(0, 1);
    }
    return;
  }

  // ---- sp3 (다중결합 없음)
  int nC = 0, nHet = 0, xsum = 0;
  for (const Ctx* x : N) {
    if (x->z == 6) { nC++; xsum += x->n_noncarbon; }
    if (hetero(x->z)) nHet++;
  }
  // `xsum` 으로 갈리는 수소 칸. spill 은 xsum >= 4 일 때 쓸 칸 (-1 이면 0)
  auto h_xsum = [&](int spill) {
    if (nH < 1) return;
    if (type_code == 0x1e) P.add(51, nH);
    else if (xsum == 0) P.add(46, nH);
    else if (xsum == 1) P.add(52, nH);
    else if (xsum == 2) P.add(53, nH);
    else if (xsum == 3) P.add(54, nH);
    else if (spill < 0) P.add(0, 1);
    else P.add(spill, nH);
  };
  // 알파 탄소(타입 코드 `type_code == 0x1e`) 면 51, 아니면 normal
  auto h_alpha = [&](int normal) {
    if (nH < 1) return;
    P.add(type_code == 0x1e ? 51 : normal, nH);
  };

  if (nC == 0) {
    if (nHet == 0) { P.add(1, 1); P.add(46, nH); }
    else if (nHet == 1) { P.add(5, 1); P.add(47, nH); }
    else if (nHet == 2) { P.add(7, 1); P.add(48, nH); }
    else if (nHet == 3) { P.add(10, 1); P.add(49, nH); }
    else if (nHet == 4) P.add(14, 1);
    else P.add(0, 1);
  } else if (nC == 1) {
    if (nHet == 0) { P.add(1, 1); h_xsum(-1); }
    else if (nHet == 1) { P.add(6, 1); h_alpha(47); }
    else if (nHet == 2) { P.add(9, 1); h_alpha(48); }
    else if (nHet == 3) P.add(13, 1);
    else P.add(0, 1);
  } else if (nC == 2) {
    if (nHet == 0) { P.add(2, 1); h_xsum(55); }
    else if (nHet == 1) { P.add(8, 1); h_alpha(47); }
    else if (nHet == 2) P.add(12, 1);
    else P.add(0, 1);
  } else if (nC == 3) {
    if (nHet == 0) { P.add(3, 1); h_xsum(55); }
    else if (nHet == 1) P.add(11, 1);
    else P.add(0, 1);
  } else if (nC == 4) {
    P.add(4, 1);
  } else {
    P.add(0, 1);
  }
}

Acc run_types(const Mol& m, const TypeCodes& tc) {
  const auto X = make_ctx(m, tc);
  Acc P;
  for (int i : m.heavy()) {
    P.cur = i;
    const Ctx& a = X.at(i);
    std::vector<const Ctx*> N;
    for (int x : a.nb) N.push_back(&X.at(x));
    const int z = a.z, fc = a.fc, deg = a.deg, nH = a.nH;

    if (z == 5) {                                  // 붕소
      if (a.bosum == a.ns) { P.add(112, 1); P.add(50, nH); }
      else { P.add(0, 1); P.add(50, nH); }
      continue;
    }
    HalSlots hs;
    if (hal_slots(z, &hs)) { halogen(P, a, N, z); continue; }
    if (z == 14) {                                 // 규소
      if (fc == 0 && a.bosum == a.ns) { P.add(111, 1); P.add(50, nH); }
      else { P.add(0, 1); P.add(50, nH); }
      continue;
    }
    if (z == 34) {                                 // 셀레늄
      if (fc != 0) P.add(0, 1);
      else if (a.nd == 0) { P.add(64, 1); P.add(50, nH); }
      else if (a.nd == 1) P.add(65, 1);
      else P.add(0, 1);
      continue;
    }
    if (z == 15) {                                 // 인
      if (a.nt != 0) { P.add(0, 1); P.add(50, nH); continue; }
      int dblC = 0, dblHet = 0, sglC = 0, sglHet = 0, other = 0;
      for (size_t k = 0; k < N.size(); k++) {
        if (a.bo[k] == 2) {
          if (N[k]->z == 6) dblC++;
          else if (hetero(N[k]->z)) dblHet++;
          else other++;
        } else if (a.bo[k] == 1) {
          if (N[k]->z == 6) sglC++;
          else if (hetero(N[k]->z)) sglHet++;
          else other++;
        }
      }
      bool hit = false;
      if (dblHet == 0) {
        if (other == 0) {
          if (dblC == 1) {
            if (sglC == 3) { P.add(115, 1); hit = true; }
          } else if (sglC == 3 && sglHet == 0) {
            P.add(119, 1); hit = true;
          }
          if (!hit && sglHet == 3 && sglC == 0) { P.add(118, 1); hit = true; }
        }
      } else if (dblHet == 1 && other == 0) {
        if (sglC == 3 && sglHet == 0) { P.add(116, 1); hit = true; }
        else if (sglHet == 2) { P.add(120, 1); P.add(50, nH); hit = true; }
        else if (sglHet == 3 && sglC == 0) { P.add(117, 1); hit = true; }
      }
      if (!hit) { P.add(0, 1); P.add(50, nH); }
      continue;
    }
    if (z == 16) {                                 // 황
      bool hit = false;
      if (a.nt == 0 && fc == 0) {
        const int nd = a.nd;
        if (nd == 0) {
          if (deg == 1) { P.add(106, 1); P.add(50, nH); hit = true; }
          else if (deg == 2 || deg == 4 || deg == 6) {
            P.add(107, 1); hit = true;
          }
        } else if (nd == 1) {
          if (deg == 1) { P.add(108, 1); hit = true; }
          else if (deg > 0) {
            int cnt = 0;
            for (size_t k = 0; k < N.size(); k++)
              if (N[k]->z == 8 && a.bo[k] == 2) cnt++;
            if (cnt == 1) { P.add(109, 1); P.add(50, nH); hit = true; }
          }
        } else if (nd == 2 && deg >= 1) {
          int cnt = 0;
          for (size_t k = 0; k < N.size(); k++)
            if (N[k]->z == 8 && a.bo[k] == 2) cnt++;
          if (cnt == 2) { P.add(110, 1); P.add(50, nH); hit = true; }
        }
      }
      if (!hit) { P.add(0, 1); P.add(50, nH); }
      continue;
    }
    if (z == 8) {                                  // 산소 56~63
      if (deg == 0) {
        if (fc != 0) P.add(0, 1);
        else { P.add(61, 1); P.add(50, nH); }
        continue;
      }
      if (deg == 1) {
        const Ctx* nb0 = N[0];
        if (fc == -1) {
          if (a.type_code != 10 && a.type_code != 0x11)
            P.add(nb0->fc == 1 ? 61 : 62, 1);
          else P.add(61, 1);
          continue;
        }
        if (nb0->arom < 1) {
          if (nb0->bosum == nb0->ns || nb0->nt == 1) {
            P.add(56, 1); P.add(50, nH); continue;
          }
          if (a.nd == 1) { P.add(a.type_code == 10 ? 61 : 58, 1); continue; }
          if (nb0->nd < 1) { P.add(0, 1); continue; }
        } else if (a.nd == 1) {
          P.add(58, 1); continue;
        }
        P.add(57, 1); P.add(50, nH);
        continue;
      }
      if (deg == 2) {
        const int b = a.type_code;
        if (b == 0xf) P.add(60, 1);
        else if (b == 0x10) P.add(63, 1);
        else if (b == 0x12 || b == 0x13 || a.arom == 2) P.add(60, 1);
        else {
          int cnt = 0;
          for (size_t k = 0; k < N.size() && k < 2; k++)
            if (N[k]->arom > 0) cnt++;
          P.add(cnt < 1 ? 59 : 60, 1);
        }
        continue;
      }
      P.add(0, 1);
      continue;
    }
    if (z == 7) {                                  // 질소 66~79
      const int ar = a.arom;
      if (ar != 0) {
        if (ar == 2) {
          if (a.type_code == 9) P.add(76, 1);
          else if (fc == 1) P.add(79, 1);
          else {
            const int ns = a.ns;
            if (ns == 2 && a.nd == 0) { P.add(73, 1); P.add(50, nH); }
            else if (ns == 3) P.add(73, 1);
            else if (fc == -1) P.add(0, 1);
            else P.add(75, 1);
          }
        } else if (ar == 3) {
          if (a.type_code == 9) P.add(76, 1);
          else if (fc == 1) P.add(79, 1);
          else if (fc != -1) {
            if (a.ns != a.bosum) P.add(75, 1);
            else { P.add(73, 1); P.add(50, nH); }
          } else {
            P.add(0, 1);
          }
        } else {
          P.add(0, 1);
        }
        continue;
      }
      if (a.nt == 1) {
        if (fc == -1 || fc == 1) P.add(0, 1);
        else if (deg == 1) P.add(74, 1);
        else P.add(0, 1);
        continue;
      }
      if (a.nd == 1) {
        if (fc == 1) {
          const int b = a.type_code;
          if (b == 6) P.add(76, 1);
          else if (b == 8) P.add(77, 1);
          else P.add(79, 1);
          continue;
        }
        if (fc == -1) {
          if (deg != 1) P.add(0, 1);
          else P.add(121, 1);               // 출력 태그가 없는 칸
          continue;
        }
        const int b = a.type_code;
        if (b == 1) { P.add(76, 1); continue; }
        if (b == 3 || b == 7) { P.add(72, 1); continue; }
        if (deg < 1) { P.add(0, 1); continue; }
        int dblHet = 0, dblC = 0, sglHet = 0, sglC = 0, aromSgl = 0;
        for (size_t k = 0; k < N.size(); k++) {
          const bool het = hetero(N[k]->z);
          if (het && a.bo[k] == 2) dblHet++;
          else if (N[k]->z == 6 && a.bo[k] == 2) dblC++;
          else if (N[k]->arom < 1 || a.bo[k] != 1) {
            if (het && a.bo[k] == 1) sglHet++;
            else if (N[k]->z == 6 && a.bo[k] == 1) sglC++;
          } else {
            aromSgl++;
          }
        }
        if (dblHet == 1 && (aromSgl == 1 || sglHet == 1)) {
          P.add(78, 1);
        } else if (dblC == 1) {
          P.add(74, 1); P.add(50, nH);
        } else if (sglC == 1 && dblHet == 1 && deg == 2) {
          bool np = false;
          for (size_t k = 0; k < N.size() && k < 2; k++)
            if (N[k]->z == 7 && N[k]->fc == 1) np = true;
          if (np) P.add(122, 1);            // 출력 태그가 없는 칸
          else P.add(78, 1);
        } else {
          P.add(0, 1);
        }
        continue;
      }
      if (a.nd == 2 && deg == 2) {
        if (fc != 1) P.add(0, 1);
        else P.add(121, 1);
        continue;
      }
      if (fc == -1) {
        if (a.type_code == 3 || a.type_code == 7) {
          P.add(72, 1); P.add(50, nH);
        } else {
          P.add(0, 1);
        }
        continue;
      }
      if (fc == 1) { P.add(79, 1); P.add(50, nH); continue; }
      if (a.type_code == 3 || a.type_code == 7) {
        P.add(72, 1); P.add(50, nH); continue;
      }
      int aromNb = 0, cNb = 0, hetNb = 0;
      for (const Ctx* x : N) {
        if (x->arom < 1) {
          if (x->z == 6) cNb++;
          else if (hetero(x->z)) hetNb++;
        } else {
          aromNb++;
        }
      }
      const int bs = a.bosum;
      if (aromNb == 0) {
        if (bs == 1) {
          if (hetNb == 1) { P.add(69, 1); P.add(50, nH); }
          else if (cNb == 1) { P.add(66, 1); P.add(50, nH); }
          else { P.add(0, 1); P.add(50, nH); }
        } else if (bs == 2) {
          P.add(67, 1); P.add(50, nH);
        } else if (bs == 3) {
          P.add(68, 1);
        } else {
          P.add(0, 1); P.add(50, nH);
        }
      } else if (aromNb == 1) {
        if (bs == 1) { P.add(69, 1); P.add(50, nH); }
        else if (bs == 2) { P.add(70, 1); P.add(50, nH); }
        else if (bs == 3) P.add(71, 1);
        else P.add(0, 1);
      } else if (aromNb == 2) {
        P.add(73, 1); P.add(50, nH);
      } else if (aromNb == 3) {
        P.add(73, 1);
      } else {
        P.add(0, 1);
      }
      continue;
    }
    if (z == 6) { carbon(P, a, N, m); continue; }
    P.add(0, 1);
  }
  return P;
}

// 타입별 기여 상수.
// 색인 46~55 는 수소 칸이고 그 값이 **수소 1개당** 기여다.
// 색인 123 은 정해진 기여가 없어 표에 넣지 않는다.
const double TAB[123] = {
    0.0,     -1.5603, -1.012,  -0.6681, -0.3698, -1.788,  -1.2486, -1.0305,
    -0.6805, -0.3858, 0.7555,  -0.2849, 0.02,    0.7894,  1.6422,  -0.7866,
    -0.3962, 0.0383,  -0.8051, -0.2129, 0.2432,  0.4697,  0.2952,  1e-06,
    -0.3251, 0.1492,  0.1539,  0.0005,  0.2361,  0.3514,  0.1814,  0.0901,
    0.5142,  -0.3723, 0.2813,  0.1191,  -0.132,  -0.0244, -0.2405, -0.0909,
    -0.1002, 0.4182,  -0.2147, -0.0009, 0.1388,  0.0,     0.7341,  0.6301,
    0.518,   -0.0371, -0.1036, 0.5234,  0.6666,  0.5372,  0.6338,  0.362,
    -0.3567, -0.0127, -0.0233, -0.1541, 0.0324,  1.052,   -0.7941, 0.4165,
    0.6601,  0.0,     -0.5427, -0.3168, 0.0132,  -0.3883, -0.0389, 0.1087,
    -0.5113, 0.1259,  0.1349,  -0.1624, -2.0585, -1.915,  0.4208,  -1.4439,
    0.0,     0.4797,  0.2358,  0.1029,  0.3566,  0.1988,  0.7443,  0.5337,
    0.2996,  0.8155,  0.4856,  0.8888,  0.7452,  0.5034,  0.8995,  0.5946,
    1.4201,  1.1472,  0.55,    0.7293,  0.7173,  0.0,     -2.6737, -2.4178,
    -3.1121, 0.0,     0.6146,  0.5906,  0.8758,  -0.4979, -0.3786, 1.5188,
    1.0255,  0.0,     0.0,     0.0,     -0.9359, -0.1726, -0.7966, 0.6705,
    -0.4801, 0.376,   0.2559};

}  // namespace

std::vector<double> alogp98_atom_weights(const Mol& m, const TypeCodes& tc) {
  const Acc P = run_types(m, tc);
  std::vector<double> out;
  for (int a : m.heavy()) {
    auto ti = P.hits.find(a);
    const int t = (ti != P.hits.end() && ti->second.size() == 1)
                      ? ti->second[0] : 0;
    double w = (t >= 0 && t < 123) ? TAB[t] : 0.0;
    auto hi = P.hslot.find(a);
    if (hi != P.hslot.end() && !hi->second.empty())
      w += m.nH(a) * TAB[hi->second[0]];
    out.push_back(w);
  }
  return out;
}

Desc alogp98_descriptors(const Mol& m, const TypeCodes& tc) {
  const Acc P = run_types(m, tc);
  // 2014 출력에 나오는 타입 번호 전부. 색인 121·122 는 질소 분기가 올리지만
  // 출력 태그가 없어 제외한다.
  std::vector<int> ver;
  ver.push_back(0);
  for (int k = 1; k <= 44; k++) ver.push_back(k);
  for (int k = 46; k <= 55; k++) ver.push_back(k);
  for (int k = 56; k <= 65; k++) ver.push_back(k);
  for (int k = 66; k <= 79; k++) ver.push_back(k);
  for (int k = 81; k <= 104; k++) ver.push_back(k);
  for (int k = 106; k <= 112; k++) ver.push_back(k);
  for (int k = 115; k <= 120; k++) ver.push_back(k);

  Desc o;
  char nm[48];
  for (int k : ver) {
    const char* suf = nullptr;
    if (k == 64 || k == 65) suf = "Se";
    else if (k == 111) suf = "Si";
    else if (k == 112) suf = "B";
    else if (k == 0) suf = nullptr;
    else if (k <= 44) suf = "C";
    else if (k <= 55) suf = "H";
    else if (k <= 63) suf = "O";
    else if (k >= 66 && k <= 79) suf = "N";
    else if (k == 81 || k == 82 || k == 83 || k == 84 || k == 85 || k == 101)
      suf = "F";
    else if (k == 86 || k == 87 || k == 88 || k == 89 || k == 90 || k == 102)
      suf = "Cl";
    else if (k == 91 || k == 92 || k == 93 || k == 94 || k == 95 || k == 103)
      suf = "Br";
    else if (k == 96 || k == 97 || k == 98 || k == 99 || k == 100 || k == 104)
      suf = "I";
    else if (k >= 106 && k <= 110) suf = "S";
    else if (k >= 115 && k <= 120) suf = "P";
    if (k == 0) std::snprintf(nm, sizeof nm, "AlogP98_unknown");
    else std::snprintf(nm, sizeof nm, "AlogP98_%03d_%s", k, suf);
    // `AlogP98_048_H` 자리에 타입 40 의 개수를 찍는다 (2014 출력, `alogp98.h`)
    o.push_back({nm, (double)P.p[k == 48 ? 40 : k]});
  }
  return o;
}

}  // namespace gsi
