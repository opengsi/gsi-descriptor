// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "slogp.h"

#include <algorithm>
#include <cstdio>
#include <map>
#include <set>
#include <string>

#include "charge.h"
#include "estate.h"
#include "vsa.h"

namespace gsi {

namespace {

// (SlogP 기여, SMR 기여). Wildman-Crippen 1999 표와 같다.
const double CONTRIB[73][2] = {
    {0, 0},
    {0.1441, 2.503},    {0.0, 2.433},       {-0.2035, 2.753},
    {-0.2051, 2.731},   {-0.2783, 5.007},   {0.1551, 3.513},
    {0.0017, 3.888},    {0.08452, 2.464},   {-0.1444, 2.412},
    {-0.0516, 2.488},   {0.1193, 2.582},    {-0.0967, 2.576},
    {-0.5443, 4.041},   {0.0, 3.257},       {0.245, 3.564},
    {0.198, 3.18},      {0.0, 3.104},       {0.1581, 3.35},
    {0.2955, 4.346},    {0.2713, 3.904},    {0.136, 3.509},
    {0.4619, 4.067},    {0.5437, 3.853},    {0.1893, 2.673},
    {-0.8186, 3.135},   {0.264, 4.305},     {0.2148, 2.693},
    {0.08129, 3.243},   {0.123, 1.057},     {-0.2677, 1.395},
    {0.2142, 1.112},    {0.298, 1.805},     {0.1125, 1.112},
    {-1.019, 2.262},    {-0.7096, 2.173},   {-1.027, 2.827},
    {-0.5188, 3.0},     {0.08387, 1.757},   {0.1836, 2.428},
    {-0.3187, 1.839},   {-0.4458, 2.819},   {0.01508, 1.725},
    {-1.95, 0.0},       {-0.3239, 2.202},   {-1.119, 0.0},
    {-0.3396, 0.2604},  {0.2887, 3.359},    {-0.4806, 2.134},
    {0.1552, 1.08},     {-0.2893, 0.8238},  {-0.0684, 1.085},
    {-0.4195, 1.182},   {0.0335, 3.367},    {-0.3339, 0.7774},
    {-1.189, 0.0},      {0.1788, 3.135},    {-0.1526, 0.0},
    {0.1129, 0.2215},   {0.4833, 0.389},    {-1.326, 0.0},
    {-0.1188, 0.6865},  {0.4202, 1.108},    {0.6895, 5.853},
    {0.8456, 8.927},    {0.8857, 14.02},    {-2.996, 0.0},
    {0.8612, 6.92},     {0.6482, 7.591},    {-0.0024, 7.365},
    {0.6237, 6.691},    {-0.3808, 5.754},   {-0.0025, 0.0}};

bool in_hal(int z) {
  return z == 7 || z == 8 || z == 9 || z == 14 || z == 15 || z == 16 ||
         z == 17 || z == 35 || z == 53;
}
bool in_metals(int z) {
  static const std::set<int> S = {5,  10, 14, 18, 31, 32, 33,
                                  34, 36, 52, 54, 81, 82, 86};
  return S.count(z) > 0;
}
bool in_metals2(int z) {
  static const std::set<int> S = {26, 27, 28, 29, 30, 43, 45,
                                  46, 47, 48, 78, 79, 80};
  return S.count(z) > 0;
}

// 수소 분류마다 (세는 칸, 수소 logP 기여, 수소 MR 기여) 가 다르다
struct HSpec { int slot; double hl, hm; };
const HSpec H_HS   = {33, 0.1125, 1.112};      // HS
const HSpec H_C    = {29, 0.123, 1.057};       // H1 (탄소의 수소)
const HSpec H_H2   = {30, -0.2677, 1.395};     // H2
const HSpec H_OH   = {30, 0.1125, 1.112};      // 칸은 H2, 기여는 HS (2014 출력)
const HSpec H_H4   = {32, 0.298, 1.805};
const HSpec H_SOH  = {32, -0.2677, 1.805};     // O-S, nd<1
const HSpec H_SOH2 = {30, -0.2677, 1.805};     // O-S, nd>=1
const HSpec H_ON   = {31, 0.2142, 0.9627};     // O-N
const HSpec H_NONE = {-1, 0.0, 0.0};

struct Ty { int t; HSpec h; };

// 원자 하나의 문맥
struct Ctx {
  int i = 0, z = 0, fc = 0, deg = 0, nH = 0;
  int ns = 0, nd = 0, nt = 0, bosum = 0, arom = 0, n_arom_nbr = 0, junction = 0;
  std::vector<int> nb, bo;
};

std::map<int, Ctx> make_ctx(const Mol& m) {
  std::map<int, Ctx> X;
  for (int a : m.heavy()) {
    Ctx c;
    c.i = a;
    c.z = znum(m.els()[a]);
    c.fc = m.fcs()[a];
    c.nb = m.nbr(a);                    // 이미 오름차순
    c.deg = (int)c.nb.size();
    c.nH = m.nH(a);
    c.arom = m.arclass(a);
    for (int x : c.nb) {
      const int ord = m.order(a, x);
      c.bo.push_back(ord);
      if (ord == 1) c.ns++;
      else if (ord == 2) c.nd++;
      else if (ord == 3) c.nt++;
      c.bosum += is_arom_bond(m, a, x) ? 4 : ord;
      if (m.arclass(x) >= 1) c.n_arom_nbr++;  // 방향족 **이웃 수**
    }
    // `junction == 3` — 등급 1~5 고리 두 개 이상에 든 탄소 (축합 고리의 접합 탄소)
    if (c.z == 6) {
      int nr = 0;
      for (size_t ri = 0; ri < m.rings().size(); ri++) {
        const int cl = m.ringcls((int)ri);
        if (cl < 1 || cl > 5) continue;
        const auto& r = m.rings()[ri];
        if (std::find(r.begin(), r.end(), a) != r.end()) nr++;
      }
      if (nr >= 2) c.junction = 3;
    }
    X[a] = c;
  }
  return X;
}

// 비방향족 탄소
int c_aliph(const Ctx& a, const std::vector<const Ctx*>& N,
            const std::vector<int>& bos) {
  if (a.nt == 1) return a.fc == 0 ? 7 : 28;
  if (a.nd < 1) {
    if (a.fc < 0) return 28;
    if (a.deg < 1) return 1;
    int nC = 0, nHet = 0, nOther = 0, nAr = 0, nArC = 0, nArX = 0;
    for (const Ctx* x : N) {
      if (x->arom < 1) {
        if (x->z == 6) nC++;
        else if (in_hal(x->z)) nHet++;
        else nOther++;
      } else {
        nAr++;
        if (x->z == 6) nArC++;
        else nArX++;
      }
    }
    if (nAr < 1) {
      if (nOther >= 1) return 27;
      if (nHet == 0) return nC >= 3 ? 2 : 1;
      return a.deg > 2 ? 4 : 3;
    }
    if (a.deg == 1) {
      if (nArC == 1) return 8;
      return nArX >= 1 ? 27 : 9;
    }
    if (a.deg == 2) return (nHet > 0 || nArX > 0) ? 27 : 10;
    if (a.deg == 3) return (nHet > 0 || nArX > 0) ? 27 : 11;
    if (a.deg == 4) return (nHet > 0 || nArX > 0) ? 27 : 12;
    return -1;                                   // 아무 타입도 안 센다
  }
  if (a.deg < 1) return 28;
  int dC = 0, dHet = 0, other = 0, nAr = 0;
  for (size_t k = 0; k < N.size(); k++) {
    if (N[k]->arom < 1) {
      if (bos[k] == 2) {
        if (N[k]->z == 6) dC++;
        else dHet++;
      } else {
        other++;
      }
    } else {
      nAr++;
    }
  }
  if (dC == 2) return (dHet || nAr || other) ? 28 : 6;
  if (dC == 1) {
    if (dHet == 0) return (nAr == 1 || nAr == 2) ? 26 : 6;
    return dHet == 1 ? 5 : 28;
  }
  if (dC == 0 && dHet >= 1) return 5;
  return 28;
}

// 질소. 분류에 실패하면 48 (출력 태그 없는 칸) 이다
int nitrogen(const Ctx& a, const std::vector<const Ctx*>& N) {
  if (a.arom < 1) {
    if (a.fc == -1) return 47;
    if (a.fc == 0) {
      if (a.nt == 1) return 42;
      if (a.nd == 1) return a.deg == 1 ? 38 : 39;
      if (a.deg == 1) return a.n_arom_nbr < 1 ? 34 : 36;
      if (a.deg == 2) return a.n_arom_nbr < 1 ? 35 : 37;
      if (a.deg == 3) return a.n_arom_nbr < 1 ? 40 : 41;
      return 48;
    }
    if (a.fc == 1) {
      if (a.nt == 1) return 47;
      if (a.bosum != 4) return 43;
      if (a.nd == 2) {
        int nC = 0, nN = 0;
        for (const Ctx* x : N) {
          if (x->z == 6) nC++;
          if (x->z == 7) nN++;
        }
        if (a.deg > 0) {
          if (nN == 2) return 47;
          if (nC == 1 && nN == 1) return 46;
        }
        return 48;
      }
      if (a.n_arom_nbr > 0 && a.ns == 4) return 48;
      return 46;
    }
    return 48;
  }
  if (a.fc < 1) return a.fc == 0 ? 44 : 48;
  return 45;
}

// 산소. 타입과 수소 분류를 함께 정한다
Ty oxygen(const Mol& m, const Ctx& a, const std::vector<const Ctx*>& N) {
  if (a.deg == 0) return {a.fc == 0 ? 50 : 61, H_H2};
  if (a.deg != 1) {
    if (a.deg != 2) return {61, H_HS};
    if (a.arom >= 1) return {49, H_NONE};          // O1 방향족 에터
    int nAr = 0;
    for (size_t k = 0; k < N.size() && k < 2; k++)
      if (N[k]->arom >= 1) nAr++;
    if (nAr < 1) {
      if (a.ns != 2) return {61, H_NONE};
      return {51, H_NONE};                         // O3 지방족 에터
    }
    return {52, H_NONE};                           // O4 방향족 치환 에터
  }

  // deg == 1 · 이중결합 (카보닐 산소) — 수소가 없다
  if (a.nd == 1) {
    const Ctx* x = N[0];
    if (x->z == 6) {
      if (x->arom > 0) return {56, H_NONE};        // O8
      int n_oxo = 0, n_dbl = 0, n_c = 0, n_het = 0, n_no = 0, n_ar_c = 0,
          n_ar_het = 0;
      for (int y : m.nbr(x->i)) {
        const int zy = znum(m.els()[y]);
        const int boy = m.order(x->i, y);
        if (zy == 8 && boy == 2) {
          n_oxo++;
        } else if (m.arclass(y) < 1) {
          if (boy == 2) {
            n_dbl++;
          } else if (zy == 6) {
            n_c++;
          } else {
            n_het++;
            if (zy == 7 || zy == 8) n_no++;
          }
        } else if (zy == 6) {
          n_ar_c++;
        } else {
          n_ar_het++;
        }
      }
      if (n_oxo == 2) return {57, H_NONE};         // O9 (카복실·에스터)
      if (n_ar_het == 1) return {(n_ar_c == 1 || n_het != 1) ? 58 : 59, H_NONE};
      if (n_ar_het == 2) return {59, H_NONE};      // O11
      if (n_ar_c == 1 || n_ar_c == 2) return {58, H_NONE};  // O10
      if (n_dbl < 1) {
        if (n_het != 1) return {n_het == 2 ? 59 : 57, H_NONE};
        if (n_c == 1 || (n_c == 0 && n_no == 1)) return {57, H_NONE};
      }
      return {61, H_NONE};                         // OS
    }
    if (x->z == 7 || x->z == 8) return {53, H_NONE};          // O5
    if (x->z == 15 || x->z == 33 || x->z == 43 || x->z == 53)
      return {55, H_NONE};                                    // O7
    if (x->z == 16) return {54, H_NONE};                       // O6
    return {61, H_NONE};
  }

  // deg == 1 · 단일결합 중성 (하이드록실) — 전부 타입 O2
  if (a.fc != -1) {
    const Ctx* x = N[0];
    const int zx = x->z;
    if (zx == 6 && x->arom < 1) {
      if (x->nd > 0) {
        bool hit = false;
        for (int y : m.nbr(x->i)) {
          const int zy = znum(m.els()[y]);
          if ((zy == 6 || zy == 7 || zy == 8 || zy == 16) &&
              m.order(x->i, y) == 2) { hit = true; break; }
        }
        return {50, hit ? H_H4 : H_HS};
      }
      return {50, H_OH};                           // 칸은 H2, 기여는 HS
    }
    if (zx == 7) return {50, H_ON};
    if (zx == 16) return {50, x->nd < 1 ? H_SOH : H_SOH2};
    if (zx == 6 || zx == 5 || zx == 8 || zx == 14 || zx == 15 || zx == 29 ||
        zx == 33 || zx == 34 || zx == 50 || zx == 80)
      return {50, H_H2};                           // 방향족 C 포함
    return {50, H_HS};
  }

  // fc == -1 (알콕사이드·카복실레이트) — 수소 없음
  const int zx = N[0]->z;
  if (zx == 6) return {60, H_NONE};                // O12
  if (zx == 7) return {53, H_NONE};                // O5
  if (zx == 15 || zx == 16) return {54, H_NONE};   // P 도 S 와 같은 O6 이다
  return {61, H_NONE};                             // As·Tc·I 에 붙어도 OS
}

Ty atom_ty(const Mol& m, const std::map<int, Ctx>& X, const Ctx& a) {
  std::vector<const Ctx*> N;
  for (int x : a.nb) N.push_back(&X.at(x));
  const std::vector<int>& bos = a.bo;

  if (in_metals(a.z)) return {71, H_HS};                       // Me1
  if (in_metals2(a.z)) return {71, H_H2};    // 이 묶음도 Me1, 수소는 H2

  if (a.z == 6) {
    if (a.arom < 1) return {c_aliph(a, N, bos), H_C};
    if (a.n_arom_nbr == 3) return {a.junction == 3 ? 19 : 20, H_C};
    if (a.deg != 3) return {18, H_C};
    int k = 0;
    for (size_t j = 0; j < N.size() && j < 3; j++)
      if (N[j]->arom == 0) k = (int)j;           // 마지막 비방향족 이웃
    if (k >= (int)N.size()) k = 0;
    const Ctx* x = N[k];
    const bool order2 = bos[k] == 2;
    if (x->z == 6) return {order2 ? 25 : 21, H_C};
    if (x->z == 7) return {order2 ? 25 : 22, H_C};
    if (x->z == 8) return {order2 ? 25 : 23, H_C};
    if (x->z == 9) return {14, H_C};
    if (x->z == 16) return {24, H_C};
    if (x->z == 17) return {15, H_C};
    if (x->z == 35) return {16, H_C};
    if (x->z == 53) return {17, H_C};
    return {13, H_C};
  }

  // 질소의 수소는 H3 칸에 세지만 MR 기여는 H3 의 1.112 가 아니라 0.9627
  // ("N 에 붙은 O" 의 수소 값) 이다. 계수는 같고 SMR 자기상관만 달라지는데
  // 1.112 로 두면 2014 출력과 96 레코드가 어긋나고 0.9627 이면 전부 맞는다.
  if (a.z == 7) return {nitrogen(a, N), H_ON};
  if (a.z == 8) return oxygen(m, a, N);

  if (a.z == 9) return {(a.fc == 0 && a.deg != 0) ? 62 : 66, H_HS};
  if (a.z == 15) return {67, H_H2};
  if (a.z == 16) {
    if (a.arom < 1) {
      if (a.fc == 0) {
        if (a.nd > 0 && a.deg > 0) {
          int cnt = 0;
          for (size_t k = 0; k < N.size(); k++)
            if (N[k]->z != 6 && bos[k] == 2) cnt++;
          if (cnt > 0) return {69, H_H2};
        }
        return {68, H_H2};
      }
      return {69, H_H2};
    }
    return {70, H_H2};
  }
  if (a.z == 17) return {(a.fc != 0 || a.deg == 0) ? 66 : 63, H_HS};
  if (a.z == 35) return {(a.fc != 0 || a.deg == 0) ? 66 : 64, H_HS};
  if (a.z == 53) return {(a.fc != 0 || a.deg == 0) ? 66 : 65, H_HS};
  return {0, H_HS};
}

// VSA bin 경계 (왼쪽 닫힘)
const double LOGP_BINS[9] = {-0.4, -0.2, 0.0, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4};
const double MR_BINS[7] = {0.11, 0.26, 0.35, 0.39, 0.44, 0.485, 0.56};

int binof(double v, const double* e, int n) {
  int k = 0;
  while (k < n && v >= e[k]) k++;
  return k;
}

}  // namespace

SlogPContrib slogp_contributions(const Mol& m) {
  const auto X = make_ctx(m);
  SlogPContrib c;
  for (int i : m.heavy()) {
    const Ty ty = atom_ty(m, X, X.at(i));
    const double slp = ty.t >= 0 ? CONTRIB[ty.t][0] : 0.0;
    const double smr = ty.t >= 0 ? CONTRIB[ty.t][1] : 0.0;
    const bool hasH = m.nH(i) != 0;
    c.slp.push_back(slp);
    c.smr.push_back(smr);
    c.slph.push_back(hasH ? ty.h.hl : 0.0);
    c.smrh.push_back(hasH ? ty.h.hm : 0.0);
  }
  return c;
}

Desc slogp_descriptors(const Mol& m) {
  const auto X = make_ctx(m);
  // ---- 73 칸 계수 배열. 색인 48 은 출력 태그가 없는 "버려지는" 칸이다
  long long P[73] = {0};
  for (int i : m.heavy()) {
    const Ctx& a = X.at(i);
    const Ty ty = atom_ty(m, X, a);
    if (ty.t >= 0) P[ty.t]++;
    if (ty.h.slot >= 0 && a.nH) P[ty.h.slot] += a.nH;
  }
  Desc o;
  char nm[48];
  o.push_back({"SlogP_unknown", (double)P[0]});
  for (int k = 1; k <= 27; k++) {
    std::snprintf(nm, sizeof nm, "SlogP_C%d", k);
    o.push_back({nm, (double)P[k]});
  }
  o.push_back({"SlogP_CS", (double)P[28]});
  for (int k = 1; k <= 4; k++) {
    std::snprintf(nm, sizeof nm, "SlogP_H%d", k);
    o.push_back({nm, (double)P[28 + k]});
  }
  o.push_back({"SlogP_HS", (double)P[33]});
  for (int k = 1; k <= 14; k++) {
    std::snprintf(nm, sizeof nm, "SlogP_N%d", k);
    o.push_back({nm, (double)P[33 + k]});
  }
  o.push_back({"SlogP_NS", (double)P[40]});        // N7 과 같은 칸 (2014 출력)
  for (int k = 1; k <= 12; k++) {
    std::snprintf(nm, sizeof nm, "SlogP_O%d", k);
    o.push_back({nm, (double)P[48 + k]});
  }
  o.push_back({"SlogP_OS", (double)P[61]});
  const char* rest[] = {"SlogP_F",  "SlogP_Cl", "SlogP_Br", "SlogP_I",
                        "SlogP_Hal", "SlogP_P", "SlogP_S1", "SlogP_S2",
                        "SlogP_S3", "SlogP_Me1", "SlogP_Me2"};
  for (int k = 0; k < 11; k++) o.push_back({rest[k], (double)P[62 + k]});

  // ---- 자기상관 가중 두 벌
  //   SlogP = (slph + 5) * nH + slp + 5
  //   SMR   = nH * smrh + smr
  const SlogPContrib c = slogp_contributions(m);
  const auto D = heavy_dist(m);
  std::vector<double> wl, wm;
  for (size_t t = 0; t < m.heavy().size(); t++) {
    const int nH = m.nH(m.heavy()[t]);
    wl.push_back((c.slph[t] + 5.0) * nH + c.slp[t] + 5.0);
    wm.push_back(nH * c.smrh[t] + c.smr[t]);
  }
  const AutoCorr al = autocorr(wl, D);
  const AutoCorr am = autocorr(wm, D);
  for (int lag = 0; lag <= 10; lag++) {
    std::snprintf(nm, sizeof nm, "Auto_Moreau_Bruto_%02d_SlogP", lag);
    o.push_back({nm, al.tot[lag]});
    std::snprintf(nm, sizeof nm, "Auto_Moreau_Bruto_%02d_SlogP_average", lag);
    o.push_back({nm, al.avg[lag]});
    std::snprintf(nm, sizeof nm, "Auto_Moreau_Bruto_%02d_SMR", lag);
    o.push_back({nm, am.tot[lag]});
  }

  // ---- VSA 묶음. 수소 몫은 `nH * ar.h` = nH² × A_H 다. `ar.h` 가 이미
  //      nH × A_H 라 정상 공식이면 nH 를 곱하지 않지만, 2014 출력이 이 값이다
  const Areas ar = areas(m);
  double sv[10] = {0}, mv[8] = {0};
  for (size_t t = 0; t < m.heavy().size(); t++) {
    const int a = m.heavy()[t];
    sv[binof(c.slp[t], LOGP_BINS, 9)] += ar.a[a];
    mv[binof(c.smr[t], MR_BINS, 7)] += ar.a[a];
    if (m.nH(a)) {
      sv[binof(c.slph[t], LOGP_BINS, 9)] += m.nH(a) * ar.h[a];
      mv[binof(c.smrh[t], MR_BINS, 7)] += m.nH(a) * ar.h[a];
    }
  }
  for (int k = 0; k < 10; k++) {
    std::snprintf(nm, sizeof nm, "SlogP_VSA_bin%02d", k + 1);
    o.push_back({nm, sv[k]});
  }
  for (int k = 0; k < 8; k++) {
    std::snprintf(nm, sizeof nm, "SMR_VSA_bin%02d", k + 1);
    o.push_back({nm, mv[k]});
  }
  return o;
}

}  // namespace gsi
