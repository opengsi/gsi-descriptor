// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "comma2.h"

#include <cmath>
#include <cstdio>
#include <string>

#include "atomtype.h"
#include "autocorr2d.h"
#include "estate.h"
#include "slogp.h"
#include "tab3d.h"

namespace gsi {

namespace {
constexpr double OFF7 = 7.0;

// 가중 블록의 출력 순서
const char* const WN[8] = {"mass", "en", "pol", "vdw",
                           "charge", "Estate", "SlogP", "SMR"};
// 모멘트 칸의 출력 순서
const char* const CN[9] = {"mc", "cm", "cc", "cp", "cv",
                           "cn", "ce", "ch", "cr"};
// 가중이 제 것으로 삼는 중심 (그 칸만 중심을 빼지 않는다)
const int OWN[8] = {1, 5, 3, 4, 2, 6, 7, 8};

// 거리 태그 — 태그 이름과 **실제로 재는 중심 쌍**.
// `COMMA2_d_ce_cr` 은 이름과 달리 `|cr − ch|` 를 잰다. 2014 출력에는
// `cc_cr`·`ce_cr` 두 태그가 나오지 않아 거리가 31 개뿐이다.
struct DPair { const char* name; const char* a; const char* b; };
const DPair DP[33] = {
    {"cm_mc", "cm", "mc"}, {"cp_mc", "cp", "mc"}, {"cv_mc", "cv", "mc"},
    {"cn_mc", "cn", "mc"}, {"ch_mc", "ch", "mc"}, {"ch_cm", "ch", "cm"},
    {"ch_cp", "ch", "cp"}, {"ch_cv", "ch", "cv"}, {"ch_cn", "ch", "cn"},
    {"ce_ch", "ce", "ch"}, {"ce_cr", "cr", "ch"}, {"cc_ch", "cc", "ch"},
    {"ce_mc", "ce", "mc"}, {"cc_mc", "cc", "mc"}, {"cc_cm", "cc", "cm"},
    {"cc_cp", "cc", "cp"}, {"cc_cv", "cc", "cv"}, {"cc_cn", "cc", "cn"},
    {"cc_cr", "cc", "cr"}, {"cp_cm", "cp", "cm"}, {"cv_cm", "cv", "cm"},
    {"cn_cm", "cn", "cm"}, {"ce_cm", "ce", "cm"}, {"cr_cm", "cr", "cm"},
    {"cv_cp", "cv", "cp"}, {"cn_cp", "cn", "cp"}, {"ce_cp", "ce", "cp"},
    {"cr_cp", "cr", "cp"}, {"cn_cv", "cn", "cv"}, {"ce_cv", "ce", "cv"},
    {"cr_cv", "cr", "cv"}, {"ce_cn", "ce", "cn"}, {"cr_cn", "cr", "cn"}};

int cidx(const char* s) {
  for (int k = 0; k < 9; k++)
    if (std::string(CN[k]) == s) return k;
  return -1;
}

struct Rot {
  double lam[3];
  std::vector<Vec3> R;
};

// `c` 둘레의 가중 공분산을 대각화하고 회전 좌표를 돌려준다.
// `cproj` 를 주면 **투영만** 그 중심으로 한다 (SMR 전용 — 공분산은 SlogP
// 중심 둘레로 쌓는다).
Rot rotate(const Geom& g, const std::vector<double>& w, const Vec3& c,
           const Vec3* cproj) {
  const int n = g.n();
  double sw = 0.0;
  for (double x : w) sw += x;
  std::vector<std::vector<double>> S(3, std::vector<double>(3, 0.0));
  for (int i = 0; i < n; i++) {
    double d[3];
    for (int k = 0; k < 3; k++) d[k] = g.xyz()[i][k] - c[k];
    S[0][0] += d[0] * w[i] * d[0];
    S[1][1] += d[1] * w[i] * d[1];
    S[2][2] += d[2] * w[i] * d[2];
    S[0][1] += d[0] * w[i] * d[1];
    S[0][2] += d[0] * w[i] * d[2];
    S[1][2] += d[1] * w[i] * d[2];
  }
  S[1][0] = S[0][1];
  S[2][0] = S[0][2];
  S[1][2] = S[2][1] = 0.0;              // yz 항은 지운다 (머리 주석)
  for (int a = 0; a < 3; a++)
    for (int b = 0; b < 3; b++) S[a][b] /= sw;
  std::vector<std::vector<double>> V;
  jacobi_v(S, V);
  sort_diag(S, V, false);
  Rot r;
  for (int k = 0; k < 3; k++) r.lam[k] = S[k][k];
  const double c0[3] = {V[0][0], V[1][0], V[2][0]};
  const double c1[3] = {V[0][1], V[1][1], V[2][1]};
  const double c2[3] = {V[0][2], V[1][2], V[2][2]};
  const double cr[3] = {c0[1] * c1[2] - c0[2] * c1[1],
                        c0[2] * c1[0] - c0[0] * c1[2],
                        c0[0] * c1[1] - c0[1] * c1[0]};
  double dot = 0.0;
  for (int k = 0; k < 3; k++) dot += cr[k] * c2[k];
  const double sgn = dot >= 0.0 ? 1.0 : -1.0;
  const Vec3& cp = cproj ? *cproj : c;
  r.R.resize(n);
  for (int i = 0; i < n; i++) {
    double d[3];
    for (int k = 0; k < 3; k++) d[k] = g.xyz()[i][k] - cp[k];
    for (int k = 0; k < 3; k++) {
      double s = 0.0;
      for (int t = 0; t < 3; t++) s += d[t] * V[t][k];
      r.R[i][k] = s;
    }
    r.R[i][2] *= sgn;
  }
  return r;
}
}  // namespace

Desc comma2_descriptors(const Mol& m, const Geom& g) {
  const int n = g.n();
  const auto tc = atom_types(m);
  const auto es = estate(m);
  const auto pol = polarizability_weights(m, tc);
  const auto sc = slogp_contributions(m);
  const auto q = charges3d(g, m);

  // 중심용 가중(+7 포함) 과 모멘트용 가중(생값)
  std::vector<double> wc[8], wm[8];
  const double* tb[3] = {MASS3D, EN3D, VDW3D};
  const int ti[3] = {0, 1, 3};          // mass en vdw 의 자리
  for (int s = 0; s < 3; s++) {
    std::vector<double> v(n);
    for (int i = 0; i < n; i++) v[i] = tab3d(tb[s], g.z()[i]);
    wc[ti[s]] = wm[ti[s]] = v;
  }
  wc[2] = wm[2] = hweights(g, pol, pol, H_POL);
  auto raw_est = hweights(g, es.S, es.HE);
  std::vector<double> raw_q(n);
  for (int i = 0; i < n; i++) raw_q[i] = std::isnan(q[i]) ? 0.0 : q[i];
  auto raw_slp = hweights(g, sc.slp, sc.slph);
  auto raw_smr = hweights(g, sc.smr, sc.smrh);
  const std::vector<double>* raws[4] = {&raw_q, &raw_est, &raw_slp, &raw_smr};
  const int ri[4] = {4, 5, 6, 7};
  for (int s = 0; s < 4; s++) {
    wm[ri[s]] = *raws[s];
    std::vector<double> v = *raws[s];
    for (double& x : v) x += OFF7;      // 중심·회전에만 `+7.0` 이 붙는다
    wc[ri[s]] = v;
  }
  // SMR 블록의 분모는 중원자가 SlogP, 수소가 SMR 이다 — 2014 출력과 맞는 쪽
  const auto smr_div = hweights(g, sc.slp, sc.smrh);

  auto wcent = [&](const std::vector<double>& v) {
    double s = 0.0;
    for (double x : v) s += x;
    Vec3 c = {0.0, 0.0, 0.0};
    for (int i = 0; i < n; i++)
      for (int k = 0; k < 3; k++) c[k] += v[i] * g.xyz()[i][k];
    for (int k = 0; k < 3; k++) c[k] /= s;
    return c;
  };
  Vec3 cen[9];
  cen[0] = g.centroid();                       // mc
  cen[1] = wcent(wc[0]);                       // cm  질량
  cen[2] = wcent(wc[4]);                       // cc  전하
  cen[3] = wcent(wc[2]);                       // cp  편극률
  cen[4] = wcent(wc[3]);                       // cv  vdW
  cen[5] = wcent(wc[1]);                       // cn  전기음성도
  cen[6] = wcent(wc[5]);                       // ce  E-state
  cen[7] = wcent(wc[6]);                       // ch  SlogP
  cen[8] = wcent(wc[7]);                       // cr  SMR
  const Vec3 ZERO = {0.0, 0.0, 0.0};

  Desc o;
  char nm[64];
  for (int t = 0; t < 8; t++) {
    // SMR 회전은 공분산 중심이 **SlogP 중심**이다
    const bool smr = (t == 7);
    const Rot r = rotate(g, wc[t], smr ? cen[7] : cen[OWN[t]],
                         smr ? &cen[OWN[t]] : nullptr);
    const auto& wv = wm[t];
    // 전하 가중은 `Σw` 로 나누지 않는다
    double sw = 0.0;
    if (t != 4) {
      const auto& dv = smr ? smr_div : wv;
      for (double x : dv) sw += x;
    } else {
      sw = 1.0;
    }
    auto moment = [&](const Vec3& K, double* out3) {
      double qx = 0.0, qy = 0.0, qz = 0.0;
      for (int i = 0; i < n; i++) {
        const double dx = r.R[i][0] - K[0];
        const double dy = r.R[i][1] - K[1];
        const double dz = r.R[i][2] - K[2];
        qx += (dy * dy + dz * dz) * wv[i];
        qy += (dx * dx + dz * dz) * wv[i];
        qz += (dx * dx + dy * dy) * wv[i];
      }
      out3[0] = qx / sw;
      out3[1] = qy / sw;
      out3[2] = qz / sw;
    };
    if (t != 7) {                      // SMR 의 O 세 개는 재현 불가
      for (int k = 0; k < 3; k++) {
        std::snprintf(nm, sizeof nm, "COMMA2_O%d_%s", k + 1, WN[t]);
        o.push_back({nm, r.lam[2 - k]});
      }
    }
    // **질량 가중에서만** vdW 칸이 따로 없다. 두 중심의 모멘트를 더해
    // `Σw` 로 두 번 나누고, `cv`·`cn` 둘 다 그 값을 찍는다
    double mix[3] = {0.0, 0.0, 0.0};
    if (t == 0) {
      double a[3], b[3];
      moment(cen[4], a);
      moment(cen[5], b);                       // cn 칸 = 전기음성도 중심
      for (int k = 0; k < 3; k++) mix[k] = (a[k] + b[k]) / sw;
    }
    static const char* const AX[3] = {"Qxx", "Qyy", "Qzz"};
    for (int c = 0; c < 9; c++) {
      if (t == 7 && c == 8) continue;          // SMR × cr 은 재현 불가
      double v3[3];
      if (t == 0 && (c == 4 || c == 5)) {
        for (int k = 0; k < 3; k++) v3[k] = mix[k];
      } else {
        moment(c == OWN[t] ? ZERO : cen[c], v3);
      }
      for (int k = 0; k < 3; k++) {
        std::snprintf(nm, sizeof nm, "COMMA2_%s_%s_%s", AX[k], WN[t], CN[c]);
        o.push_back({nm, v3[k]});
      }
    }
  }
  for (const auto& d : DP) {
    const Vec3& A = cen[cidx(d.a)];
    const Vec3& B = cen[cidx(d.b)];
    double s = 0.0;
    for (int k = 0; k < 3; k++) s += (A[k] - B[k]) * (A[k] - B[k]);
    std::snprintf(nm, sizeof nm, "COMMA2_d_%s", d.name);
    o.push_back({nm, std::sqrt(s)});
  }
  return o;
}

}  // namespace gsi
