// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "whim3d.h"

#include <cmath>
#include <cstdio>

#include "atomtype.h"
#include "autocorr2d.h"
#include "estate.h"
#include "mpeoe.h"
#include "slogp.h"
#include "tab3d.h"

namespace gsi {

namespace {
constexpr double H_POL_W = 0.2501616031027796;   // 0.387 / 1.547
constexpr double POL_C = 1.547;                  // 탄소 편극률
constexpr double SYM_TOL = 0.015;
constexpr double OFF7 = 7.0;

// 출력 순서
const char* const WN[9] = {"Un", "Mass", "En", "Pol", "Vdw",
                           "Estate", "Charge", "SlogP", "SMR"};

struct Res {
  double lam[3], gam[3], eta[3], kappa;
};

Res one(const Geom& g, const std::vector<double>& w,
        const std::vector<double>& raw, bool w4) {
  const int n = g.n();
  const Vec3 com = g.centroid();
  double sw = 0.0;
  for (double x : raw) sw += x;
  std::vector<std::vector<double>> S(3, std::vector<double>(3, 0.0));
  for (int i = 0; i < n; i++) {
    double d[3];
    for (int k = 0; k < 3; k++) d[k] = g.xyz()[i][k] - com[k];
    S[0][0] += w[i] * d[0] * d[0];
    S[1][1] += w[i] * d[1] * d[1];
    S[2][2] += w[i] * d[2] * d[2];
    S[0][1] += w[i] * d[1] * d[0];
    S[0][2] += w[i] * d[2] * d[0];
    S[1][2] += w[i] * d[2] * d[1];
  }
  S[1][0] = S[0][1];
  S[2][0] = S[0][2];
  S[1][2] = S[2][1] = 0.0;              // yz 항은 지운다 (머리 주석)
  for (int a = 0; a < 3; a++)
    for (int b = 0; b < 3; b++) S[a][b] /= sw;
  std::vector<std::vector<double>> V;
  jacobi_v(S, V);
  sort_diag(S, V, false);
  Res r;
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
  // 투영은 **세 좌표 모두에서 `com[0]` 을 뺀다** — 2014 출력과 맞는 쪽
  std::vector<std::array<double, 3>> ax(n);
  for (int i = 0; i < n; i++) {
    double d[3];
    for (int k = 0; k < 3; k++) d[k] = g.xyz()[i][k] - com[0];
    for (int k = 0; k < 3; k++) {
      double s = 0.0;
      for (int t = 0; t < 3; t++) s += d[t] * V[t][k];
      ax[i][k] = s;
    }
    ax[i][2] *= sgn;
  }
  for (int k = 0; k < 3; k++) {
    double q4 = 0.0;
    for (int i = 0; i < n; i++) {
      const double a = ax[i][k];
      q4 += (w4 ? raw[i] : 1.0) * a * a * a * a;
    }
    r.eta[k] = div0(r.lam[k] * r.lam[k] * sw, q4);
  }
  const double tot = r.lam[0] + r.lam[1] + r.lam[2];
  r.kappa = 0.0;
  for (int k = 0; k < 3; k++)
    r.kappa += std::fabs(div0(r.lam[k], tot) - 1.0 / 3.0);
  r.kappa *= 0.75;
  const double LOG2 = std::log(2.0);
  for (int k = 0; k < 3; k++) {
    double mean = 0.0;
    for (int i = 0; i < n; i++) mean += ax[i][k];
    mean /= (double)n;
    int ns = 0;
    for (int i = 0; i < n; i++) {
      const double t = ax[i][k];
      for (int j = 0; j < n; j++) {
        const double c = mean * 2.0 - ax[j][k];
        if (c - SYM_TOL < t && t < c + SYM_TOL) {
          ns++;
          break;
        }
      }
    }
    const double nn = (double)n;
    if (ns == 0) {
      r.gam[k] = 1.0 / (std::log(nn) / LOG2 + 1.0);
    } else {
      const double inf = (std::log(ns / nn) * ns) / (nn * LOG2) -
                         (std::log(nn) / (nn * LOG2)) * (nn - ns);
      r.gam[k] = 1.0 / (1.0 - inf);
    }
  }
  return r;
}
}  // namespace

Desc whim3d_descriptors(const Mol& m, const Geom& g) {
  const auto tc = atom_types(m);
  const auto es = estate(m);
  const auto pol = polarizability_weights(m, tc);
  const auto sc = slogp_contributions(m);
  const auto q = charges3d(g, m);

  std::vector<double> wn[9], rw[9];
  // 공분산 분자는 탄소로 정규화하고 **분모는 생값의 합**이다
  const double* tb[3] = {MASS3D, EN3D, VDW3D};
  const int ti[3] = {1, 2, 4};          // Mass En Vdw 의 자리
  for (int s = 0; s < 3; s++) {
    std::vector<double> raw(g.n()), nor(g.n());
    for (int i = 0; i < g.n(); i++) {
      raw[i] = tab3d(tb[s], g.z()[i]);
      nor[i] = raw[i] / tb[s][6];
    }
    wn[ti[s]] = nor;
    rw[ti[s]] = raw;
  }
  wn[0] = rw[0] = std::vector<double>(g.n(), 1.0);
  {
    const auto praw = hweights(g, pol, pol, H_POL);
    std::vector<double> nor(g.n());
    for (int i = 0; i < g.n(); i++) nor[i] = praw[i] / POL_C;
    wn[3] = nor;
    rw[3] = praw;
  }
  auto plus7 = [&](std::vector<double> v) {
    for (double& x : v) x += OFF7;
    return v;
  };
  wn[5] = rw[5] = plus7(hweights(g, es.S, es.HE));
  {
    std::vector<double> v(g.n());
    for (int i = 0; i < g.n(); i++)
      v[i] = (std::isnan(q[i]) ? 0.0 : q[i]) + OFF7;
    wn[6] = rw[6] = v;
  }
  wn[7] = rw[7] = plus7(hweights(g, sc.slp, sc.slph));
  wn[8] = rw[8] = plus7(hweights(g, sc.smr, sc.smrh));

  Desc o;
  char nm[64];
  for (int t = 0; t < 9; t++) {
    const Res r = one(g, wn[t], rw[t], t == 4);
    for (int k = 0; k < 3; k++) {
      std::snprintf(nm, sizeof nm, "WHIM_%ddWSYM_%s", k + 1, WN[t]);
      // `3dWSYM_En` 만 2축 값을 찍는다 — 2014 출력이 그렇다
      o.push_back({nm, (t == 2 && k == 2) ? r.gam[1] : r.gam[k]});
    }
    std::snprintf(nm, sizeof nm, "WHIM_gWSYM_G_%s", WN[t]);
    o.push_back({nm, std::pow(r.gam[1] * r.gam[0] * r.gam[2], 1.0 / 3.0)});
    if (t >= 7) continue;        // SlogP·SMR 은 여기까지 — 나머지는 재현 불가
    const double tot = r.lam[0] + r.lam[1] + r.lam[2];
    for (int k = 0; k < 3; k++) {
      std::snprintf(nm, sizeof nm, "WHIM_%ddWSIZ_%s", k + 1, WN[t]);
      o.push_back({nm, r.lam[k]});
      std::snprintf(nm, sizeof nm, "WHIM_%ddWSHA_%s", k + 1, WN[t]);
      o.push_back({nm, div0(r.lam[k], tot)});
      std::snprintf(nm, sizeof nm, "WHIM_%ddWDEN_%s", k + 1, WN[t]);
      o.push_back({nm, r.eta[k]});
    }
    const double A = r.lam[2] * r.lam[0] + r.lam[1] * r.lam[0] +
                     r.lam[2] * r.lam[1];
    std::snprintf(nm, sizeof nm, "WHIM_gWSIZ_T_%s", WN[t]);
    o.push_back({nm, tot});
    std::snprintf(nm, sizeof nm, "WHIM_gWSIZ_A_%s", WN[t]);
    o.push_back({nm, A});
    std::snprintf(nm, sizeof nm, "WHIM_gWSIZ_V_%s", WN[t]);
    o.push_back({nm, tot + A + r.lam[0] * r.lam[1] * r.lam[2]});
    std::snprintf(nm, sizeof nm, "WHIM_gWSHA_K_%s", WN[t]);
    o.push_back({nm, r.kappa});
    std::snprintf(nm, sizeof nm, "WHIM_gWDEN_D_%s", WN[t]);
    o.push_back({nm, r.eta[0] + r.eta[1] + r.eta[2]});
  }
  return o;
}

}  // namespace gsi
