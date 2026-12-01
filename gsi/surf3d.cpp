// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "surf3d.h"

#include <cmath>

#include "geom3dd.h"
#include "tab3d.h"

namespace gsi {

namespace {
constexpr double PROBE = 1.4;            // 용매 탐침 반지름
constexpr int DENS = 3;                  // Å 당 격자점 수
constexpr double SHELL = 0.15;           // 껍질 두께
constexpr double PAD = PROBE + 2.5;      // 격자 시작 오프셋
constexpr double BOXADD = PROBE * 2.0 + 5.0;
constexpr double VDW_A = 0.1238, VDW_B = -1.8341;
constexpr double SA_A = 0.1236, SA_B = -0.8411;
constexpr double V_UNIT = 0.069475655;
constexpr double FOURPI = 12.566370614359172;

double ovality(double surface, double volume) {
  const double r2 =
      volume > 0.0 ? std::pow((volume * 3.0) / FOURPI, 2.0 / 3.0) : 0.0;
  return div0(surface, r2 * FOURPI);
}

// (개수, 합, 제곱합) -> (면적, 평균, 분산). 연산 순서가 마지막 자리를
// 바꾸므로 이 순서를 지킨다
void stat(double cnt, double tot, double sq, double A, double B, double* area,
          double* ave, double* var) {
  *ave = *var = 0.0;
  if (cnt != 0.0) {
    *ave = tot / cnt;
    *var = sq / cnt - *ave * *ave;
  }
  *area = cnt != 0.0 ? cnt * A + B : 0.0;
}
}  // namespace

Desc surf3d_descriptors(const Mol& m, const Geom& g) {
  const int n = g.n();
  const Principal P = principal3d(g);
  const auto q = charges3d(g, m);

  std::vector<double> a1(n), a2(n), a3(n), rad(n), sar(n), qv(n);
  for (int i = 0; i < n; i++) {
    a1[i] = P.ax[i][0];
    a2[i] = P.ax[i][1];
    a3[i] = P.ax[i][2];
    rad[i] = tab3d(VDW3D, g.z()[i]);
    sar[i] = rad[i] + PROBE;
    qv[i] = std::isnan(q[i]) ? 0.0 : q[i];
  }
  double lo[3], hi[3], box[3];
  int npt[3];
  const std::vector<double>* ax[3] = {&a1, &a2, &a3};
  for (int k = 0; k < 3; k++) {
    lo[k] = hi[k] = (*ax[k])[0];
    for (int i = 1; i < n; i++) {
      lo[k] = std::min(lo[k], (*ax[k])[i]);
      hi[k] = std::max(hi[k], (*ax[k])[i]);
    }
    box[k] = (hi[k] - lo[k]) + BOXADD;
    const double b = box[k] * DENS;
    npt[k] = b > 0.0 ? (int)std::ceil(b) : 0;
  }

  long long nvol = 0, nsa = 0, nsurf = 0, nsasurf = 0;
  long long nxy = 0, nyz = 0, nxz = 0;
  double cp = 0, cn = 0, sp = 0, sn = 0, qp = 0, qn = 0;
  double cp2 = 0, cn2 = 0, sp2 = 0, sn2 = 0, qp2 = 0, qn2 = 0;
  double vmax = 0.0, vmin = 0.0, vmax2 = 0.0, vmin2 = 0.0;

  for (int i = 0; i < npt[0]; i++) {
    const double px = (lo[0] - PAD) + (double)i / DENS;
    for (int j = 0; j < npt[1]; j++) {
      const double py = (lo[1] - PAD) + (double)j / DENS;
      for (int k = 0; k < npt[2]; k++) {
        const double pz = (lo[2] - PAD) + (double)k / DENS;
        double pot = 0.0;
        bool inv = false, ins = false, sxy = false, syz = false, sxz = false;
        int onv = 0, invd = 0, ons = 0, insd = 0;
        for (int t = 0; t < n; t++) {
          const double dx = px - a1[t], dy = py - a2[t], dz = pz - a3[t];
          const double y2 = dy * dy, z2 = dz * dz;
          const double d = std::sqrt(z2 + dx * dx + y2);
          const double r = rad[t], R = sar[t];
          pot += qv[t] / (d * V_UNIT);
          if (d < r) inv = true;
          if (d < R) ins = true;
          if (d < r + SHELL && r - SHELL < d) onv++;
          if (d < r - SHELL) invd++;
          if (d < R + SHELL && R - SHELL < d) ons++;
          if (d < R - SHELL) insd++;
          if (std::sqrt(dx * dx + y2) < r) sxy = true;
          if (std::sqrt(z2 + y2) < r) syz = true;
          if (std::sqrt(dx * dx + z2) < r) sxz = true;
        }
        if (inv) nvol++;
        if (ins) nsa++;
        if (onv > 0 && invd == 0) {
          nsurf++;
          if (pot > 0.0) {
            cp += 1.0;
            sp += pot;
            qp += pot * pot;
          } else if (pot < 0.0) {
            cn += 1.0;
            sn += pot;
            qn += pot * pot;
          }
          if (pot != 0.0) {
            if (pot > vmax) vmax = pot;
            if (pot < vmin) vmin = pot;
          }
        }
        if (ons > 0 && insd == 0) {
          nsasurf++;
          if (pot > 0.0) {
            cp2 += 1.0;
            sp2 += pot;
            qp2 += pot * pot;
          } else if (pot < 0.0) {
            cn2 += 1.0;
            sn2 += pot;
            qn2 += pot * pot;
          }
          if (pot != 0.0) {
            if (pot > vmax2) vmax2 = pot;
            if (pot < vmin2) vmin2 = pot;
          }
        }
        if (sxy) nxy++;
        if (syz) nyz++;
        if (sxz) nxz++;
      }
    }
  }

  const double d3 = (double)(DENS * DENS * DENS);
  const double vdw_vol = (double)nvol / d3;
  const double sa_vol = (double)nsa / d3;
  const double vdw_surf = (double)nsurf * VDW_A + VDW_B;
  const double sa_surf = (double)nsasurf * SA_A + SA_B;
  const double sh_xy = div0((double)nxy, box[2] * d3);
  const double sh_yz = div0((double)nyz, box[0] * d3);
  const double sh_xz = div0((double)nxz, box[1] * d3);
  const double ext[3] = {hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]};

  double av_p, ave_p, var_p, av_n, ave_n, var_n;
  double as_p, aves_p, vars_p, as_n, aves_n, vars_n;
  stat(cp, sp, qp, VDW_A, VDW_B, &av_p, &ave_p, &var_p);
  stat(cn, sn, qn, VDW_A, VDW_B, &av_n, &ave_n, &var_n);
  stat(cp2, sp2, qp2, SA_A, SA_B, &as_p, &aves_p, &vars_p);
  stat(cn2, sn2, qn2, SA_A, SA_B, &as_n, &aves_n, &vars_n);

  // 분자량은 하위 32비트가 지워진 값이다 (`molecular_weight` 참고)
  const double mw = molecular_weight(m);

  Desc o;
  o.push_back({"3D_VDW_volume", vdw_vol});
  o.push_back({"3D_SA_volume", sa_vol});
  o.push_back({"3D_VDW_surface", vdw_surf});
  o.push_back({"3D_SA_surface", sa_surf});
  o.push_back({"Ovality_VDW", ovality(vdw_surf, vdw_vol)});
  o.push_back({"Ovality_SA", ovality(sa_surf, sa_vol)});
  o.push_back({"Mass_density", div0(mw, vdw_surf)});
  o.push_back({"Shadow_XY", sh_xy});
  o.push_back({"Shadow_YZ", sh_yz});
  o.push_back({"Shadow_XZ", sh_xz});
  o.push_back({"Relative_shadow_XY", div0(sh_xy, ext[1] * ext[0])});
  o.push_back({"Relative_shadow_YZ", div0(sh_yz, ext[2] * ext[1])});
  o.push_back({"Relative_shadow_XZ", div0(sh_xz, ext[2] * ext[0])});
  o.push_back({"VDW_surface_over_Vs_pos", av_p});
  o.push_back({"VDW_surface_over_Vs_neg", av_n});
  o.push_back({"SA_surface_over_Vs_pos", as_p});
  o.push_back({"SA_surface_over_Vs_neg", as_n});
  o.push_back({"Vs_pos_ave_VDW_surface", ave_p});
  o.push_back({"Vs_neg_ave_VDW_surface", ave_n});
  o.push_back({"Vs_pos_ave_SA_surface", aves_p});
  o.push_back({"Vs_neg_ave_SA_surface", aves_n});
  o.push_back({"Variance_pos_Vs_VDW_surface", var_p});
  o.push_back({"Variance_neg_Vs_VDW_surface", var_n});
  o.push_back({"Variance_all_Vs_VDW_surface", var_n + var_p});
  o.push_back({"Variance_pos_Vs_SA_surface", vars_p});
  o.push_back({"Variance_neg_Vs_SA_surface", vars_n});
  o.push_back({"Variance_all_Vs_SA_surface", vars_n + vars_p});
  o.push_back({"Balance_parameter_VDW_surface",
               div0(var_n * var_p, (var_n + var_p) * (var_n + var_p))});
  o.push_back({"Balance_parameter_SA_surface",
               div0(vars_n * vars_p, (vars_n + vars_p) * (vars_n + vars_p))});
  o.push_back({"Vs_max_VDW_surface", vmax});
  o.push_back({"Vs_min_VDW_surface", vmin});
  o.push_back({"Vs_max_SA_surface", vmax2});
  o.push_back({"Vs_min_SA_surface", vmin2});
  return o;
}

}  // namespace gsi
