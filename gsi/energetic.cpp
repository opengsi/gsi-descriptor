// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "energetic.h"

#include <cmath>
#include <vector>

#include "alogp98.h"
#include "charge.h"
#include "estate.h"
#include "mpeoe.h"
#include "mpeoe2.h"
#include "vsa.h"

namespace gsi {

namespace {

double get(const std::map<std::string, double>& c, const char* k) {
  auto it = c.find(k);
  return it == c.end() ? 0.0 : it->second;
}

// 신경망 가중치 40개(= 입력 5개 x 은닉 8노드), 은닉 치우침 8개, 출력층
// 가중치 8개와 치우침, 입력 정규화 (평균, 폭) 다섯 쌍.
const double NN_W[5][8] = {
    // 입력 1 — Auto_Moran_01_VDW_radius
    {-22.4453453677, 2.6249708172, 3.0399081975, 3.0493234636,
     -0.6660744654, 3.0381027225, 3.3704069058, 3.0467705896},
    // 입력 2 — 두 번째 전하의 Geary c(2)
    {1.4020648669, 0.4378796656, -0.3797050227, -0.9002166545,
     -0.268008136, -0.3591569702, 0.4380754017, -0.3863275392},
    // 입력 3 — No_hydrazone_groups
    {-19.9737254717, -3.2371616632, -0.5933349813, -5.1383193988,
     -7.2107153069, -0.5769386069, -0.9692287476, -0.5825527919},
    // 입력 4 — Oxygen_balance_OB100
    {-1.7037371551, -3.9634416457, 0.9693239278, 0.9665561543,
     -6.6031644858, 0.9660029036, -4.194118931, 0.9585093887},
    // 입력 5 — 두 번째 전하 가중 수용자 면적 합 / No_H_bond_acceptors
    {20.6326974064, 0.0553806012, -6.0763151885, -6.068682011,
     -2.7287142101, -6.0716639362, -2.8488756024, -6.0734061641}};
const double NN_B[8] = {-0.1320700802, 1.1635502863, -0.009360969,
                        -0.0017257276, 4.5286897547, -0.0099395999,
                        1.1890743419, 0.0008979893};
const double NN_OUT_B = 0.004724456;
const double NN_OUT[8] = {-1.3870699004, 1.0327132364, -0.6378965606,
                          -0.6332744254, 1.0775194779, -0.636462801,
                          1.0340150097, -0.6364786706};
const double NN_NORM[5][2] = {{0.262311, 1.039537},
                              {0.285304, 0.883662},
                              {0.0, 4.0},
                              {-3.763423, 7.860519999999999},
                              {-5.993507, 3.0258480000000003}};

}  // namespace

Desc energetic_descriptors(const Mol& m, const TypeCodes& tc,
                           const IonCtx& ic,
                           const std::map<std::string, double>& c) {
  // ---- N=N 과 C=O 결합 수. 둘 다 이중결합만 센다
  long long nn = 0, co = 0;
  for (const auto& e : m.bonds()) {
    if (m.order(e.first, e.second) != 2) continue;
    const int za = znum(m.els()[e.first]), zb = znum(m.els()[e.second]);
    if (za == 7 && zb == 7) nn++;
    else if ((za == 6 && zb == 8) || (za == 8 && zb == 6)) co++;
  }
  const double ob100 = get(c, "Oxygen_balance_OB100");

  // ---- 공통 입력
  const auto D = heavy_dist(m);
  const Areas ar = areas(m);
  const Charges q1 = mpeoe(mpeoe_build(m, tc));
  const Charges2 q2 = mpeoe2(m, tc);
  const auto w98 = alogp98_atom_weights(m, tc);
  const double nacc = get(c, "No_H_bond_acceptors");

  // 수용자(`hb_code in (2,3)`) 에 대한 면적 합 세 개.
  //   `acc_area` = 면적 합, `acc_qarea1` = MPEOE 전하가중 면적 합,
  //   `acc_qarea2` = **두 번째 전하** 가중 면적 합
  double acc_area = 0.0, acc_qarea1 = 0.0, acc_qarea2 = 0.0;
  for (size_t t = 0; t < m.heavy().size(); t++) {
    const int i = m.heavy()[t];
    const int hb = hb_code(m, i, tc, ic);
    if (hb != 2 && hb != 3) continue;
    acc_area += ar.a[i];
    acc_qarea1 += q1.q[t] * ar.a[i];
    acc_qarea2 += q2.q[t] * ar.a[i];
  }

  // ---- PLS. 괄호 순서가 마지막 자리를 바꾸므로 그대로 지킨다
  double v = (((((((co * 0.157031939921194
                    - nn * 0.984799195076768)
                   + (get(c, "No_ester_groups") +
                      get(c, "No_carboxylic_acid_groups")) *
                         0.068994051627138)
                  - get(c, "No_NO2_Csp2") * 0.0102061959921126)
                 - get(c, "No_NO2_Csp3") * 0.061189707928163)
                - get(c, "No_NO2_N") * 0.233409094469287)
               - get(c, "No_NO2_O") * 0.0138822058824385)
              + get(c, "No_NH2") * 0.0418751468486989 +
              get(c, "No_OH") * 0.0964250520232698);
  const double pls =
      (v - ob100 * 0.390362453185075) * 0.474149553409025 + 1.73498207915512;

  // ---- MLR. 식 순서를 그대로 지킨다
  //   첫 입력 = AlogP98 기여 가중치의 Geary c(2) (태그 없음)
  const double g98 = moran_geary(w98, D).geary[2];
  double mlr = g98 * 1.020307 + 8.544526;
  mlr = mlr - get(c, "Auto_Moran_03_VDW_radius") * 0.231979;
  mlr = get(c, "E_state_SssNH") * 0.104314 + mlr;
  mlr = mlr - get(c, "Narumi_HTI") * 3.300345;
  mlr = mlr - ob100 * 0.13499;
  mlr = get(c, "Ring_degree_distance_index") * 0.226762 + mlr;
  if (nacc != 0) {
    mlr = mlr - (acc_area * 0.243815) / nacc;
    mlr = mlr - (acc_qarea1 * 0.294431) / nacc;
  }

  // ---- NN
  //   둘째 입력 = 두 번째 전하의 Geary c(2) (태그 없음)
  double x[5] = {get(c, "Auto_Moran_01_VDW_radius"),
                 moran_geary(q2.q, D).geary[2],
                 get(c, "No_hydrazone_groups"),
                 ob100,
                 nacc ? acc_qarea2 / nacc : 0.0};
  for (int k = 0; k < 5; k++) x[k] = (x[k] - NN_NORM[k][0]) / NN_NORM[k][1];
  double z = NN_OUT_B;
  for (int h = 0; h < 8; h++) {
    double s = x[0] * NN_W[0][h] + NN_B[h];
    for (int k = 1; k < 5; k++) s += x[k] * NN_W[k][h];
    z += NN_OUT[h] * (1.0 / (std::exp(-s) + 1.0));
  }
  const double sig = 1.0 / (std::exp(-z) + 1.0);
  const double nnv = ((sig - 0.1) * 1.7269999999999999) / 0.8 + 0.778;

  const double con = (pls + mlr + nnv) / 3.0;
  Desc o;
  o.push_back({"Cal_logH50_PLS", pls});
  o.push_back({"Cal_logH50_MLR", mlr});
  o.push_back({"Cal_logH50_NN", nnv});
  o.push_back({"Cal_logH50_consensus", con});
  o.push_back({"Cal_H50_consensus", std::pow(10.0, con)});
  return o;
}

}  // namespace gsi
