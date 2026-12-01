// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "rdf3d.h"

#include <cmath>
#include <cstdio>

#include "atomtype.h"

namespace gsi {

namespace {
constexpr double RMIN = 1.0, RSTEP = 0.5, BETA = 100.0;
constexpr int NR = 31;          // (int)((max - min) / step) + 1

// 파마코포어 타입 여섯. CATS 와 같은 것이다
//   Hyd `hydrophobic_code in {1,2}`   Aro `arclass > 0 || auxclass == 1`
//   Don `hb_code in {1,3}`            Acc `hb_code in {2,3}`
//   Pos `ic.code` 홀수                Neg `ic.code` 0 아닌 짝수
const char* const TYPES[6] = {"Hyd", "Aro", "Don", "Acc", "Pos", "Neg"};

unsigned type_bits(const Mol& m, int a, const TypeCodes& tc,
                   const IonCtx& ic) {
  unsigned b = 0;
  if (m.arclass(a) >= 1 || m.auxclass(a) == 1) b |= 1u << 1;
  const int hb = hb_code(m, a, tc, ic);
  if (hb == 1 || hb == 3) b |= 1u << 2;
  if (hb == 2 || hb == 3) b |= 1u << 3;
  const int hy = hydrophobic_code(m, a, tc, ic);
  if (hy == 1 || hy == 2) b |= 1u << 0;
  const int code = ic.code[a];
  if (code) b |= 1u << ((code % 2 != 0) ? 4 : 5);
  return b;
}
}  // namespace

Desc rdf3d_descriptors(const Mol& m, const Geom& g) {
  const W3D w = weights3d(g, m);
  const auto& hv = g.heavy();
  const int nh = (int)hv.size();
  double R[NR];
  for (int k = 0; k < NR; k++) R[k] = RMIN + RSTEP * k;
  Desc out;
  char nm[64];
  for (int t = 0; t < 7; t++) {
    const auto& vec = w.heavy[t];
    std::vector<double> acc(NR, 0.0);
    for (int a = 0; a < nh; a++)
      for (int b = a + 1; b < nh; b++) {
        const double d = g.d(hv[a], hv[b]);
        const double p = vec[hv[a]] * vec[hv[b]];
        for (int k = 0; k < NR; k++) {
          const double u = d - R[k];
          acc[k] += std::exp(-BETA * u * u) * p;
        }
      }
    for (int k = 0; k < NR; k++) {
      std::snprintf(nm, sizeof nm, "3D_RDF_%s_%.1f", W3D_NAMES[t], R[k]);
      out.push_back({nm, acc[k]});
    }
  }
  return out;
}

Desc rdf3d_pair_descriptors(const Mol& m, const Geom& g, const TypeCodes& tc,
                            const IonCtx& ic) {
  const auto& hv = g.heavy();
  const int nh = (int)hv.size();
  std::vector<unsigned> bits(nh, 0);
  for (int t = 0; t < nh; t++) bits[t] = type_bits(m, hv[t], tc, ic);
  // 상삼각 순서가 출력 순서다 (Hyd_Hyd, Hyd_Aro, …)
  std::vector<std::vector<double>> acc(21, std::vector<double>(NR, 0.0));
  auto slot = [](int a, int b) {
    if (a > b) std::swap(a, b);
    return a * 6 - (a * (a - 1)) / 2 + (b - a);
  };
  std::vector<double> gk(NR);
  for (int x = 0; x < nh; x++) {
    if (!bits[x]) continue;
    for (int y = x + 1; y < nh; y++) {
      if (!bits[y]) continue;
      // 쌍타입 반지름은 `min` 없이 `R = step*k` 다 (머리 주석 참고)
      const double d = g.d(hv[x], hv[y]);
      bool made = false;
      for (int A = 0; A < 6; A++) {
        if (!(bits[x] & (1u << A))) continue;
        for (int B = 0; B < 6; B++) {
          if (!(bits[y] & (1u << B))) continue;
          if (!made) {
            for (int k = 0; k < NR; k++) {
              const double u = d - RSTEP * k;
              gk[k] = std::exp(-BETA * u * u);
            }
            made = true;
          }
          auto& row = acc[slot(A, B)];
          for (int k = 0; k < NR; k++) row[k] += gk[k];
        }
      }
    }
  }
  Desc out;
  char nm[64];
  for (int a = 0; a < 6; a++)
    for (int b = a; b < 6; b++) {
      // `Don_Pos` 만 이름을 `Dos_Pos` 로 적는다 (머리 주석 참고)
      const std::string pair = (a == 2 && b == 4)
                                   ? std::string("Dos_Pos")
                                   : std::string(TYPES[a]) + "_" + TYPES[b];
      for (int k = 0; k < NR; k++) {
        std::snprintf(nm, sizeof nm, "3D_RDF_%s_%.1f", pair.c_str(),
                      RMIN + RSTEP * k);
        out.push_back({nm, acc[slot(a, b)][k]});
      }
    }
  return out;
}

}  // namespace gsi
