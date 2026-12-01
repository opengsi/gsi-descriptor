// 3D 디스크립터의 토대 — 좌표·3D 거리 행렬·무게중심·가중 벡터·야코비.
//
// 구조
// ----
// 3D 쪽은 2D 의 `Mol` 과 **다른 원자 목록**을 쓴다. `Geom` 은 molfile 을
// 읽은 그대로의 원자 배열(수소 포함)을 들고, `Mol` 은 수소를 뺀 중원자
// 배열을 든다. 3D 거리 행렬과 자기상관·RDF·MoRSE 는 **`Geom` 색인**(파일
// 순서, 수소 포함) 으로 돈다.
//
// 원자마다 좌표 `xyz`, 원자번호 `z`, **중원자 색인** `hidx` 를 둔다.
//
// `hidx` 규칙
//   * 중원자면 0,1,2,… 를 순서대로 받는다 (= `Mol::heavy()` 의 자리)
//   * 수소면 먼저 −1 을 받고 결합 루프에서 상대의 파일 색인 `p` 로
//     **`-1 - p`** 로 덮인다 → `-1 - v` 가 상대다
//   * 수소끼리면 **−10000**, 차수 0 이면 **−20000** 이고 둘 다 건너뛴다
//
// 3D 분기 조건
//
//     z!=0 인 원자 수 > 0 || 원자 수 < 3
//
// 둘째 절 때문에 **원자가 둘뿐이면 z 가 전부 0 이어도 3D 로 간다**. 2014
// `output.sdf` 의 rec39(원자 2개) 가 3D 태그를 받은 이유가 이것이다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <array>
#include <string>
#include <vector>

#include "counts.h"
#include "mol.h"

namespace gsi {

constexpr int H_SELF = -10000;    // 수소끼리 이어진 자리
constexpr int H_NONE = -20000;    // 차수 0
constexpr double H_POL = 0.387;   // 수소 편극률 (표가 아니라 상수다)

using Vec3 = std::array<double, 3>;

// 3D 원자 목록. 색인은 **파일 순서**(수소 포함) 다.
class Geom {
 public:
  Geom(const Mol& m, const Record& r);

  int n() const { return n_; }
  const std::vector<Vec3>& xyz() const { return xyz_; }
  const std::vector<int>& z() const { return z_; }
  // 중원자 색인. 수소는 음수다 (규칙은 파일 머리 참고)
  int hidx(int i) const { return hidx_[i]; }
  // 중원자의 **파일 번호** 목록
  const std::vector<int>& heavy() const { return heavy_; }
  double d(int i, int j) const { return d_[i][j]; }
  const std::vector<RawBond>& bonds() const { return bonds_; }

  // 수소 `i` 가 붙은 중원자의 **중원자 색인**. 없으면 −1.
  //
  // `hidx = -1 - p` 에서 상대의 파일 색인 `p` 를 되찾아 **상대의 `hidx`**
  // 를 돌려준다.
  int partner(int i) const;

  // 3D 분기 게이트
  bool is3d() const;

  // 가중 없는 평균 무게중심. 수소까지 센다
  Vec3 centroid() const;

 private:
  int n_ = 0;
  std::vector<Vec3> xyz_;
  std::vector<int> z_, hidx_, heavy_;
  std::vector<RawBond> bonds_;
  std::vector<std::vector<double>> d_;
};

// 원자번호 색인 표로 만드는 가중. **수소까지** 값이 있다.
// `kind` — 0 Un · 1 Mass · 2 En · 3 Vdw
std::vector<double> zweights(const Geom& g, int kind);

// 중원자 값 + 수소 값을 **파일 색인** 벡터 하나로 합친다.
// 둘 다 **중원자 자리** 색인이다. 수소는 붙은 중원자의 `hv` 를 받고,
// `h_default` 가 유한하면 상대와 무관하게 그 값을 받는다.
std::vector<double> hweights(const Geom& g, const std::vector<double>& heavy,
                             const std::vector<double>& hv,
                             double h_default = 0.0 / 0.0);

// 3D 가중 7 종 (`3D_AUTO` · `3D_MoRSE` · `3D_RDF` 공용)
struct W3D {
  // 색인 순서 — Un Mass Charge Pol Vdw En Estate
  std::vector<double> heavy[7];   // 중원자쌍용 (수소 자리는 0)
  std::vector<double> all[7];     // 전체쌍용
};
extern const char* const W3D_NAMES[7];

W3D weights3d(const Geom& g, const Mol& m);

// 대칭 행렬의 고유값·고유벡터. `a` 의 대각이 고유값, `v` 의 **열**이
// 고유벡터다. `charge.h` 의 `jacobi` 와 같은 알고리즘이지만 BCUT 은
// 고유벡터를 버리므로 여기서 따로 둔다.
void jacobi_v(std::vector<std::vector<double>>& a,
              std::vector<std::vector<double>>& v);

// 대각을 정렬한다. 고유벡터 열까지 같이 바꾼다.
void sort_diag(std::vector<std::vector<double>>& a,
               std::vector<std::vector<double>>& v, bool asc);

// 0 나눗셈. 2014 출력은 그 결과를 `1.#INF00` 으로 찍는다 (rec39)
double div0(double x, double y);

// MPEOE 전하를 **파일 색인** 으로. 수소는 붙은 중원자의 평균 수소전하,
// 상대가 없으면 NaN (호출부가 그 쌍을 건너뛴다)
std::vector<double> charges3d(const Geom& g, const Mol& m);

}  // namespace gsi
