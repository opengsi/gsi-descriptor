// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "misc2d.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "charge.h"
#include "estate.h"
#include "mpeoe.h"

namespace gsi {

namespace {

// Balaban 가중 대상 원소 — N O F Si P S Cl As Se Br Te I
bool bal_z(int z) {
  static const std::set<int> S = {7,  8,  9,  14, 15, 16,
                                  17, 33, 34, 35, 52, 53};
  return S.count(z) > 0;
}

// 족 번호 (주족 1~8, 수소 1, He 8, 그 밖 -1)
int group_of(int z) {
  if (z == 0x68) return 0;
  if (z == 1) return 1;
  if (z == 2) return 8;
  int g;
  if (z < 0x15) g = (z - 2) % 8;
  else if (z > 0x1e && z < 0x27) g = (z - 0x1c) % 8;
  else if (z > 0x30 && z < 0x39) g = (z - 0x2e) % 8;
  else if (z >= 0x51 && z <= 0x58) g = (z - 0x4e) % 8;
  else return -1;
  return g == 0 ? 8 : g;
}

double bal_w(int z, char kind) {
  if (!bal_z(z)) return 1.0;
  const int g = group_of(z);
  if (kind == 'X') return (0.4196 - z * 0.0078) + g * 0.1567;
  return (1.1191 + z * 0.0160) - g * 0.0537;
}

// 결합차수 가중 거리. 변 길이 1/결합차수의 최단경로 (Floyd-Warshall).
// **`bondcls > 0` 인 결합(등급 1~3 고리)만 차수 1.5 로 본다** — 케쿨레
// 표기를 쓰면 rec0 JX 가, 등급 4 까지 넣으면 rec2 가 벗어난다.
std::vector<std::vector<double>> weighted_dist(const Mol& m) {
  const int n = (int)m.heavy().size();
  const double INF = std::numeric_limits<double>::infinity();
  std::vector<std::vector<double>> M(n, std::vector<double>(n, INF));
  for (int i = 0; i < n; i++) M[i][i] = 0.0;
  for (const auto& e : m.bonds()) {
    const int i = m.hpos(e.first), j = m.hpos(e.second);
    const double o = m.bondcls(e.first, e.second) > 0
                         ? 1.5 : (double)m.order(e.first, e.second);
    const double w = 1.0 / o;
    if (w < M[i][j]) M[i][j] = M[j][i] = w;
  }
  for (int k = 0; k < n; k++)
    for (int i = 0; i < n; i++) {
      const double ik = M[i][k];
      if (ik == INF) continue;
      for (int j = 0; j < n; j++) {
        const double v = ik + M[k][j];
        if (v < M[i][j]) M[i][j] = v;
      }
    }
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      if (M[i][j] == INF) M[i][j] = 0.0;
  return M;
}

}  // namespace

Desc misc2d_descriptors(const Mol& m, const TypeCodes& tc, const IonCtx& ic) {
  const auto& hv = m.heavy();
  const int n = (int)hv.size();
  const auto D = heavy_dist(m);
  const int B = (int)m.bonds().size();
  std::vector<int> deg(n, 0);
  for (int i = 0; i < n; i++) deg[i] = (int)m.nbr(hv[i]).size();
  std::map<std::string, double> o;

  // ---- 역제곱 거리 행렬. d <= 0 (대각·비연결) 은 0 으로 둔다
  std::vector<std::vector<double>> inv(n, std::vector<double>(n, 0.0));
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) {
      const int d = D[i][j];
      if (d > 0) inv[i][j] = 1.0 / ((double)d * d);
    }

  // ---- Odd_even_index = sum_{i!=j} (-1)^(d-1) / d^2
  double oe = 0.0;
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) {
      if (i == j) continue;
      const int d = D[i][j];
      if (d > 0) oe += (d % 2 ? 1.0 : -1.0) * inv[i][j];
    }
  o["Odd_even_index"] = oe;

  // ---- 차수 거리 지수: 행별 가중합의 기하평균
  std::vector<int> rdeg(n, 0);
  for (int i = 0; i < n; i++)
    for (const auto& r : m.rings())
      if (std::find(r.begin(), r.end(), hv[i]) != r.end()) rdeg[i]++;
  double pv = 1.0, pr = 1.0;
  for (int i = 0; i < n; i++) {
    double sv = 0.0, sr = 0.0;
    for (int j = 0; j < n; j++) {
      sv += deg[j] * inv[j][i];
      sr += rdeg[j] * inv[j][i];
    }
    pv *= sv;
    pr *= sr;
  }
  o["Vertex_degree_distance_index"] =
      (n && pv > 0) ? std::pow(pv, 1.0 / n) : 0.0;
  o["Ring_degree_distance_index"] =
      (n && pr > 0) ? std::pow(pr, 1.0 / n) : 0.0;

  // ---- Balaban: 결합차수 가중 거리합 + 원소 가중치
  const auto M = weighted_dist(m);
  std::vector<double> s(n, 0.0);
  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++) s[i] += M[i][j];
  const int den = (B - n) + 2;
  double jx = 0.0, jy = 0.0;
  if (den > 0) {
    double sx = 0.0, sy = 0.0;
    for (const auto& e : m.bonds()) {
      const int i = m.hpos(e.first), j = m.hpos(e.second);
      const int za = znum(m.els()[e.first]), zb = znum(m.els()[e.second]);
      const double px = s[i] * s[j] * bal_w(za, 'X') * bal_w(zb, 'X');
      const double py = s[i] * s[j] * bal_w(za, 'Y') * bal_w(zb, 'Y');
      if (px > 0) sx += 1.0 / std::sqrt(px);
      if (py > 0) sy += 1.0 / std::sqrt(py);
    }
    jx = (B * sx) / den;
    jy = (B * sy) / den;
  }
  o["Balaban_index_JX"] = jx;
  o["Balaban_index_JY"] = jy;

  // ---- 전하 기울기
  const Charges ch = mpeoe(mpeoe_build(m, tc));
  std::vector<double> allq;
  for (int t = 0; t < n; t++) {
    allq.push_back(ch.q[t]);
    if (m.nH(hv[t])) allq.push_back(ch.qh[t]);
  }
  if (allq.empty()) {
    o["Polarity_parameter"] = 0.0;
  } else {
    double lo = allq[0], hi = allq[0];
    for (double v : allq) { lo = std::min(lo, v); hi = std::max(hi, v); }
    o["Polarity_parameter"] = hi - lo;
  }

  // Qmaxmin_distance — Qmax 원자와 Qmin 원자의 위상거리. 갱신 조건이 서로
  // 다르다: heavy 쪽은 `<=` (동률이면 **뒤** 가 이김), 수소 쪽은 strict.
  // 수소가 극값이면 그 번호를 `-1-i` 로 넣어 두고, 마지막에 heavy 거리에
  // 1 (Qmax 가 수소) 또는 2 (Qmin 만 수소) 를 더한다 — 양쪽 다 수소여도
  // 1 만 더한다 (2014 출력과 맞는 쪽).
  int imax = 0, imin = 0;
  double qmax = 0.0, qmin = 0.0;
  for (int t = 0; t < n; t++) {
    const double qv = ch.q[t];
    if (t == 0) {
      qmin = qmax = qv;
      imax = imin = 0;
    } else {
      if (qmax <= qv) { qmax = qv; imax = t; }
      if (qv <= qmin) { qmin = qv; imin = t; }
    }
    if (m.nH(hv[t])) {
      const double hq = ch.qh[t];
      if (hq > qmax) { qmax = hq; imax = -1 - t; }
      if (hq < qmin) { qmin = hq; imin = -1 - t; }
    }
  }
  double dd;
  if (imax < 0) {
    const int r = -1 - imax;
    const int c = imin < 0 ? (-1 - imin) : imin;
    dd = D[r][c] + 1;
  } else if (imin >= 0) {
    dd = D[imax][imin];
  } else {
    dd = D[imax][-1 - imin] + 2;
  }
  o["Qmaxmin_distance"] = dd;

  // CHGD·ACGD 는 둘 다 **공여자**(`hb_code` 가 1 또는 3) 만 본다
  std::vector<int> don;
  for (int t = 0; t < n; t++) {
    const int c = hb_code(m, hv[t], tc, ic);
    if (c == 1 || c == 3) don.push_back(t);
  }
  double chgd = 0.0;
  for (int t : don)
    if (m.nH(hv[t])) {
      const double d = std::fabs(ch.q[t] - ch.qh[t]);
      if (d > chgd) chgd = d;
    }
  o["CHGD"] = chgd;

  double tot = 0.0;
  long long cnt = 0;
  for (size_t x = 0; x < don.size(); x++)
    for (size_t y = x + 1; y < don.size(); y++) {
      tot += std::fabs(ch.q[don[x]] - ch.q[don[y]]);
      cnt++;
    }
  o["ACGD"] = cnt ? tot / cnt : 0.0;

  // Local_dipole_index: 모든 결합(수소 포함)의 |dq| 평균
  long long nHtot = 0;
  tot = 0.0;
  for (int t = 0; t < n; t++) {
    const int nh = m.nH(hv[t]);
    nHtot += nh;
    if (nh) tot += std::fabs(ch.q[t] - ch.qh[t]) * nh;
  }
  for (const auto& e : m.bonds())
    tot += std::fabs(ch.q[m.hpos(e.first)] - ch.q[m.hpos(e.second)]);
  o["Local_dipole_index"] = (B + nHtot) ? tot / (double)(B + nHtot) : 0.0;

  Desc d;
  for (const auto& kv : o) d.push_back({kv.first, kv.second});
  return d;
}

}  // namespace gsi
