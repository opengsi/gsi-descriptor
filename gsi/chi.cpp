// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "chi.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "estate.h"

namespace gsi {

namespace {

using Sub = std::vector<int>;

// 변 `length` 개인 단순 경로 — 양방향 중복은 `앞 < 뒤` 로 한 번만 센다
void walk(const Mol& m, int length, Sub& seq, std::vector<Sub>& out) {
  if ((int)seq.size() == length + 1) {
    if (seq.front() < seq.back()) out.push_back(seq);
    return;
  }
  for (int x : m.nbr(seq.back())) {
    if (std::find(seq.begin(), seq.end(), x) != seq.end()) continue;
    seq.push_back(x);
    walk(m, length, seq, out);
    seq.pop_back();
  }
}

std::vector<Sub> paths(const Mol& m, int length) {
  std::vector<Sub> out;
  if (length == 0) {
    for (int a : m.heavy()) out.push_back({a});
    return out;
  }
  for (int s : m.heavy()) {
    Sub seq{s};
    walk(m, length, seq, out);
  }
  return out;
}

// 한 원자에 변 k 개가 붙은 별
std::vector<Sub> clusters(const Mol& m, int k) {
  std::vector<Sub> out;
  for (int c : m.heavy()) {
    const std::vector<int>& nb = m.nbr(c);       // 이미 오름차순
    const int d = (int)nb.size();
    if (d < k) continue;
    std::vector<int> idx(k);
    for (int i = 0; i < k; i++) idx[i] = i;
    while (true) {
      Sub s{c};
      for (int i = 0; i < k; i++) s.push_back(nb[idx[i]]);
      out.push_back(s);
      int p = k - 1;
      while (p >= 0 && idx[p] == d - k + p) p--;
      if (p < 0) break;
      idx[p]++;
      for (int q = p + 1; q < k; q++) idx[q] = idx[q - 1] + 1;
    }
  }
  return out;
}

// 변 4개 트리 중 경로도 별도 아닌 것 — 중심에 변 3개, 그 가지 하나가 한 칸 더
std::vector<Sub> path_clusters4(const Mol& m) {
  std::vector<Sub> out;
  std::set<std::set<std::pair<int, int>>> seen;
  auto edge = [](int a, int b) {
    return std::make_pair(std::min(a, b), std::max(a, b));
  };
  for (int c : m.heavy()) {
    const std::vector<int>& nb = m.nbr(c);
    const int d = (int)nb.size();
    if (d < 3) continue;
    for (int i = 0; i < d; i++)
      for (int j = i + 1; j < d; j++)
        for (int k = j + 1; k < d; k++) {
          const int tri[3] = {nb[i], nb[j], nb[k]};
          for (int t = 0; t < 3; t++) {
            const int leaf = tri[t];
            for (int x : m.nbr(leaf)) {
              if (x == c || x == tri[0] || x == tri[1] || x == tri[2]) continue;
              std::set<std::pair<int, int>> key = {
                  edge(c, tri[0]), edge(c, tri[1]), edge(c, tri[2]),
                  edge(leaf, x)};
              if (!seen.insert(key).second) continue;
              out.push_back({c, tri[0], tri[1], tri[2], x});
            }
          }
        }
  }
  return out;
}

double chi_sum(const std::vector<Sub>& sub, const std::map<int, double>& d) {
  double t = 0.0;
  for (const Sub& s : sub) {
    double p = 1.0;
    bool ok = true;
    for (int a : s) {
      const double v = d.at(a);
      if (v <= 0.0) { ok = false; break; }
      p *= v;
    }
    if (ok) t += 1.0 / std::sqrt(p);
  }
  return t;
}

const char* KEYS[9] = {"00", "01", "02", "03_path", "04_path", "05_path",
                       "03_cluster", "04_cluster", "04_path_cluster"};

void series(const Mol& m, const std::map<int, double>& d, double* out) {
  out[0] = chi_sum(paths(m, 0), d);
  out[1] = chi_sum(paths(m, 1), d);
  out[2] = chi_sum(paths(m, 2), d);
  out[3] = chi_sum(paths(m, 3), d);
  out[4] = chi_sum(paths(m, 4), d);
  out[5] = chi_sum(paths(m, 5), d);
  out[6] = chi_sum(clusters(m, 3), d);
  out[7] = chi_sum(clusters(m, 4), d);
  out[8] = chi_sum(path_clusters4(m), d);
}

}  // namespace

double chi_path_sum(const Mol& m, int length,
                    const std::map<int, double>& d) {
  return chi_sum(paths(m, length), d);
}

Desc chi_descriptors(const Mol& m) {
  std::map<int, double> deg, dv, dsol;
  for (int a : m.heavy()) {
    deg[a] = (double)m.nbr(a).size();
    dv[a] = valence_delta(m.els()[a], m.nH(a), m.fcs()[a]);
    // `Solvation_chi` 는 주기 가중 Chi — 유효 delta = delta / L^2
    const double L = period(znum(m.els()[a])) / 2.0;
    dsol[a] = L ? deg[a] / (L * L) : deg[a];
  }
  double c[9], v[9], sv[9];
  series(m, deg, c);
  series(m, dv, v);
  series(m, dsol, sv);
  Desc o;
  for (int k = 0; k < 9; k++) {
    o.push_back({std::string("Chi_") + KEYS[k], c[k]});
    o.push_back({std::string("VChi_") + KEYS[k], v[k]});
    o.push_back({std::string("Delta_Chi_") + KEYS[k], c[k] - v[k]});
    o.push_back({std::string("Solvation_chi_") + KEYS[k], sv[k]});
  }
  return o;
}

}  // namespace gsi
