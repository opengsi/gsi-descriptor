// SSSR 과 고리 등급.
//
// 두 단계로 돈다.
//   A단계  고리를 색인 순서대로 한 번 돌며 결정표로 등급 -1 · 0 · 1~6 을
//          준다
//   B단계  등급 6 이 남은 고리를 융합 이웃의 결합 등급으로 전파한다
//          (고정점)
//
// 등급별로 찍는 필드
//   1 벤젠형      arclass=1   bondcls=1        (2·3 이 아닐 때만)
//   2 5원 헤테로  arclass=2   bondcls=2        (무조건)
//   3 피리딘형    arclass=3   bondcls=3        (2 가 아닐 때만)
//   4 고리밖 보정 auxclass=1  bond_auxclass=1  (무조건)
//   5 락탐형      auxclass=2  bond_auxclass=2  (1 이 아닐 때만)
//   6 미분류 -> B단계로      -1 영구 실격
//
// 결정표의 조건은 2014 출력의 고리별 값에 맞춰 수치로 확정했다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include <algorithm>
#include <cstdint>
#include <map>
#include <set>
#include <vector>

#include "mol.h"

namespace gsi {

namespace {

// GF(2) 선형독립 판정용 가변폭 비트벡터. 고리 벡터를 하나의 큰 부호
// 없는 정수로 보고 `min(v, v ^ bv)` 로 소거한다 — 비교는 부호 없는
// 큰 수 비교다.
struct Bits {
  std::vector<uint64_t> w;
  explicit Bits(size_t nbit = 0) : w((nbit + 63) / 64, 0) {}
  void set(size_t k) { w[k >> 6] |= (uint64_t)1 << (k & 63); }
  bool any() const {
    for (uint64_t x : w)
      if (x) return true;
    return false;
  }
  Bits operator^(const Bits& o) const {
    Bits r = *this;
    for (size_t i = 0; i < w.size(); i++) r.w[i] ^= o.w[i];
    return r;
  }
  bool operator<(const Bits& o) const {
    for (size_t i = w.size(); i-- > 0;)
      if (w[i] != o.w[i]) return w[i] < o.w[i];
    return false;
  }
};

std::pair<int, int> key(int a, int b) {
  return {std::min(a, b), std::max(a, b)};
}

}  // namespace

// 최소 고리 집합. 결합마다 그 결합을 지나는 최단 고리를 찾고,
// GF(2) 상에서 선형독립인 것만 고리 수만큼 모은다.
// `adj` 는 **결합 파일 순서** 다 — 정렬하면 BFS 가 다른 고리를 고른다.
static std::vector<std::vector<int>> sssr(
    int n, const std::vector<std::pair<int, int>>& bonds) {
  std::vector<std::vector<int>> adj(n);
  for (const auto& b : bonds) {
    adj[b.first].push_back(b.second);
    adj[b.second].push_back(b.first);
  }
  std::map<std::pair<int, int>, int> bidx;
  for (size_t k = 0; k < bonds.size(); k++)
    bidx[key(bonds[k].first, bonds[k].second)] = (int)k;

  // 연결 성분 수
  std::vector<char> seen(n, 0);
  int comp = 0, nvert = 0;
  for (int i = 0; i < n; i++)
    if (!adj[i].empty()) nvert++;
  for (int s0 = 0; s0 < n; s0++) {
    if (seen[s0] || adj[s0].empty()) {
      seen[s0] = 1;
      continue;
    }
    comp++;
    std::vector<int> st{s0};
    seen[s0] = 1;
    while (!st.empty()) {
      int v = st.back();
      st.pop_back();
      for (int w : adj[v])
        if (!seen[w]) {
          seen[w] = 1;
          st.push_back(w);
        }
    }
  }
  const int nring = (int)bonds.size() - nvert + comp;
  if (nring <= 0) return {};

  std::vector<std::vector<int>> cands;
  for (const auto& bd : bonds) {
    const int a = bd.first, b = bd.second;
    std::map<int, int> prev;      // w -> v. 있음 자체가 방문 표시
    prev[a] = -1;
    std::vector<int> q{a};
    std::set<int> vis{a};
    bool found = false;
    while (!q.empty() && !found) {
      std::vector<int> nq;
      for (int v : q) {
        for (int w : adj[v]) {
          if (v == a && w == b) continue;
          if (v == b && w == a) continue;
          if (vis.count(w)) continue;
          vis.insert(w);
          prev[w] = v;
          if (w == b) {
            found = true;
            break;
          }
          nq.push_back(w);
        }
        if (found) break;
      }
      q = nq;
    }
    if (!found) continue;
    std::vector<int> cyc;
    for (int x = b; x != -1; x = prev[x]) cyc.push_back(x);
    cands.push_back(std::move(cyc));
  }
  // 길이순 **안정** 정렬이다 — 같은 길이면 발견 순서(결합 파일 순서)를
  // 지킨다. 어느 고리가 뽑히는지가 이 순서로 정해진다.
  std::stable_sort(cands.begin(), cands.end(),
                   [](const std::vector<int>& x, const std::vector<int>& y) {
                     return x.size() < y.size();
                   });

  std::vector<std::vector<int>> chosen;
  std::vector<Bits> basis;
  for (const auto& cyc : cands) {
    Bits vec(bonds.size());
    const int k = (int)cyc.size();
    for (int t = 0; t < k; t++)
      vec.set(bidx[key(cyc[t], cyc[(t + 1) % k])]);
    Bits v = vec;
    for (const Bits& bv : basis) {
      Bits x = v ^ bv;
      if (x < v) v = x;
    }
    if (v.any()) {
      basis.push_back(v);
      std::sort(basis.begin(), basis.end(),
                [](const Bits& x, const Bits& y) { return y < x; });
      chosen.push_back(cyc);
      if ((int)chosen.size() == nring) break;
    }
  }
  return chosen;
}

// A단계 고리 조사. 분기 A~D 는 배타적이고(else-if),
// 각 원자마다 마지막에 실격 검사를 한다.
struct Cnt {
  int pi = 0, nd2 = 0, don = 0, dnA = 0, dnB = 0, ps = 0;
  int cx = 0, cxn = 0, cx1 = 0, nx = 0, nx1 = 0;
};

void Mol::mark_ring(const std::vector<int>& cyc, int cls) {
  const int k = (int)cyc.size();
  for (int t = 0; t < k; t++) {
    const int v = cyc[t], w = cyc[(t + 1) % k];
    const auto b = key(v, w);
    if (cls == 1 || cls == 2 || cls == 3) {
      const int cur = arclass_[v];
      auto itb = bondcls_.find(b);
      const int curb = itb == bondcls_.end() ? 0 : itb->second;
      if (cls == 2 || (cls == 3 && cur != 2) ||
          (cls == 1 && cur != 2 && cur != 3))
        arclass_[v] = cls;
      if (cls == 2 || (cls == 3 && curb != 2) ||
          (cls == 1 && curb != 2 && curb != 3))
        bondcls_[b] = cls;
    } else if (cls == 4) {           // 무조건 1 (등급 5 를 덮는다)
      auxclass_[v] = 1;
      bond_auxclass_[b] = 1;
    } else if (cls == 5) {           // 1 이 아닐 때만 2
      if (auxclass_[v] != 1) auxclass_[v] = 2;
      auto it = bond_auxclass_.find(b);
      if (it == bond_auxclass_.end() || it->second != 1) bond_auxclass_[b] = 2;
      if (auxclass_[v] == 0) auxclass_[v] = 2;
    }
  }
}

void Mol::build_rings() {
  const int n = (int)els_.size();
  arclass_.assign(n, 0);
  auxclass_.assign(n, 0);
  next_to_multi_.assign(n, 0);
  nd2_.assign(n, 0);
  ns1_.assign(n, 0);
  nomul_.assign(n, 0);

  rings_ = sssr(n, bonds_);
  ringcls_.assign(rings_.size(), 0);

  for (int i : heavy_) {
    int nd = 0, ns = 0;
    bool allsingle = true;
    for (int j : nbr_[i]) {
      const int o = order(i, j);
      if (o == 2) nd++;
      if (o == 1) ns++;
      if (o != 1) allsingle = false;
    }
    nd2_[i] = nd;
    ns1_[i] = ns;
    nomul_[i] = allsingle ? 1 : 0;
  }
  for (const auto& cyc : rings_) {
    const int k = (int)cyc.size();
    for (int t = 0; t < k; t++) rbond_.insert(key(cyc[t], cyc[(t + 1) % k]));
  }

  auto survey_a = [&](const std::vector<int>& cyc, Cnt* c) {
    const int k = (int)cyc.size();
    const std::set<int> rs(cyc.begin(), cyc.end());
    for (int t = 0; t < k; t++) {
      const int v = cyc[t];
      const std::string& Z = els_[v];
      const int ns = ns1_[v], nd = nd2_[v], deg = (int)nbr_[v].size();
      if (Z == "N" && nd == 1) c->nd2++;
      if (order(v, cyc[(t + 1) % k]) == 2) c->pi += 2;
      if (nomul_[v] && Z != "C") {                       // 분기 A
        c->don++;
        // 이웃을 다 보지 않고 **마지막 이웃(번호가 가장 큰 것)만** 본다.
        // 2014 출력과 맞는 동작이다. 이웃은 번호 오름차순이다.
        if (Z == "N" && !nbr_[v].empty() && nd2_[nbr_[v].back()] > 0) {
          if (ns != 3) c->dnA++;
          else c->dnB++;
        }
      } else if ((Z == "P" || Z == "S") && nd > 0 && ns == 2) {   // 분기 B
        for (int w : nbr_[v]) {
          if (rs.count(w)) continue;
          if (order(v, w) == 2) { c->ps++; break; }
        }
      } else if (Z == "C" && nd == 1 && ns == 2) {       // 분기 C
        for (int w : nbr_[v]) {
          if (rs.count(w)) continue;
          if (order(v, w) != 2) continue;
          if (rbond(v, w)) c->cx1++;
          else {
            c->cx++;
            if (els_[w] == "N" || els_[w] == "O" || els_[w] == "S") c->cxn++;
          }
          break;
        }
      } else if (Z == "N" && nd == 1 && ns == 2) {       // 분기 D
        for (int w : nbr_[v]) {
          if (order(v, w) == 2) {
            if (!rs.count(w)) {
              if (rbond(v, w)) c->nx1++;
              else c->nx++;
            }
            break;
          }
        }
      }
      if (c->don > 3 || (deg == 4 && nd == 0) || (nomul_[v] && Z == "C"))
        return true;                                     // 실격 (등급 -1)
    }
    return false;
  };

  // 고리밖 C=X 를 공여 N 과 짝지어 둘로 나눈다.
  auto pairing = [](int k, const Cnt& c, int* pair, int* unpair) {
    *pair = *unpair = 0;
    const int cxn = c.cxn, dnA = c.dnA, dnB = c.dnB, don = c.don;
    if (k == 5) {
      if (cxn == 1) {
        if ((dnA == 1 || dnA == 2) && don == 2) { *unpair = 1; return; }
        if ((dnB + dnA == 1 || dnB + dnA == 2) && don == 2) { *pair = 1; return; }
      } else if (cxn == 2) {
        if ((dnA == 2 || dnA == 3) && don == 3) { *unpair = 2; return; }
        if ((dnB + dnA == 2 || dnB + dnA == 3) && don == 3) { *pair = 2; return; }
      }
    } else if (k == 6) {
      if (cxn == 1) {
        if (dnA == 1) { *unpair = 1; return; }
        if (dnB == 1) { *pair = 1; return; }
      } else if (cxn == 2) {
        if (dnA == 2) { *unpair = 2; return; }
        if (dnA + dnB == 2) { *pair = 2; return; }
      } else if (cxn == 3) {
        if (dnA == 3) { *unpair = 3; return; }
        if (dnA + dnB == 3) { *pair = 3; return; }
      }
    }
  };

  // A단계 결정표. 분기 순서가 곧 우선순위다 — 순서를 바꾸지 않는다.
  auto decide = [](int k, const Cnt& c, int pair, int unpair) {
    const int pi = c.pi, don = c.don, ps = c.ps;
    const int dnA = c.dnA, dnB = c.dnB;
    const int cx = c.cx, cxn = c.cxn, cx1 = c.cx1;
    const int nx = c.nx, nx1 = c.nx1;
    if (k == 5) {
      if (pi == 4) {
        if (don == 1 && ps == 0) return 2;               // 피롤·퓨란·싸이오펜
        if (ps == 1) return 5;
      } else if (pi == 2) {
        if (unpair == 1 && don == 2 && ps == 0) return 4;
        if (pair == 1 && don + ps == 2) return 5;
        if (nx + nx1 + cx1 + cx == 2 && nx1 + cx1 != 2 &&
            unpair + pair == 0 && don == 1 && ps == 0) return 4;
      } else if (pi == 0) {
        if (unpair == 2 && don == 3 && ps == 0) return 4;
        if (unpair + pair == 2 && don + ps == 3) return 5;
        if (nx + nx1 + cx1 + cx == 4 && nx1 + cx1 != 4 &&
            unpair + pair == 0 && don == 1 && ps == 0) return 4;
        if (nx1 + (nx - cxn) + cx1 + cx == 2) {
          if (unpair == 1 && don == 2 && ps == 0) return 4;
          if (pair == 1 && don == 2) return 5;
        }
      }
      if (nx1 + cx1 + pi != 4) return 0;
      if (don == 1 && ps > 0) return 5;
      if (don != 1) return 0;
      return ps > 0 ? 5 : 6;                             // 꼬리: 미결이면 6
    }
    if (k != 6) return 0;                                // 5·6원 고리만 분류
    if (pi == 6) {
      if (c.nd2 < 1) {
        if (don == 0 && ps == 0) return 1;               // 벤젠형
      } else if (don == 0 && ps == 0) {
        return 3;                                        // 피리딘형
      }
    } else if (pi == 4) {
      if (unpair == 1 && ps == 0) return 4;
      if (pair == 1) return 5;
    }
    const int exo_ring = nx1 + cx1;
    if (exo_ring + pi == 6) return ps > 0 ? 5 : 6;       // 꼬리: 미결이면 6
    if (pi == 4) {
      int s4 = nx + nx1 + cx1 + cx;
      if (s4 == 2 && exo_ring != 2 && unpair + pair == 0 && ps == 0) return 4;
      s4 += ps;
      if (s4 == 2 && unpair + pair == 0) return 5;
      if (s4 == 1 && dnB + dnA == 1) return 5;
    } else if (pi == 2) {
      if (unpair == 2 && ps == 0) return 4;
      if (unpair + pair == 2) return 5;                  // 우라실·잔틴 6원
      if ((nx - cxn) + nx1 + cx1 + cx == 2 && exo_ring != 2 &&
          unpair == 1 && ps == 0) return 4;
      if (nx + nx1 + cx1 + cx + ps == 2 && dnB + dnA == 2) return 5;
    } else if (pi == 0) {
      if (unpair == 3 && ps == 0) return 4;
      if (unpair + pair == 3) return 5;
      const int t = (nx - cxn) + nx1 + cx1 + cx;
      if (t == 4 && unpair == 1 && ps == 0) return 4;
      if (t + ps == 4 && pair == 1) return 5;
      if (t == 2 && unpair == 2 && ps == 0) return 4;
      if (t + ps == 2 && unpair + pair == 2) return 5;
      if (t == 0 && unpair == 3 && ps == 0) return 4;
      if (nx + nx1 + cx1 + cx + ps == 4 && dnB + dnA == 2) return 5;
    }
    return 0;
  };

  // ---- A단계: 색인 순서대로 한 번 ----
  for (size_t ri = 0; ri < rings_.size(); ri++) {
    Cnt c;
    if (survey_a(rings_[ri], &c)) {
      ringcls_[ri] = -1;
      continue;
    }
    int pair = 0, unpair = 0;
    pairing((int)rings_[ri].size(), c, &pair, &unpair);
    const int cls = decide((int)rings_[ri].size(), c, pair, unpair);
    ringcls_[ri] = cls;
    if (cls >= 1 && cls <= 5) mark_ring(rings_[ri], cls);
  }

  // ---- B단계: 등급 6 고리를 융합 이웃으로 전파 ----
  struct BCnt {
    int pi = 0, donB = 0, satB = 0, nd2B = 0, exo_plain = 0, exo_arom = 0;
  };
  auto survey_b = [&](const std::vector<int>& cyc) {
    BCnt r;
    const int k = (int)cyc.size();
    const std::set<int> rs(cyc.begin(), cyc.end());
    for (int t = 0; t < k; t++) {
      const int v = cyc[t];
      const std::string& Z = els_[v];
      const int ns = ns1_[v], nd = nd2_[v];
      if (order(v, cyc[(t + 1) % k]) == 2) r.pi += 2;
      bool ok;
      if (k == 5) {
        if (nomul_[v] && Z != "C") {                 // 공여 원자는 여기서 끝
          r.donB++;
          continue;
        }
        ok = (nd == 1 && ns == 2);
      } else {
        if (Z == "N" && nd == 1) r.nd2B++;
        if (nomul_[v]) r.satB++;                     // 포화 원자 (원소 무관)
        ok = (nd > 0 && ns == 2);
      }
      if (!ok) continue;
      for (int w : nbr_[v]) {                        // break 없이 전부 센다
        if (order(v, w) != 2 || rs.count(w)) continue;
        if (bondcls(v, w) < 1) r.exo_plain++;        // 미분류
        else r.exo_arom++;                           // 이미 방향족
      }
    }
    return r;
  };

  for (size_t pass = 0; pass < rings_.size() + 2; pass++) {
    bool again = false;
    for (size_t ri = 0; ri < rings_.size(); ri++) {
      if (ringcls_[ri] != 6) continue;
      const int k = (int)rings_[ri].size();
      const BCnt b = survey_b(rings_[ri]);
      if (k == 5) {
        if (b.pi + b.exo_arom == 4 && b.donB == 1) {
          ringcls_[ri] = 2;
          mark_ring(rings_[ri], 2);
          again = true;                              // 다음 순회를 한 번 더
        } else if (b.pi + b.exo_plain + b.exo_arom == 4 && b.donB == 1) {
          ringcls_[ri] = 4;
          mark_ring(rings_[ri], 4);
        }
      } else if (k == 6) {
        if (b.pi + b.exo_arom == 6 && b.satB == 0) {
          ringcls_[ri] = b.nd2B > 0 ? 3 : 1;
          mark_ring(rings_[ri], ringcls_[ri]);
          again = true;                              // 이번 순회를 끊고 처음부터
          break;
        }
        if (b.exo_plain + b.pi + b.exo_arom == 6 && b.satB == 0) {
          ringcls_[ri] = 4;
          mark_ring(rings_[ri], 4);
        }
      }
    }
    if (!again) break;
  }

  // `next_to_multi`: 단일결합으로 이어진 이웃 중 이중/삼중결합을 가진 것이
  // 있으면 1. 방향족이든 아니든 같은 규칙이다.
  std::vector<int> nmul(n, 0);
  for (int i : heavy_)
    for (int j : nbr_[i])
      if (order(i, j) >= 2) nmul[i]++;
  for (int i : heavy_) {
    char f = 0;
    for (int j : nbr_[i])
      if (order(i, j) == 1 && nmul[j] > 0) { f = 1; break; }
    next_to_multi_[i] = f;
  }
}

}  // namespace gsi
