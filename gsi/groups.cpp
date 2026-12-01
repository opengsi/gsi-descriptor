// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "groups.h"

#include <string>
#include <vector>

namespace gsi {

namespace {

bool is_hal(const std::string& e) {
  return e == "F" || e == "Cl" || e == "Br" || e == "I";
}

int nd_of(const Mol& m, int v) {
  int n = 0;
  for (int x : m.nbr(v))
    if (m.order(v, x) == 2) n++;
  return n;
}

int nt_of(const Mol& m, int v) {
  int n = 0;
  for (int x : m.nbr(v))
    if (m.order(v, x) == 3) n++;
  return n;
}

}  // namespace

Desc groups_simple(const Mol& m, const TypeCodes& tc) {
  const auto& els = m.els();
  int halogen = 0, cyano = 0, hydrazine = 0, azo = 0;
  int thiol = 0, phenol = 0, acid = 0, nitro = 0;

  for (int a : m.heavy())
    if (is_hal(els[a])) halogen++;

  for (const auto& e : m.bonds()) {
    const int a = e.first, b = e.second;
    // 하이드라진: N-N 단일결합, 양쪽 다 다중결합 없음
    if (m.order(a, b) == 1 && els[a] == "N" && els[b] == "N" &&
        nd_of(m, a) == 0 && nt_of(m, a) == 0 && nd_of(m, b) == 0 &&
        nt_of(m, b) == 0)
      hydrazine++;
    // 아조: N=N 이고 **양쪽 N 모두** (탄소 이웃 수 + 수소 보유 플래그) > 0,
    // 곧 탄소 이웃이나 수소가 하나는 있어야 한다. 이 조건이 아자이드
    // (N=N=N) 와 N=N=O 의 말단 N 을 걸러낸다 (2014 출력 레코드 40·162 가
    // 근거).
    if (m.order(a, b) == 2 && els[a] == "N" && els[b] == "N") {
      auto ce = [&](int v) {
        int c = 0;
        for (int x : m.nbr(v))
          if (els[x] == "C") c++;
        return c + (m.nH(v) > 0 ? 1 : 0);
      };
      if (ce(a) > 0 && ce(b) > 0) azo++;
    }
  }

  for (int a : m.heavy()) {
    // 시아노 — **질소의 타입 코드 `type_code == 4`**(니트릴 N) 를 센다. "C#N 이고
    // N 이 말단" 으로 보면 HCN 을 1 로 세어 2014 출력과 어긋난다.
    if (tc.type_code[a] == 4) cyano++;
    // 싸이올: 말단 S 에 수소
    if (els[a] == "S" && m.nbr(a).size() == 1 && m.nH(a) >= 1) thiol++;
    // 페놀: 방향족 탄소에 붙은 말단 O-H
    if (els[a] == "O" && m.nbr(a).size() == 1 && m.nH(a) >= 1 &&
        m.arclass(m.nbr(a)[0]) >= 1)
      phenol++;
    // 카복실산
    if (els[a] == "C") {
      bool dbo = false, oh = false;
      for (int x : m.nbr(a)) {
        if (els[x] == "O" && m.order(a, x) == 2) dbo = true;
        if (els[x] == "O" && m.order(a, x) == 1 && m.nbr(x).size() == 1 &&
            m.nH(x) >= 1)
          oh = true;
      }
      if (dbo && oh) acid++;
    }
    // 나이트로: =O 말단 1개 + 단일 O 말단 1개
    if (els[a] == "N") {
      int n2 = 0, n1 = 0;
      for (int x : m.nbr(a)) {
        if (els[x] != "O" || m.nbr(x).size() != 1) continue;
        if (m.order(a, x) == 2) n2++;
        if (m.order(a, x) == 1) n1++;
      }
      if (n2 == 1 && n1 == 1) nitro++;
    }
  }

  Desc d;
  d.push_back({"No_halogen_atoms", (double)halogen});
  d.push_back({"No_cyano_groups", (double)cyano});
  d.push_back({"No_hydrazine_groups", (double)hydrazine});
  d.push_back({"No_azo_groups", (double)azo});
  d.push_back({"No_thiol_groups", (double)thiol});
  d.push_back({"No_phenol_groups", (double)phenol});
  d.push_back({"No_carboxylic_acid_groups", (double)acid});
  d.push_back({"No_nitro_groups", (double)nitro});
  return d;
}


Desc groups_rest(const Mol& m, const TypeCodes& tc) {
  const auto& els = m.els();
  const auto& type_code = tc.type_code;
  const int n = (int)els.size();

  auto ns = [&](int v) {                 // 단일결합 수(수소 제외)
    int c = 0;
    for (int x : m.nbr(v)) if (m.order(v, x) == 1) c++;
    return c;
  };
  auto ndv = [&](int v) { return nd_of(m, v); };        // 이중결합 수
  auto ntv = [&](int v) { return nt_of(m, v); };        // 삼중결합 수
  auto nomul = [&](int v) { return ndv(v) == 0 && ntv(v) == 0; };
  auto nhal = [&](int v) {
    int c = 0;
    for (int x : m.nbr(v)) if (is_hal(els[x])) c++;
    return c;
  };
  // **수소 보유 플래그**. 후보를 전부 대입해 좁혔다 — 아조가 아자이드
  // 말단 N 을 빼는 것까지 2014 출력과 맞는 해석은 이 플래그뿐이다.
  auto has_h = [&](int v) { return m.nH(v) > 0 ? 1 : 0; };
  auto n_noncarbon = [&](int v) {        // 비탄소 중원자 수
    int c = 0;
    for (int x : m.nbr(v)) if (els[x] != "C") c++;
    return c;
  };
  auto ar = [&](int v) { return m.arclass(v); };        // 방향족 등급
  auto aux = [&](int v) { return m.auxclass(v); };      // 보조 등급
  auto plain = [&](int a, int b) {       // 고리 등급이 없는 결합
    return m.bondcls(a, b) == 0 && m.bond_auxclass(a, b) == 0;
  };

  Desc d;

  // --- 고리 루프. 3원 고리에 N 이면 아지리딘, O 면 에폭사이드.
  //     고리 원자를 차례로 보며 N->1 / O->2 로 덮어쓰므로 **고리 순서상
  //     마지막 헤테로만** 판정에 쓴다 (N·O 가 함께 든 3원 고리).
  int azir = 0, epox = 0;
  for (const auto& cyc : m.rings()) {
    int last = 0;
    for (int v : cyc) {
      if (els[v] == "N") last = 1;
      else if (els[v] == "O") last = 2;
    }
    if (cyc.size() == 3) {
      if (last == 1) azir++;
      else if (last == 2) epox++;
    }
  }
  d.push_back({"No_aziridines", (double)azir});
  d.push_back({"No_epoxides", (double)epox});

  // --- 원자 루프: 탄소
  int iso = 0, ito = 0, akh = 0, hpy = 0;
  for (int a : m.heavy()) {
    if (els[a] != "C") continue;
    if (ndv(a) == 2) {                                   // 누적 이중결합 2개
      int nN = 0, nO = 0, nS = 0;
      for (int x : m.nbr(a)) {
        if (els[x] == "N") nN++;
        if (els[x] == "O") nO++;
        if (els[x] == "S") nS++;
      }
      if (nN == 1) {
        if (nO == 1) iso++;                              // O=C=N
        else if (nS == 1) ito++;                         // S=C=N
      }
    } else if (ns(a) == 2 && ndv(a) == 0 && ntv(a) == 0) {
      if (nhal(a) == 1) akh++;                           // 알킬 할라이드
    }
    if (ar(a) == 3) {                                    // 등급 3 고리 탄소
      int nn3 = 0;
      for (int x : m.nbr(a)) if (els[x] == "N" && ar(x) == 3) nn3++;
      if (nn3 == 2 && nhal(a) == 1) hpy++;               // 할로피리미딘
    }
  }
  d.push_back({"No_isocyanate_groups", (double)iso});
  d.push_back({"No_isothiocyanate_groups", (double)ito});
  d.push_back({"No_alkyl_halides", (double)akh});
  d.push_back({"No_halopyrimidines", (double)hpy});

  // --- 긴 알킬 사슬. 위상거리 8 인 CH2 쌍, 사이 7개도 모두 CH2.
  auto ch2 = [&](int v) {
    return els[v] == "C" && m.nbr(v).size() == 2 && ndv(v) == 0 &&
           ntv(v) == 0;
  };
  int chain = 0;
  std::vector<int> cands;
  for (int v : m.heavy()) if (ch2(v)) cands.push_back(v);
  if (cands.size() >= 9) {
    for (int i : cands) {
      std::vector<int> dist(n, -1), prev(n, -1);
      std::vector<int> q{i};
      dist[i] = 0;
      for (size_t h = 0; h < q.size(); h++) {
        const int u = q[h];
        if (dist[u] >= 8) continue;
        for (int w : m.nbr(u))
          if (dist[w] < 0) {
            dist[w] = dist[u] + 1;
            prev[w] = u;
            q.push_back(w);
          }
      }
      for (int j : cands) {
        if (j <= i || dist[j] != 8) continue;
        int cnt = 0, u = j;
        while (u != i) {
          u = prev[u];
          if (ch2(u)) cnt++;
        }
        if (cnt == 7) chain++;                           // i 포함 7개
      }
    }
  }
  d.push_back({"No_long_alkyl_chain_above_C8", (double)chain});

  // --- 결합 루프
  int hzn = 0, oxm = 0, hh = 0, per = 0, thio = 0;
  int dicar = 0, mich = 0, perh = 0, aliket = 0, beta = 0, ahc = 0, imin = 0;
  for (const auto& e : m.bonds()) {
    const int a = e.first, c = e.second;
    const std::string& Za = els[a];
    const std::string& Zc = els[c];
    const int o = m.order(a, c);
    if (Za == "N" && Zc == "N") {
      if (o != 1) continue;              // 아조는 `groups_simple` 에서 센다
      if (nomul(a) != nomul(c)) hzn++;                   // 하이드라존
      if (m.nbr(a).size() > 1 && m.nbr(c).size() > 1 && ndv(a) == 0 &&
          ndv(c) == 0 && plain(a, c))
        hh++;                                            // 헤테로-헤테로
      continue;
    }
    if (Za == "C" && Zc == "C" && o == 1) {
      if (ndv(a) == 1 && ndv(c) == 1) {
        auto survey = [&](int v, int* o2, int* n3, int* cc) {
          *o2 = *n3 = *cc = 0;
          for (int x : m.nbr(v)) {
            const int ox = m.order(v, x);
            if (els[x] == "O" && ox == 2) (*o2)++;
            else if (els[x] == "N" && ox == 3) (*n3)++;
            else if (els[x] == "C" && ox == 2 && m.nbr(x).size() < 3 &&
                     plain(v, x) && n_noncarbon(x) == 0)
              (*cc)++;
          }
        };
        int o2a, n3a, cca, o2c, n3c, ccc;
        survey(a, &o2a, &n3a, &cca);
        survey(c, &o2c, &n3c, &ccc);
        if (o2a == 1 && o2c == 1) dicar++;               // 다이카보닐
        else if ((n3a + o2a == 1 && ccc == 1) ||
                 (cca == 1 && n3c + o2c == 1))
          mich++;                                        // 마이클 수용체
        continue;
      }
      int A, C;
      bool mir;
      if (ndv(a) == 1 && ndv(c) == 0 && ntv(c) == 0) { A = a; C = c; mir = false; }
      else if (ndv(c) == 1 && ndv(a) == 0 && ntv(a) == 0) { A = c; C = a; mir = true; }
      else continue;
      int n_oxo = 0, n_dbl_n = 0, n_single_c = 0;
      for (int x : m.nbr(A)) {
        const int ox = m.order(A, x);
        if (els[x] == "O" && ox == 2) n_oxo++;
        else if (els[x] == "N" && ox == 2 && m.nbr(x).size() == 2 &&
                 n_noncarbon(x) == 0)
          n_dbl_n++;
        else if (els[x] == "C" && ox == 1) n_single_c++;
      }
      int n_sat_ch = 0;
      for (int x : m.nbr(C))
        if (els[x] == "C" && m.order(C, x) == 1 && ndv(x) == 0 &&
            ntv(x) == 0 && has_h(x) > 0)
          n_sat_ch++;
      // 어느 쪽이 카보닐(A)이냐에 따라 정방향·거울 분기로 갈리는데, A 의
      // 보조 등급 조건이 정방향은 `== 0`, 거울은 `!= 1` 로 **비대칭**이다.
      // 그래서 등급 5 고리(락탐형)에 붙은 카보닐은 SDF 결합 방향에 따라
      // 지방족 케톤·beta-헤테로치환 카보닐에 들어가기도 빠지기도 한다.
      // 2014 소프트웨어 3.0 과 같은 동작이다 (2014 데이터에는 등급 5 사례가 없다).
      const bool aok = mir ? (aux(A) != 1) : (aux(A) == 0);
      if (n_oxo == 1) {
        if (n_single_c == 2) {
          if (has_h(C) == 3) perh++;     // 이 데이터에서는 성립하지 않는다
          else if (m.nbr(C).size() == 1 && ar(A) == 0 && aok && ar(C) == 0 &&
                   aux(C) == 0)
            aliket++;                                    // 지방족 케톤
          else if (n_sat_ch > 0 && ar(A) == 0 && aok && ar(C) == 0 &&
                   aux(C) == 0)
            beta++;                                      // beta-헤테로치환 카보닐
          continue;
        }
        if (n_single_c == 1 && n_sat_ch == 1) {
          ahc++;                                         // alpha-할로카보닐
          continue;
        }
      }
      if (n_dbl_n == 1 && m.nbr(A).size() == 3 && m.nbr(C).size() > 1 &&
          ar(A) == 0 && aux(A) == 0)
        imin++;                                          // 이민
      continue;
    }
    auto is_nos = [](const std::string& e) {
      return e == "N" || e == "O" || e == "S";
    };
    if (is_nos(Za) && is_nos(Zc)) {
      // 헤테로-헤테로 (N·O·S 만. P·할로겐은 제외된다)
      if (o == 1 && m.nbr(a).size() > 1 && m.nbr(c).size() > 1 &&
          ndv(a) == 0 && ndv(c) == 0 && plain(a, c)) {
        hh++;
        if (Za == "O" && Zc == "O") per++;               // 과산화물
      }
      // 옥심: C=N-O(말단)
      if (Za == "N" && ndv(a) == 1 && Zc == "O" && m.nbr(c).size() == 1 &&
          m.nbr(a).size() == 2) {
        for (int x : m.nbr(a)) if (els[x] == "C") { oxm++; break; }
      } else if (Zc == "N" && ndv(c) == 1 && Za == "O" &&
                 m.nbr(a).size() == 1 && m.nbr(c).size() == 2) {
        for (int x : m.nbr(c)) if (els[x] == "C") { oxm++; break; }
      }
      continue;
    }
    // 지방족 싸이오에스터 C(=O)-S-
    int A, S;
    if (Za == "C" && Zc == "S") { A = a; S = c; }
    else if (Zc == "C" && Za == "S") { A = c; S = a; }
    else continue;
    if (o == 1 && m.nbr(S).size() == 2 && ar(A) == 0 && aux(A) == 0 &&
        ar(S) == 0 && aux(S) == 0) {
      int no2 = 0, nc1 = 0;
      for (int x : m.nbr(A)) {
        if (els[x] == "O" && m.order(A, x) == 2) no2++;
        if (els[x] == "C" && m.order(A, x) == 1) nc1++;
      }
      if (no2 == 1 && nc1 == 1) thio++;
    }
  }
  d.push_back({"No_hydrazone_groups", (double)hzn});
  d.push_back({"No_oxime_groups", (double)oxm});
  d.push_back({"No_hetero_hetero_single_bonds", (double)hh});
  d.push_back({"No_peroxides", (double)per});
  d.push_back({"No_aliphatic_thioesters", (double)thio});
  d.push_back({"No_dicarbonyl_groups", (double)dicar});
  d.push_back({"No_michael_acceptors", (double)mich});
  d.push_back({"No_perhalo_ketones", (double)perh});
  d.push_back({"No_aliphatic_ketones", (double)aliket});
  d.push_back({"No_beta_heterosubstituted_carbonyls", (double)beta});
  d.push_back({"No_alpha_halocarbonyl_compounds", (double)ahc});
  d.push_back({"No_imines", (double)imin});

  // --- 에너지물질 카운터
  int o_o = 0, oh = 0, nh2 = 0, cno23 = 0;
  for (int v : m.heavy()) {
    if (els[v] == "O" && ns(v) == 2 && ndv(v) == 0) o_o++;
    if (els[v] == "O" && m.nbr(v).size() == 1 && m.fcs()[v] == 0 &&
        m.nH(v) == 1)
      oh++;
    if (els[v] == "N" && m.nbr(v).size() == 1 && m.fcs()[v] == 0 &&
        m.nH(v) == 2)
      nh2++;
    if (els[v] == "C" && !m.nbr(v).empty()) {
      int c6 = 0;
      for (int x : m.nbr(v)) if (type_code[x] == 6) c6++;
      if (c6 == 3) cno23++;
    }
  }
  d.push_back({"No__O_", (double)o_o});
  d.push_back({"No_OH", (double)oh});
  d.push_back({"No_NH2", (double)nh2});
  d.push_back({"No_C(NO2)3", (double)cno23});

  int c2 = 0, c3 = 0, nn = 0, oo = 0;
  for (const auto& e : m.bonds()) {
    int P, Q;
    if (type_code[e.first] == 6 || type_code[e.first] == 8) {
      P = e.first; Q = e.second;
    } else if (type_code[e.second] == 6 || type_code[e.second] == 8) {
      P = e.second; Q = e.first;
    } else {
      continue;
    }
    (void)P;
    if (els[Q] == "C") {
      if (ar(Q) != 0 || aux(Q) != 0) c2++;
      else if (nomul(Q)) c3++;
      else if (ntv(Q) == 0) c2++;
    } else if (els[Q] == "N") {
      nn++;
    } else if (els[Q] == "O") {
      // 상대 원자(Q)의 타입 코드 `type_code` 를 본다. 0xa 는 나이트로 자신의
      // 산소 코드이므로 나이트로 내부 N-O 는 세지 않는다.
      if (type_code[Q] != 10) oo++;
    }
  }
  d.push_back({"No_NO2_Csp2", (double)c2});
  d.push_back({"No_NO2_Csp3", (double)c3});
  d.push_back({"No_NO2_N", (double)nn});
  d.push_back({"No_NO2_O", (double)oo});

  // 고리 등급 1~4 고리의 방향족 CH 수 — 그 고리에 나이트로가 붙어 있을 때만
  int chn = 0;
  for (size_t ri = 0; ri < m.rings().size(); ri++) {
    if (!(m.ringcls((int)ri) >= 1 && m.ringcls((int)ri) <= 4)) continue;
    int nch = 0, nno = 0;
    for (int v : m.rings()[ri]) {
      if (els[v] == "C" && ns(v) == 1 && ndv(v) == 1) nch++;
      for (int x : m.nbr(v)) if (type_code[x] == 6) nno++;
    }
    if (nno > 0) chn += nch;
  }
  d.push_back({"No_CH_in_Nitroaromatic", (double)chn});
  return d;
}


Desc groups_psbx(const Mol& m) {
  const auto& els = m.els();
  int bac = 0, bes = 0, pho = 0, pes = 0;
  int sox = 0, son = 0, sul = 0, shl = 0, ses = 0, sam = 0;
  for (int a : m.heavy()) {
    const std::string& el = els[a];
    const auto& nb = m.nbr(a);
    const int deg = (int)nb.size();
    if (el == "B") {                              // 붕산·붕산 에스터
      int nO = 0, nOsub = 0;
      for (int x : nb)
        if (els[x] == "O") {
          nO++;
          if (m.nbr(x).size() != 1) nOsub++;
        }
      if (nO >= 2 && nOsub == 0) bac++;
      else if (nOsub > 0) bes++;
    } else if (el == "P") {                       // 인산·포스포네이트 에스터
      int dO = 0, sO = 0, sOsub = 0, sC = 0;
      for (int x : nb) {
        if (m.order(a, x) == 2 && els[x] == "O") dO++;
        else if (m.order(a, x) == 1) {
          if (els[x] == "O") {
            sO++;
            if (m.nbr(x).size() == 2) sOsub++;
          } else if (els[x] == "C") sC++;
        }
      }
      if (dO == 1 && sO == 2) {
        pho++;
        if (sOsub > 0 && sC > 0) pes++;
      }
    } else if (el == "S") {                       // 설폭사이드·설폰·설페이트 등
      int dO = 0, dX = 0, sC = 0, sO = 0, sOsub = 0, sN = 0, sHal = 0;
      for (int x : nb) {
        if (m.order(a, x) == 2) {
          if (els[x] == "O") dO++;
          else dX++;
        } else if (m.order(a, x) == 1) {
          if (els[x] == "C") sC++;
          else if (els[x] == "O") {
            sO++;
            if (m.nbr(x).size() == 2) sOsub++;
          } else if (els[x] == "N") sN++;
          else if (is_hal(els[x])) sHal++;
        }
      }
      bool hit = false;
      if (deg > 0) {
        if (dO == 1) {
          if (sC == 2 && dX == 0) { sox++; hit = true; }
        } else if (dO == 2) {
          hit = true;
          if (sC == 2) son++;
          else if (sO == 2) sul++;
          else if (sHal == 1) shl++;
          else if (sO == 1 && sC == 1 && sOsub == 1) ses++;
          else if (sN >= 1) sam++;
          else hit = false;
        }
      }
      (void)hit;                                  // 싸이올은 `groups_simple` 이 센다
    }
  }
  Desc d;
  d.push_back({"No_boronic_acid_groups", (double)bac});
  d.push_back({"No_boronic_ester_groups", (double)bes});
  d.push_back({"No_phosphate_groups", (double)pho});
  d.push_back({"No_phosphonate_esters", (double)pes});
  d.push_back({"No_sulfoxide_groups", (double)sox});
  d.push_back({"No_sulfone_groups", (double)son});
  d.push_back({"No_sulfate_groups", (double)sul});
  d.push_back({"No_sulfonyl_halides", (double)shl});
  d.push_back({"No_sulfonate_esters", (double)ses});
  d.push_back({"No_sulfonamide_groups", (double)sam});
  return d;
}

Desc groups_no(const Mol& m, const TypeCodes& tc,
               const std::vector<int>& aux_map, const Desc& already) {
  const auto& els = m.els();
  const auto& type_code = tc.type_code;
  int amide = 0, hydrazide = 0, imide = 0, noxide = 0, azide = 0;
  int am1 = 0, am2 = 0, am3 = 0, am4 = 0;
  int al1 = 0, al2 = 0, al3 = 0;
  int ald = 0, ketene = 0, ketone = 0, acyl = 0;
  int anhy = 0, ester = 0, aliest = 0, ether = 0;

  for (int a : m.heavy()) {
    const std::string& el = els[a];
    const auto& nb = m.nbr(a);
    const int code = type_code[a];
    if (el == "N") {                                   // 질소
      if (code == 4) {
        // No_cyano_groups 는 `groups_simple` 이 낸다 (값이 같다)
      } else if (code == 7) {
        amide++;
        for (int x : nb)
          if (els[x] == "N" && m.order(a, x) == 1) { hydrazide++; break; }
        if (aux_map[a] == 10) imide++;
      } else if (code == 6 || code == 8) {
        // No_nitro_groups 는 `groups_simple` 이 낸다
      } else if (code == 9) {
        noxide++;
      } else if (code == 5) {
        azide++;
      } else if (m.arclass(a) == 0) {
        bool mult = false;
        for (int x : nb)
          if (m.order(a, x) >= 2) mult = true;
        if (!mult) {
          int nC = 0;
          for (int x : nb)
            if (els[x] == "C") nC++;
          if (nC == (int)nb.size()) {      // 비탄소 이웃이 있으면 안 센다
            if (nC == 1) am1++;
            else if (nC == 2) am2++;
            else if (nC == 3) am3++;
            else if (nC == 4) am4++;
          }
        }
      }
    } else if (el == "O" && nb.size() == 1) {          // 말단 산소
      if (code == 0x0b || code == 0x0c) continue;      // 페놀·카복실산
      const int c = nb[0];
      if (els[c] != "C") continue;
      bool allsingle = true;
      for (int y : m.nbr(c))
        if (m.order(c, y) != 1) allsingle = false;
      if (allsingle) {                                 // 알코올
        int nC = 0;
        for (int y : m.nbr(c))
          if (els[y] == "C") nC++;
        if (nC <= 1) al1++;
        else if (nC == 2) al2++;
        else al3++;
      } else if (m.order(a, c) == 2) {                 // 카보닐
        int ns_c = 0, nd_c = 0;
        for (int y : m.nbr(c)) {
          if (m.order(c, y) == 1) ns_c++;
          if (m.order(c, y) == 2) nd_c++;
        }
        if (ns_c == 1) {                               // 알데하이드
          bool bad = false;
          for (int y : m.nbr(c))
            if (els[y] != "C" && m.order(c, y) == 1) bad = true;
          if (!bad) ald++;
        } else if (nd_c == 2) {                        // 케텐
          int nC = 0;
          for (int y : m.nbr(c))
            if (els[y] == "C") nC++;
          if (nC == 1) ketene++;
        } else {
          int nhal = 0;
          bool hasNO = false;
          for (int y : m.nbr(c)) {
            if (is_hal(els[y])) nhal++;
            if ((els[y] == "N" || els[y] == "O") && m.order(c, y) == 1)
              hasNO = true;
          }
          if (nhal >= 1) acyl++;
          else if (!hasNO) ketone++;
        }
      }
    } else if (el == "O" && nb.size() == 2) {          // 가교 산소
      if (code == 0x0f) {
        if (tc.aux_code[a] == 0x0c) {
          anhy++;
        } else {
          ester++;
          if (m.arclass(a) == 0 && m.auxclass(a) == 0) aliest++;
        }
      } else {
        int nC = 0;
        for (int y : nb)
          if (els[y] == "C") nC++;
        if (nC == 2 && m.arclass(a) == 0 && m.auxclass(a) == 0) ether++;
      }
    }
  }

  Desc d;
  d.push_back({"No_amide_groups", (double)amide});
  d.push_back({"No_hydrazide_groups", (double)hydrazide});
  d.push_back({"No_imide_groups", (double)imide});
  d.push_back({"No_N_oxide_groups", (double)noxide});
  d.push_back({"No_azide_groups", (double)azide});
  d.push_back({"No_amino_groups_primary", (double)am1});
  d.push_back({"No_amino_groups_secondary", (double)am2});
  d.push_back({"No_amino_groups_tertiary", (double)am3});
  d.push_back({"No_amino_groups_quaternary", (double)am4});
  d.push_back({"No_alcohol_groups_primary", (double)al1});
  d.push_back({"No_alcohol_groups_secondary", (double)al2});
  d.push_back({"No_alcohol_groups_tertiary", (double)al3});
  d.push_back({"No_aldehyde_groups", (double)ald});
  d.push_back({"No_ketene_groups", (double)ketene});
  d.push_back({"No_ketone_groups", (double)ketone});
  d.push_back({"No_acyl_halide_groups", (double)acyl});
  d.push_back({"No_acid_anhydride_groups", (double)anhy});
  d.push_back({"No_ester_groups", (double)ester});
  d.push_back({"No_aliphatic_esters", (double)aliest});
  d.push_back({"No_ether_groups", (double)ether});
  // 파생 — `No_CO2` = `No_ester_groups` + `No_carboxylic_acid_groups`
  double acid = 0.0;
  for (const auto& kv : already)
    if (kv.first == "No_carboxylic_acid_groups") acid = kv.second;
  d.push_back({"No_CO2", (double)ester + acid});
  d.push_back({"No_alcohol_groups", (double)(al1 + al2 + al3)});
  d.push_back({"No_amine_groups", (double)(am1 + am2 + am3 + am4)});
  return d;
}


Desc hbond_charge(const Mol& m, const TypeCodes& tc, const IonCtx& ic) {
  int don = 0, acc = 0;
  for (int a : m.heavy()) {
    const int hb = hb_code(m, a, tc, ic);
    if (hb == 1 || hb == 3) don++;
    if (hb == 2 || hb == 3) acc++;
  }
  // 네 카운터를 한 루프에서 센다.
  //   k = 이온성 그룹 코드 `ic.code` % 10  (끝자리. 1 = 양성, 2 = 음성)
  // 코드 없이 전하만 가진 원자는 이웃에 반대 부호 전하가 있으면 건너뛴다
  // — 나이트로·아자이드 같은 쌍극 구조를 빼는 장치다.
  int pos_a = 0, pos_c = 0, neg_a = 0, neg_c = 0;
  for (int a : m.heavy()) {
    const int q = ic.ion_charge[a];
    const int k = ic.code[a] % 10;
    if (k == 1) {
      pos_a++;
      if (q > 0) pos_c++;
    } else if (k == 2) {
      neg_a++;
      if (q < 0) neg_c++;
    } else if (q > 0) {
      bool skip = false;
      for (int x : m.nbr(a))
        if (ic.ion_charge[x] < 0) skip = true;
      if (skip) continue;
      pos_a++;
      pos_c++;
    } else if (q < 0) {
      bool skip = false;
      for (int x : m.nbr(a))
        if (ic.ion_charge[x] > 0) skip = true;
      if (skip) continue;
      neg_a++;
      neg_c++;
    }
  }
  Desc d;
  d.push_back({"No_H_bond_donors", (double)don});
  d.push_back({"No_H_bond_acceptors", (double)acc});
  d.push_back({"No_positive_charged_groups", (double)pos_c});
  d.push_back({"No_negative_charged_groups", (double)neg_c});
  d.push_back({"No_positive_chargable_groups", (double)pos_a});
  d.push_back({"No_negative_chargable_groups", (double)neg_a});
  return d;
}

}  // namespace gsi
