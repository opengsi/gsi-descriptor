// 디스크립터 계산기 — 2014 년 계산 결과 재현.
//
//     gsi-calc <입력.sdf> [출력.tsv]
//     gsi-calc --dump-rings <입력.sdf> [출력.tsv]
//     gsi-calc --dump-types <입력.sdf> [출력.tsv]
//
// 출력은 `레코드번호<TAB>태그<TAB>값` 세 열이다. 저장소의 검증
// 스크립트가 이것을 2014 `output.sdf` 와 대조한다.
//
// `--dump-rings` 는 고리마다 `_ring<번호>` = 고리 등급과
// `_ringatoms<번호>` = 고리를 이루는 원자 번호를, `--dump-types` 는
// 원자마다 `_type_code<번호>` · `_aux_code<번호>` · `_sulfonyl_o<번호>`
// 등을 찍는다. 둘 다 출력 태그로 직접 드러나지 않는 중간값이라 어긋난
// 디스크립터의 원인을 좁힐 때 쓴다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include <cstdio>
#include <map>
#include <string>

#include "gsi/alogp98.h"
#include "gsi/ammon.h"
#include "gsi/atomtype.h"
#include "gsi/charge.h"
#include "gsi/counts.h"
#include "gsi/detonation.h"
#include "gsi/energetic.h"
#include "gsi/estate.h"
#include "gsi/autocorr2d.h"
#include "gsi/bcut.h"
#include "gsi/benson.h"
#include "gsi/cats.h"
#include "gsi/chi.h"
#include "gsi/cpsa.h"
#include "gsi/galvez.h"
#include "gsi/info2d.h"
#include "gsi/shape.h"
#include "gsi/slogp.h"
#include "gsi/struct2d.h"
#include "gsi/topo.h"
#include "gsi/groups.h"
#include "gsi/ionize.h"
#include "gsi/misc2d.h"
#include "gsi/mpeoe.h"
#include "gsi/vsa.h"
#include "gsi/auto3d.h"
#include "gsi/geom3d.h"
#include "gsi/geom3dd.h"
#include "gsi/surf3d.h"
#include "gsi/comma2.h"
#include "gsi/whim3d.h"
#include "gsi/morse3d.h"
#include "gsi/rdf3d.h"
#include "gsi/mol.h"
#include "gsi/sdf.h"

int main(int argc, char** argv) {
  int ai = 1;
  bool dump_rings = false, dump_types = false;
  if (argc > ai && std::string(argv[ai]) == "--dump-rings") {
    dump_rings = true;
    ai++;
  } else if (argc > ai && std::string(argv[ai]) == "--dump-types") {
    dump_types = true;
    ai++;
  }
  if (argc <= ai) {
    std::fprintf(stderr,
                 "쓰기: %s [--dump-rings | --dump-types] <입력.sdf> "
                 "[출력.tsv]\n",
                 argv[0]);
    return 2;
  }
  const auto recs = gsi::parse_sdf(argv[ai]);
  FILE* out = (argc > ai + 1) ? std::fopen(argv[ai + 1], "w") : stdout;
  if (!out) {
    std::fprintf(stderr, "쓸 수 없다: %s\n", argv[ai + 1]);
    return 2;
  }
  for (size_t k = 0; k < recs.size(); k++) {
    gsi::Mol m(recs[k]);
    if (dump_rings) {
      for (size_t ri = 0; ri < m.rings().size(); ri++) {
        std::fprintf(out, "%zu\t_ring%zu\t%d\n", k, ri, m.ringcls((int)ri));
        // 고리를 이루는 원자 번호. 고리끼리 어디서 붙었는지 보려면 필요하다
        std::string mem;
        for (int v : m.rings()[ri])
          mem += (mem.empty() ? "" : ",") + std::to_string(v);
        std::fprintf(out, "%zu\t_ringatoms%zu\t%s\n", k, ri, mem.c_str());
      }
      continue;
    }
    if (dump_types) {
      const auto tc = gsi::atom_types(m);
      const auto ch = gsi::mpeoe(gsi::mpeoe_build(m, tc));
      for (int i : m.heavy()) {
        std::fprintf(out, "%zu\t_type_code%d\t%d\n", k, i, tc.type_code[i]);
        std::fprintf(out, "%zu\t_aux_code%d\t%d\n", k, i, tc.aux_code[i]);
        std::fprintf(out, "%zu\t_sulfonyl_o%d\t%d\n", k, i,
                     tc.sulfonyl_o[i]);
        std::fprintf(out, "%zu\t_hyb%d\t%d\n", k, i, m.hyb(i));
        std::fprintf(out, "%zu\t_aux_map%d\t%d\n", k, i,
                     gsi::aux_code_map(m, tc)[i]);
        const auto ic2 = gsi::ionize(m, tc);
        std::fprintf(out, "%zu\t_ion_charge%d\t%d\n", k, i,
                     ic2.ion_charge[i]);
        std::fprintf(out, "%zu\t_ion%d\t%d\n", k, i, ic2.code[i]);
        std::fprintf(out, "%zu\t_hb%d\t%d\n", k, i,
                     gsi::hb_code(m, i, tc, ic2));
        std::fprintf(out, "%zu\t_hyd%d\t%d\n", k, i,
                     gsi::hydrophobic_code(m, i, tc, ic2));
        std::fprintf(out, "%zu\t_q%d\t%.15g\n", k, i, ch.q[m.hpos(i)]);
        std::fprintf(out, "%zu\t_qh%d\t%.15g\n", k, i, ch.qh[m.hpos(i)]);
      }
      continue;
    }
    // `struct2d` 는 앞서 찍은 계수·그룹 값을 다시 읽으므로 모아 둔다
    std::map<std::string, double> all;
    auto emit = [&](const gsi::Desc& d) {
      for (const auto& kv : d) {
        std::fprintf(out, "%zu\t%s\t%.12g\n", k, kv.first.c_str(), kv.second);
        all[kv.first] = kv.second;
      }
    };
    emit(gsi::counts_basic(m));
    emit(gsi::counts_rings(m));
    emit(gsi::counts_pairs(m));
    const auto tc = gsi::atom_types(m);
    const auto aux_map = gsi::aux_code_map(m, tc);
    const auto simple = gsi::groups_simple(m, tc);
    emit(simple);
    emit(gsi::groups_rest(m, tc));
    emit(gsi::groups_psbx(m));
    emit(gsi::groups_no(m, tc, aux_map, simple));
    const auto ic = gsi::ionize(m, tc);
    emit(gsi::hbond_charge(m, tc, ic));
    emit(gsi::vsa_descriptors(m, tc, ic));
    emit(gsi::charge_descriptors(m, tc));
    emit(gsi::estate_descriptors(m, tc, ic));
    emit(gsi::galvez_descriptors(m));
    emit(gsi::chi_descriptors(m));
    emit(gsi::topo_descriptors(m));
    emit(gsi::shape_descriptors(m));
    emit(gsi::info2d_descriptors(m));
    emit(gsi::cpsa_descriptors(m, tc, ic));
    emit(gsi::cats_descriptors(m, tc, ic));
    emit(gsi::autocorr2d_descriptors(m, tc));
    emit(gsi::slogp_descriptors(m));
    emit(gsi::alogp98_descriptors(m, tc));
    emit(gsi::bcut_descriptors(m, tc));
    emit(gsi::misc2d_descriptors(m, tc, ic));
    emit(gsi::struct2d_descriptors(m, all));
    emit(gsi::energetic_descriptors(m, tc, ic, all));
    emit(gsi::benson_descriptors(m, tc));
    emit(gsi::salmon_descriptors(m, tc));
    emit(gsi::ammon_descriptors(m, tc));
    // 값이 문자열인 디스크립터. 줄바꿈은 `\n` 두 글자로 바꿔 한 줄에 담는다
    for (const auto& kv : gsi::detonation_descriptors(m, tc)) {
      std::string v;
      for (char ch : kv.second) {
        if (ch == '\n')
          v += "\\n";
        else
          v += ch;
      }
      std::fprintf(out, "%zu\t%s\t%s\n", k, kv.first.c_str(), v.c_str());
    }
    // 3D 계열 — `Geom::is3d` 를 통과한 레코드에서만 찍는다. 2014 출력도
    // 그런 레코드에만 3D 값이 있다
    const gsi::Geom g(m, recs[k]);
    if (g.is3d()) {
      emit(gsi::auto3d_descriptors(m, g));
      emit(gsi::morse3d_descriptors(m, g));
      emit(gsi::rdf3d_descriptors(m, g));
      emit(gsi::rdf3d_pair_descriptors(m, g, tc, ic));
      emit(gsi::geom3d_descriptors(m, g));
      emit(gsi::surf3d_descriptors(m, g));
      emit(gsi::whim3d_descriptors(m, g));
      emit(gsi::comma2_descriptors(m, g));
    }
  }
  if (out != stdout) std::fclose(out);
  std::fprintf(stderr, "레코드 %zu개\n", recs.size());
  return 0;
}
