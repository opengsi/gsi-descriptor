// SDF 입력 파서.
//
// 1986 CTfile 원자 블록의 **전하 필드(37-39열)** 만 읽고 `M  CHG` 속성
// 블록은 무시한다 — 2014 프로그램과 같은 규칙이다. 2014 입력
// (`tempSDF.sdf`)은 두 곳에 다 적혀 있어 어느 쪽을 읽어도 값이 같다.
//
// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#pragma once
#include <array>
#include <string>
#include <vector>

namespace gsi {

struct RawBond {
  int a, b, order;            // a·b 는 0 기준 원자 번호
};

struct Record {
  std::vector<std::string> els;   // 원소 기호 (수소 포함, 파일 순서)
  std::vector<int> fcs;           // 형식전하
  std::vector<RawBond> bonds;     // 파일 순서·방향 그대로
  // 3D 좌표 (0-9 · 10-19 · 20-29 열). 3D 계열만 쓴다 → `geom3d.h`
  std::vector<std::array<double, 3>> xyz;
};

// MDL 전하 코드 -> 형식전하. 0=중성 1=+3 2=+2 3=+1 5=-1 6=-2 7=-3
int mdl_charge(int code);

// `$$$$` 로 끊고 `V2000` 이 있는 레코드만 읽는다.
std::vector<Record> parse_sdf(const std::string& path);

}  // namespace gsi
