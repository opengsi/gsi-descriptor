// Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
// SPDX-License-Identifier: Apache-2.0
#include "sdf.h"

#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace gsi {

int mdl_charge(int code) {
  switch (code) {
    case 1: return 3;
    case 2: return 2;
    case 3: return 1;
    case 5: return -1;
    case 6: return -2;
    case 7: return -3;
    default: return 0;
  }
}

namespace {

// 고정폭 열에서 정수를 뽑는다. 빈 칸은 0 이다.
int col_int(const std::string& s, size_t from, size_t to) {
  if (from >= s.size()) return 0;
  std::string t = s.substr(from, std::min(to, s.size()) - from);
  size_t i = t.find_first_not_of(" \t\r");
  if (i == std::string::npos) return 0;
  size_t j = t.find_last_not_of(" \t\r");
  return std::stoi(t.substr(i, j - i + 1));
}

// 고정폭 열에서 실수 하나. 빈 칸은 0 이다.
double col_dbl(const std::string& s, size_t from, size_t to) {
  if (from >= s.size()) return 0.0;
  std::string t = s.substr(from, std::min(to, s.size()) - from);
  size_t i = t.find_first_not_of(" \t\r");
  if (i == std::string::npos) return 0.0;
  size_t j = t.find_last_not_of(" \t\r");
  return std::stod(t.substr(i, j - i + 1));
}

std::string col_str(const std::string& s, size_t from, size_t to) {
  if (from >= s.size()) return "";
  std::string t = s.substr(from, std::min(to, s.size()) - from);
  size_t i = t.find_first_not_of(" \t\r");
  if (i == std::string::npos) return "";
  size_t j = t.find_last_not_of(" \t\r");
  return t.substr(i, j - i + 1);
}

}  // namespace

std::vector<Record> parse_sdf(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw std::runtime_error("열 수 없다: " + path);
  std::ostringstream ss;
  ss << in.rdbuf();
  const std::string txt = ss.str();

  std::vector<Record> out;
  size_t pos = 0;
  while (pos <= txt.size()) {
    size_t end = txt.find("$$$$", pos);
    std::string rec = txt.substr(pos, (end == std::string::npos)
                                          ? std::string::npos : end - pos);
    pos = (end == std::string::npos) ? txt.size() + 1 : end + 4;

    // 줄 나누기
    std::vector<std::string> lines;
    {
      size_t p = 0;
      while (p <= rec.size()) {
        size_t q = rec.find('\n', p);
        std::string l = rec.substr(p, (q == std::string::npos)
                                          ? std::string::npos : q - p);
        if (!l.empty() && l.back() == '\r') l.pop_back();
        lines.push_back(l);
        if (q == std::string::npos) break;
        p = q + 1;
      }
    }
    int ci = -1;
    for (size_t i = 0; i < lines.size(); i++)
      if (lines[i].find("V2000") != std::string::npos) { ci = (int)i; break; }
    if (ci < 0) continue;

    Record r;
    const int na = col_int(lines[ci], 0, 3);
    const int nb = col_int(lines[ci], 3, 6);
    for (int k = 0; k < na; k++) {
      const std::string& l = lines[ci + 1 + k];
      r.els.push_back(col_str(l, 31, 34));
      r.fcs.push_back(mdl_charge(col_int(l, 36, 39)));
      r.xyz.push_back({col_dbl(l, 0, 10), col_dbl(l, 10, 20),
                       col_dbl(l, 20, 30)});
    }
    for (int k = 0; k < nb; k++) {
      const std::string& l = lines[ci + 1 + na + k];
      r.bonds.push_back({col_int(l, 0, 3) - 1, col_int(l, 3, 6) - 1,
                         col_int(l, 6, 9)});
    }
    out.push_back(std::move(r));
  }
  return out;
}

}  // namespace gsi
