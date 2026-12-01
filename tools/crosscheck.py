#!/usr/bin/env python3
"""우리 계산 · 2014 기준 · 바깥 구현을 한 태그씩 삼자 대조한다.

    python3 tools/external_calc.py data/public/input.sdf > external.tsv
    python3 -I tools/crosscheck.py out-public.tsv \
            data/public/reference.sdf external.tsv [--all]

태그마다 후보 이름이 여럿일 수 있다 (`tools/external_map.py`). 가장 많이
맞는 후보를 고른다. 판정은 다섯 중 하나다.

  확증        우리 = 2014 = 바깥. 전 레코드에서 그렇다
  거저맞음     위와 같지만 기준값이 한 가지뿐이다 (대개 전부 0) — 받침이 못 된다
  불일치       우리 = 2014 인데 바깥만 다르다. 정의 차이이거나 2014 가 틀렸다
  우리틀림     우리만 다르다 — 고쳐야 한다
  섞임        레코드마다 갈린다

`--all` 을 주면 확증된 것까지 모두 찍는다.

Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
SPDX-License-Identifier: Apache-2.0
"""
import collections
import math
import re
import sys

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from external_map import MAP                               # noqa: E402

MINE, REF, EXT = sys.argv[1], sys.argv[2], sys.argv[3]
SHOW_ALL = "--all" in sys.argv
NF = {"1.#INF00": math.inf, "-1.#INF00": -math.inf, "1.#IND00": math.nan,
      "-1.#IND00": math.nan, "1.#QNAN0": math.nan, "-1.#QNAN0": math.nan}


def num(s):
    s = s.strip().rstrip("*")
    if s in NF:
        return NF[s]
    try:
        return float(s)
    except ValueError:
        return None


def eq(a, b, rel=1e-5):
    if a is None or b is None:
        return False
    if a != a or b != b:
        return a != a and b != b
    if math.isinf(a) or math.isinf(b):
        return a == b
    return abs(a - b) <= max(rel, abs(a) * rel)


def load(p):
    d = collections.defaultdict(dict)
    for line in open(p, encoding="utf-8", errors="replace"):
        f = line.rstrip("\n").split("\t")
        if len(f) != 3:
            continue
        d[int(f[0])][f[1]] = f[2]
    return d


mine, ext = load(MINE), load(EXT)
blocks = open(REF, errors="replace").read().split("$$$$")

# 기준값을 한 번만 긁는다
ref = collections.defaultdict(dict)
for k in range(min(len(blocks), max(mine) + 1)):
    for m in re.finditer(r">\s*<([^>]+)>[ \t]*\n([^\n]*)", blocks[k]):
        ref[k][m.group(1)] = m.group(2)

rows = []
for tag in sorted(MAP):
    best = None
    for cand in MAP[tag]:
        all3 = me_eng = me_wrong = mixed = n = 0
        seen = set()
        for k in sorted(mine):
            if tag not in mine[k] or cand not in ext.get(k, {}):
                continue
            r = ref.get(k, {}).get(tag)
            if r is None or r.strip() == "":
                continue
            a, b, c = num(mine[k][tag]), num(r), num(ext[k][cand])
            if a is None or b is None or c is None:
                continue
            n += 1
            seen.add(round(b, 10))
            if eq(a, b) and eq(b, c):
                all3 += 1
            elif eq(a, b):
                me_eng += 1
            elif eq(b, c):
                me_wrong += 1
            else:
                mixed += 1
        if n == 0:
            continue
        sc = (all3, -me_wrong)
        if best is None or sc > best[0]:
            best = (sc, cand, n, all3, me_eng, me_wrong, mixed, len(seen))
    if best is None:
        rows.append((tag, "-", 0, 0, 0, 0, 0, "외부 값 없음"))
        continue
    _, cand, n, all3, me_eng, me_wrong, mixed, nuniq = best
    if all3 == n and nuniq < 2:
        v = "거저맞음(값이 한 가지)"
    elif all3 == n:
        v = "확증"
    elif me_wrong + mixed == 0:
        v = "불일치(외부만 다름)"
    elif me_wrong > 0 and all3 == 0 and me_eng == 0:
        v = "우리틀림"
    else:
        v = "섞임"
    rows.append((tag, cand, n, all3, me_eng, me_wrong, mixed, v))

cnt = collections.Counter(r[7] for r in rows)
print("대조표에 올린 태그 %d 종" % len(rows))
for k, v in cnt.most_common():
    print("  %-22s %d" % (k, v))
print()
print("%-34s %-14s %5s %5s %5s %6s %5s  %s"
      % ("우리 태그", "외부 이름", "건수", "셋다", "외부만", "우리만", "섞임", "판정"))
for r in rows:
    if not SHOW_ALL and r[7] == "확증":
        continue
    print("%-34s %-14s %5d %5d %5d %6d %5d  %s" % r)
