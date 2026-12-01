#!/usr/bin/env python3
"""우리 계산 · 2014 엔진 · RDKit 세 값을 나란히 대 본다.

    python3 -I tools/three_way.py <계산.tsv> <기준.sdf> <rdkit.tsv>

"우리와 엔진이 같은데 RDKit 만 다르다" 는 곳이 중요하다 — 2014 소프트웨어의
정의가 널리 쓰이는 정의와 다르다는 뜻이고, 우리는 그것을 그대로 따라간
것이기 때문이다.

Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
SPDX-License-Identifier: Apache-2.0
"""
import collections
import math
import re
import sys

MINE, REF, RD = sys.argv[1], sys.argv[2], sys.argv[3]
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


def eq(a, b):
    if a is None or b is None:
        return False
    if a != a or b != b:
        return a != a and b != b
    if math.isinf(a) or math.isinf(b):
        return a == b
    return abs(a - b) <= max(1e-5, abs(a) * 1e-5)


def load_tsv(p):
    d = collections.defaultdict(dict)
    for line in open(p, encoding="utf-8"):
        k, t, v = line.rstrip("\n").split("\t")
        d[int(k)][t] = v
    return d


mine, rd = load_tsv(MINE), load_tsv(RD)
blocks = open(REF, errors="replace").read().split("$$$$")
tags = sorted({t for d in rd.values() for t in d})

print("%-22s %7s %7s %7s  %s" % ("태그", "셋다", "우리=엔진", "셋다다름", "판정"))
for t in tags:
    all3 = me_eng = disagree = miss = 0
    examples = []
    for k in sorted(rd):
        if t not in mine.get(k, {}) or t not in rd[k]:
            miss += 1
            continue
        m = re.search(r">\s*<%s>[ \t]*\n([^\n]*)" % re.escape(t), blocks[k])
        if m is None or m.group(1).strip() == "":
            miss += 1
            continue
        a, b, c = num(mine[k][t]), num(m.group(1)), num(rd[k][t])
        if eq(a, b) and eq(b, c):
            all3 += 1
        elif eq(a, b):
            me_eng += 1
            if len(examples) < 2:
                examples.append((k, b, c))
        else:
            disagree += 1
    if miss and not (all3 or me_eng or disagree):
        print("%-22s %7s %7s %7s  기준값 없음" % (t, "-", "-", "-"))
        continue
    verdict = "일치"
    if me_eng:
        verdict = "2014 정의가 RDKit 과 다름 (예: 엔진=%g RDKit=%g)" % (
            examples[0][1], examples[0][2])
    if disagree:
        verdict += " · 우리≠엔진 %d" % disagree
    print("%-22s %7d %9d %8d  %s" % (t, all3, me_eng, disagree, verdict))
