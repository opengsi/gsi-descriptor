#!/usr/bin/env python3
"""계산기 출력을 기준값과 대조한다.

    python3 -I verify.py [--set 2014|public] [태그,태그,...]

기준값은 두 벌이다 (`data/` 아래).
  2014   `tempSDF.sdf` 176 개와 그 출력. 기본값. 계산 결과는 `out.tsv`.
  public `input.sdf` 204 개와 그 출력. 계산 결과는 `out-public.tsv`.

태그를 주면 그것만 본다. 안 주면 출력에 있는 태그 전부다.
허용오차는 절대 1e-5 와 상대 1e-5 중 큰 쪽이다 — 기준값이 소수 여섯째
자리까지만 찍기 때문이다.

Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
SPDX-License-Identifier: Apache-2.0
"""
import os
import collections
import math
import re
import sys

# 저장소 뿌리 — 이 파일이 있는 곳
ROOT = os.path.dirname(os.path.abspath(__file__))
SETS = {
    "2014":   (ROOT + "/out.tsv",        ROOT + "/data/2014/output.sdf"),
    "public": (ROOT + "/out-public.tsv", ROOT + "/data/public/reference.sdf"),
}
LIMIT = 12


# 2014 출력은 Benson·Salmon 그룹표에 없는 타입이 있으면 값 뒤에 `**` 를
# 붙이고, 비유한값을 `1.#INF00` 류로 찍는다. 둘 다 숫자로 받아 줘야 그
# 레코드가 비교에서 조용히 빠지지 않는다.
NONFINITE = {"1.#INF00": math.inf, "-1.#INF00": -math.inf,
        "1.#IND00": math.nan, "-1.#IND00": math.nan,
        "1.#QNAN0": math.nan, "-1.#QNAN0": math.nan}


# 2014 출력에서 이 네 칸은 의미 없는 문자열이다 — 그룹 이름을 하나도 만들지
# 못한 분자에서 실행마다 달라지는 값이 찍혔다. 재현할 수 없으므로 비교에서
# 뺀다.
GARBAGE = {(60, "Benson_empty_atom_types"), (60, "Salmon_empty_atom_types"),
           (91, "Benson_empty_atom_types"),
           (175, "Benson_empty_atom_types")}


def _num(s):
    s = s.strip().rstrip("*")
    if s in NONFINITE:
        return NONFINITE[s]
    try:
        return float(s)
    except ValueError:
        return None


def _same(v, ref):
    """비유한값은 종류가 같으면 같다 — `inf - inf` 는 NaN 이라 뺄셈으로는
    비교가 안 된다."""
    if ref != ref or v != v:
        return ref != ref and v != v
    if math.isinf(ref) or math.isinf(v):
        return ref == v
    return abs(ref - v) <= max(1e-5, abs(ref) * 1e-5)


def main():
    args = sys.argv[1:]
    name = "2014"
    if args and args[0] == "--set":
        if len(args) < 2 or args[1] not in SETS:
            print("쓰기: verify.py [--set %s] [태그,...]" % "|".join(SETS))
            return 2
        name, args = args[1], args[2:]
    global TSV, REF
    TSV, REF = SETS[name]
    only = set(args[0].split(",")) if args else None
    mine = collections.defaultdict(dict)
    for line in open(TSV, encoding="utf-8"):
        k, tag, val = line.rstrip("\n").split("\t")
        if only and tag not in only:
            continue
        mine[int(k)][tag] = val

    blocks = open(REF, errors="replace").read().split("$$$$")
    tags = sorted({t for d in mine.values() for t in d})
    ok = collections.Counter()
    tot = collections.Counter()
    bad = []
    for k, d in sorted(mine.items()):
        if k >= len(blocks):
            break
        for tag, v in d.items():
            # `*_empty_atom_types` 만 값이 여러 줄이다. 나머지는 한 줄만
            # 집는다 — 빈 값을 다음 태그로 오인하지 않으려는 기존 규칙이다
            if tag.endswith("_empty_atom_types"):
                mm = re.search(r">  <%s>\n(.*?)(?:\n\n|\n>  <|\Z)"
                               % re.escape(tag), blocks[k], re.S)
            else:
                mm = re.search(r">\s*<%s>[ \t]*\n([^\n]*)" % re.escape(tag),
                               blocks[k])
            if mm is None:
                continue
            r = mm.group(1)
            if r.strip() == "" or (name == "2014" and (k, tag) in GARBAGE):
                continue                      # 빈 칸·재현 불가 칸은 못 댄다
            fv, fr = _num(v), _num(r)
            if fv is None or fr is None:
                # 수치로 못 읽으면 **문자열 그대로** 댄다. `**` 표시와
                # `-1.#IND00` 같은 비유한 표기까지 글자 단위로 같아야 한다.
                tot[tag] += 1
                if v.replace("\\n", "\n") == r:
                    ok[tag] += 1
                elif len(bad) < LIMIT:
                    bad.append((k, tag, r, v))
                continue
            tot[tag] += 1
            if _same(fv, fr):
                ok[tag] += 1
            elif len(bad) < LIMIT:
                bad.append((k, tag, fr, fv))

    full = [t for t in tags if tot[t] and ok[t] == tot[t]]
    print("태그 %d종 · 비교 %d건" % (len(tags), sum(tot.values())))
    print("전 레코드 일치 %d / %d 종" % (len(full), len(tags)))
    for t in tags:
        if tot[t] == 0:
            print("  %-28s 비교 불가 (기준값 없음)" % t)
        elif ok[t] != tot[t]:
            print("  %-28s %d / %d" % (t, ok[t], tot[t]))
    for k, t, r, v in bad:
        print("rec%-4d %-28s ref=%-16r mine=%r" % (k, t, r, v))
    return 0 if len(full) == len(tags) else 1


if __name__ == "__main__":
    sys.exit(main())
