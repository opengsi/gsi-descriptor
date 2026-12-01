#!/bin/sh
# 회귀 검사 한 벌. 두 기준값에 모두 대 본다.
#
#     sh check.sh
#
# 기대값을 **박아 두고** 대조한다. 숫자가 하나라도 달라지면 실패다 —
# 좋아지는 변화도 실패로 잡히는데, 그 편이 조용히 나빠지는 것보다 낫다.
# 의도한 변화라면 아래 숫자를 같이 고쳐라.
#
# Copyright 2014-2026 Young-Mook Kang <ymkang@magic.ai.kr>
# SPDX-License-Identifier: Apache-2.0
set -e
ROOT=$(cd "$(dirname "$0")" && pwd)
cd "$ROOT"

WANT_2014='전 레코드 일치 3366 / 3403 종'
WANT_PUBLIC='전 레코드 일치 3110 / 3403 종'

FAIL=0
step() { printf '\n== %s\n' "$1"; }
want() {   # want <설명> <기대 문자열> <실제 출력>
  if printf '%s' "$3" | grep -qF "$2"; then
    printf '   OK   %s\n' "$1"
  else
    printf '   틀림 %s\n        기대: %s\n' "$1" "$2"
    printf '%s\n' "$3" | sed 's/^/        /'
    FAIL=1
  fi
}

step "빌드"
make -s clean
W=$(make -s -j"$(nproc)" 2>&1 | grep -cE 'warning|error' || true)
[ -x gsi-calc ] || { printf '   틀림 빌드 실패\n'; exit 1; }
if [ "$W" = 0 ]; then printf '   OK   경고 없이 빌드\n'
else printf '   틀림 경고·오류 %s 줄\n' "$W"; FAIL=1; fi

step "2014 기준 — 176 개"
./gsi-calc data/2014/tempSDF.sdf out.tsv >/dev/null
want "2014 대조" "$WANT_2014" "$(python3 -I verify.py)"

step "공개 기준 — 204 개"
./gsi-calc data/public/input.sdf out-public.tsv >/dev/null
want "공개 대조" "$WANT_PUBLIC" "$(python3 -I verify.py --set public)"

printf '\n'
if [ "$FAIL" = 0 ]; then printf '모두 통과.\n'; else printf '실패가 있다. 위를 보라.\n'; fi
exit "$FAIL"
