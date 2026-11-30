#!/usr/bin/env bash
# usage: batch.sh <max_parallel> <listfile>
# listfile: lines of "sessionname<TAB>url<TAB>outfile"
MAXP="$1"; LIST="$2"
cd "$(dirname "$0")"
i=0
while IFS=$'\t' read -r S U O; do
  [ -z "$U" ] && continue
  (
    timeout 240 agent-browser --session "$S" open "$U" >/dev/null 2>&1
    timeout 240 agent-browser --session "$S" wait --load networkidle >/dev/null 2>&1
    timeout 240 agent-browser --session "$S" get text body > "$O" 2>&1
    echo "=== DONE $O ($(wc -c < "$O" 2>/dev/null) bytes) :: $U"
    timeout 30 agent-browser --session "$S" close >/dev/null 2>&1
  ) &
  i=$((i+1))
  if [ $((i % MAXP)) -eq 0 ]; then wait; fi
done < "$LIST"
wait
echo "ALLDONE"
