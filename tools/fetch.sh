#!/bin/bash
# usage: fetch.sh <session> <url> <outfile>
S="$1"; U="$2"; O="$3"
timeout 240 agent-browser --session "$S" open "$U" >/dev/null 2>&1
timeout 240 agent-browser --session "$S" wait --load networkidle >/dev/null 2>&1
timeout 240 agent-browser --session "$S" get text body > "$O" 2>&1
echo "=== DONE $O ($(wc -c < "$O") bytes) :: $U"
