set -eu
gcc -O3 -march=native -pthread /tmp/quartet.c -o /tmp/quartet
set -- $XIPER_POINT
/tmp/quartet "$@" > "$XIPER_RUN_OUT/hits.jsonl" 2> "$XIPER_RUN_OUT/budget.txt"
cat "$XIPER_RUN_OUT/budget.txt"
