set -eu
gcc -O3 -march=native -pthread /tmp/gauge.c -o /tmp/gauge
awk -v i="$XIPER_SHARD_INDEX" -v n="$XIPER_SHARD_TOTAL" '($1%n)==(i-1)' /tmp/gauge.in | /tmp/gauge > "$XIPER_RUN_OUT/hits.txt" 2> "$XIPER_RUN_OUT/budget.txt"
wc -l "$XIPER_RUN_OUT/"*.txt
