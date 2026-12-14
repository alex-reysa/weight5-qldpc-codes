set -eu
gcc -O3 -march=native -pthread /tmp/gauge.c -o /tmp/gauge
python3 -c 'import base64,zlib,sys,os;sys.stdout.buffer.write(zlib.decompress(base64.b64decode(os.environ["XIPER_POINT"])))' > /tmp/gauge.in
/tmp/gauge < /tmp/gauge.in > "$XIPER_RUN_OUT/hits.txt" 2> "$XIPER_RUN_OUT/budget.txt"
wc -l "$XIPER_RUN_OUT/"*.txt
