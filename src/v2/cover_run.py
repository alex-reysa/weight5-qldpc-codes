from cloud import *
from watch import fetch
def launch(tag,attempts,cap,nonce):
    src=['src/v2/cover5.c']
    cmd=f'gcc -O3 -march=native -pthread /tmp/cover5.c -o /tmp/c5; /tmp/c5 "$XIPER_SHARD_INDEX" {attempts} {cap} {nonce} > "$XIPER_RUN_OUT/hits.txt" 2> "$XIPER_RUN_OUT/budget.txt"'
    red='''set -eu; cp "$XIPER_RUN_IN/index.json" "$XIPER_RUN_OUT/index.json"; cat "$XIPER_RUN_IN"/*/budget.txt | gzip -cn | base64 -w 512 > "$XIPER_RUN_OUT/budget.txt.b64"; cat "$XIPER_RUN_IN"/*/hits.txt | sort -k5,5 -u | gzip -cn | base64 -w 512 > "$XIPER_RUN_OUT/hits.txt.b64"'''
    start(tag,src,cmd,minutes=60,reduce=red,memory=2)
    fetch(tag)
if __name__=='__main__':launch(sys.argv[1],*map(int,sys.argv[2:]))
