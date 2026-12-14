from double_compile import *
import cloud,watch,zlib,base64,shlex
from subgraph import target
def gen():
    for s,k,name in ((6,4,'a6_5'),(9,6,'a9_28')):
        for l in range(12,420//(s*2)+1):
            g=target(s,l,k,600 if s*2*l<=300 else 722)
            if g<=l:yield name,l,g,0,1
def launch(tag,jobs,cap=1200):
    d=OUT/tag;d.mkdir(exist_ok=True)
    pairs=list(jobs)
    files={name:base64.b64encode(zlib.compress(encode(name),9)) for name in set(t[0] for t in pairs)}
    pts=[f'{l} {g} {cap} {h} {s} '.encode()+files[name] for name,l,g,h,s in pairs]
    print(len(pts),max(map(len,pts)),flush=True);assert max(map(len,pts))<=3900
    (d/'points').write_bytes(b'\n'.join(pts)+b'\n')
    (d/'params.json').write_text(json.dumps(dict(pairs=pairs,cap=cap)))
    run='gcc -O3 -march=native -pthread /tmp/parallel4.c -o /tmp/prog; set -- $XIPER_POINT; echo "$6" | python3 -c '+shlex.quote('import base64,sys,zlib;sys.stdout.buffer.write(zlib.decompress(base64.b64decode(sys.stdin.read())))')+' > /tmp/s; /tmp/prog "$1" "$2" "$3" "$4" "$5" < /tmp/s > "$XIPER_RUN_OUT/hits.txt" 2> "$XIPER_RUN_OUT/budget.txt"'
    cloud.start(tag,['src/v2/parallel4.c'],run,d/'points',16,90,reduce=cloud.zipped(['hits.txt','budget.txt']),memory=2)
    watch.fetch(tag)
if __name__=='__main__':launch('parallelA',gen())
