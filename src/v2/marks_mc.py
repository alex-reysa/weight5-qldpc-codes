"""Fixed sample plan for the period-three Fano modification."""
from series import *
import expanded
NAME='mask_252_6_16'
TAG='marks'
# Same worker and data, staged again after the loss of point #833.
ENGINE='bp_marks2'
MODES=['bare','flag','shared',*PERIOD]
def setup():
    d=MC/'bp_marks';d.mkdir(parents=True,exist_ok=True)
    ex=d/'examples.json';ex.write_text(json.dumps(examples([NAME]),separators=(',',':')))
    worker=d/'pipe_worker.py';worker.write_text(expanded.source())
    files=[Path('src/v2')/v for v in ('packed_bp.c','decoder_fast.py','schedules.py','pipeline.py','venv.sh')]+[ex,worker]
    cmd='gcc -O3 -march=native -pthread -ffp-contract=off -shared -fPIC /tmp/packed_bp.c -o /tmp/bp.so -lm; . /tmp/venv.sh; /tmp/v/bin/python /tmp/pipe_worker.py'
    return stage.stage(ENGINE,files,cmd)
def count(n,s,d,b,m,p):
    # No response-adaptive stopping. Shorter clocks get more samples at low p.
    assert (n,d)==(NAME,16)
    k=PGRID.index(p)
    seq=(10,10,8,4,2,1,1)if s in ('bare7','flag9','bare')else (8,6,4,3,2,1,1) if s=='flag'else (5,4,2,2,1,1,1)
    return 16384*seq[k]
def rows(tag):
    assert tag==TAG
    items=[]
    for r in jobs(tag,[(NAME,s)for s in MODES],count):
        for i in range(0,r[-2],65536):
            items.append(r[:6]+[min(65536,r[-2]-i),seed(tag,*r[:6],i//65536)])
    return items
if __name__=='__main__':
    for t in sys.argv[1:]:
        if t=='design':points(TAG,rows(TAG))
        elif t=='setup':setup()
        elif t=='launch':launch(TAG,ENGINE,rows(TAG),minutes=190,mem=4)
        else:raise ValueError(t)
