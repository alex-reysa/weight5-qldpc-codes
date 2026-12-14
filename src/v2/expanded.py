"""A fixed supplemental panel for the new peak, shorter cycles and the k=8 sequence.
Uses the frozen main decoder and worker with schedule selection added only here.
"""
from fixed_bp import *
from pipeline_archive import BASE,P5,PEAK
from extra_hook import ADD
ENGINE='bp_pipe'
MORE=['qc_342_6_19','qc_378_6_21']
NAMES=BASE+P5+[PEAK]+ADD
BATCHES=['peak_high','peak_low','peak_rot','along','timing_hi','timing_lo','timing_bare','timing_pair']
def source():
    init=(ROOT/'src/v2/mc_worker.py').read_text()
    needle='    return build(*example(name,kind),b,d,p,model,kind)[0]'
    assert init.count(needle)==1
    return init.replace(needle,'''    from pipeline import pipeline,PERIOD
    if kind in PERIOD:return pipeline(*example(name,'bare' if kind=='bare7' else 'shared'),b,d,p,model,kind)[0]
'''+needle)
def setup():
    d=MC/ENGINE;d.mkdir(parents=True,exist_ok=True)
    ex=d/'examples.json';ex.write_text(json.dumps(examples(NAMES),separators=(',',':')))
    worker=d/'pipe_worker.py';worker.write_text(source())
    files=[Path('src/v2')/v for v in ('packed_bp.c','decoder_fast.py','schedules.py','pipeline.py','venv.sh')]+[ex,worker]
    cmd='gcc -O3 -march=native -pthread -ffp-contract=off -shared -fPIC /tmp/packed_bp.c -o /tmp/bp.so -lm; . /tmp/venv.sh; /tmp/v/bin/python /tmp/pipe_worker.py'
    return stage.stage(ENGINE,files,cmd)
def variants():
    return panel([PEAK],['prior420'],[22])+panel(ADD,[],[13,17])+[(n,s) for n in BASE+P5+[PEAK] for s in PERIOD]
def split(name,s,b,m,p):
    i=PGRID.index(p)
    if s in PERIOD:
        if s=='bare7':return 'timing_bare'
        if s in ('shared14','recycled16'):return 'timing_pair'
        return 'timing_hi' if i>=3 else 'timing_lo'
    if name in ADD+['rot13','rot17']:return 'along'
    if s=='rot':return 'peak_rot'
    return 'peak_high' if i>=3 else 'peak_low'
def count(name,s,d,b,m,p):
    i=PGRID.index(p)
    if s=='bare7':return (6 if i<=3 else 2)*4096
    if s=='flag9':return (4 if i<=2 else 2)*4096
    if s in ('shared14','recycled16'):return 8192
    if name in ADD+['rot13','rot17']:
        return (131072 if s=='rot' else 32768 if s=='bare' else 16384)
    return design(name,s,d,b,m,p)
def rows(tag):
    items=[]
    for row in jobs(tag,variants(),count):
        n,s,b,m,p,d,N,_=row
        if tag!=split(n,s,b,m,p):continue
        cap=131072 if s=='rot' else 65536
        for i in range(0,N,cap):
            items.append(row[:6]+[min(cap,N-i),seed(tag,*row[:6],i//cap)])
    return items
if __name__=='__main__':
    if sys.argv[1]=='design':
        for tag in BATCHES:points(tag,rows(tag))
        print(len(variants()),sum(q[-2] for t in BATCHES for q in rows(t)))
    else:
        for tag in sys.argv[1:]:
            if tag=='setup':setup();continue
            assert tag in BATCHES
            launch(tag,ENGINE,rows(tag),minutes=190,mem=4)
