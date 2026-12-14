"""A separate pre-sized memory panel for the 21 and 22 cycle selective clocks."""
import expanded
from series import *
from hybrid import DIR,NEXT,PEAK
ENGINE='bp_selective'
TAG='selective'
def source():
    init=expanded.source()
    key='    if kind in PERIOD:'
    assert init.count(key)==1
    return init.replace(key,'''    if kind=='selective10':
        from striped import memory_clock
        design=json.load(open('/tmp/examples.json'))[name]['clock']
        x,z,_=example(name,'shared')
        return memory_clock(x,z,design,b,d,p,model)[0]
'''+key)
def config():
    ex=examples([PEAK,NEXT])
    for name in ex:ex[name]['clock']=read(DIR/name/'design.json')
    return ex
def setup():
    d=MC/ENGINE;d.mkdir(parents=True,exist_ok=True)
    ex=d/'examples.json';ex.write_text(json.dumps(config(),separators=(',',':')))
    worker=d/'selective_worker.py';worker.write_text(source())
    files=[Path('src/v2')/v for v in ('packed_bp.c','decoder_fast.py','schedules.py','pipeline.py','striped.py','venv.sh')]+[ex,worker]
    cmd='gcc -O3 -march=native -pthread -ffp-contract=off -shared -fPIC /tmp/packed_bp.c -o /tmp/bp.so -lm; . /tmp/venv.sh; /tmp/v/bin/python /tmp/selective_worker.py'
    return stage.stage(ENGINE,files,cmd)
def variants():
    return [(n,'selective10') for n in (PEAK,NEXT)]+[(NEXT,s)for s in PERIOD]+[('rot21','rot')]
def count(n,s,d,b,m,p):
    if s=='selective10':return 16384*(4,4,4,2,2,1,1)[PGRID.index(p)]
    if s=='rot':return 65536
    return expanded.count(n,s,d,b,m,p)
def rows(tag):
    assert tag==TAG
    return list(jobs(tag,variants(),count))
if __name__=='__main__':
    for task in sys.argv[1:]:
        if task=='design':points(TAG,rows(TAG))
        elif task=='setup':setup()
        elif task=='launch':launch(TAG,ENGINE,rows(TAG),minutes=180,mem=4)
        else:raise ValueError(task)
