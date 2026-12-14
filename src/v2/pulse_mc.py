"""Additional fixed-size comparison for the two optimized 252-qubit clocks."""
from series import *
import expanded,marks_mc
NAME=marks_mc.NAME
TAG='pulse'
ENGINE='bp_pulse2'
MODES=['free7','cycle11']
def source():
    code=expanded.source()
    search='    if kind in PERIOD:'
    assert code.count(search)==1
    return code.replace(search,"""    if kind in ('free7','cycle11'):
        from pulse_memory import memory_clock
        design=json.load(open('/tmp/examples.json'))[name][kind]
        x,z,_=example(name,'shared')
        return memory_clock(x,z,design,b,d,p,model)[0]
"""+search)
def config():
    cnf=examples([NAME])
    for mode in MODES:cnf[NAME][mode]=read(CIR/'selective'/NAME/mode/'design.json')
    return cnf
def setup():
    d=MC/ENGINE;d.mkdir(parents=True,exist_ok=True)
    ex=d/'examples.json';ex.write_text(json.dumps(config(),separators=(',',':')))
    worker=d/'pulse_worker.py';worker.write_text(source())
    files=[Path('src/v2')/v for v in ('packed_bp.c','decoder_fast.py','schedules.py','pipeline.py','pulse_memory.py','venv.sh')]+[ex,worker]
    cmd='gcc -O3 -march=native -pthread -ffp-contract=off -shared -fPIC /tmp/packed_bp.c -o /tmp/bp.so -lm; . /tmp/venv.sh; /tmp/v/bin/python /tmp/pulse_worker.py'
    return stage.stage(ENGINE,files,cmd)
def count(n,s,d,b,m,p):
    assert n==NAME and d==16 and s in MODES
    seq=(24,24,16,8,4,2,2)if s=='free7'else (12,12,8,4,2,2,2)
    return 16384*seq[PGRID.index(p)]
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
