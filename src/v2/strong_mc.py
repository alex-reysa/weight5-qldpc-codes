"""Supplementary fixed design for the bare schedules found after the primary grid."""
import expanded,sys,tempfile
from series import *
from stats import XDIR
from strong_clock import PEAK,NEXT
import strong_cloud
ENGINE='bp_pipe'
EXTRA={'residue':[(NEXT,'full21'),(PEAK,'seven21'),(PEAK,'full22')]}
def config(tag):
    cnf=examples([n for n,s in EXTRA[tag]])
    for n,s in EXTRA[tag]:
        data=read(CIR/'selective'/n/'refine'/s/'design.json')
        assert data['name']==n and data['period']==7
        cnf[n][s]=data
    return cnf
def count(n,s,d,b,m,p):
    assert (n,s)in sum(EXTRA.values(),[])
    return (16384 if s=='full22' else 8192)*(10,10,6,4,2,2,2)[PGRID.index(p)]
def rows(tag):
    ans=[]
    for r in jobs(tag,EXTRA[tag],count):
        for i in range(0,r[-2],32768):
            ans.append(r[:6]+[min(32768,r[-2]-i),seed(tag,*r[:6],i//32768)])
    return ans
def payload(tag,save=False):
    d=MC/tag
    if save:d.mkdir(exist_ok=True,parents=True)
    cfg=d/'examples.json'
    if save:cfg.write_text(json.dumps(config(tag),separators=(',',':')))
    assert read(cfg)==config(tag)
    files=['src/v2/strong_cloud.py','src/v2/pulse_memory.py',cfg]
    rid,cmd=stage.use(ENGINE)
    cmd=cmd[:cmd.index('; sh ')]+'''; python3 /tmp/strong_cloud.py "$XIPER_RUN_IN/0/bundle.sh"; gcc -O3 -march=native -pthread -ffp-contract=off -shared -fPIC /tmp/packed_bp.c -o /tmp/bp.so -lm; . /tmp/venv.sh; /tmp/v/bin/python /tmp/strong_worker.py'''
    size=len(cloud.payload(files,cmd))
    assert size<8192,size
    print('additional worker',size,flush=True)
    return rid,cmd,files
def test(tag):
    cfg=config(tag)
    path=MC/tag/'examples.json'
    with tempfile.TemporaryDirectory()as t:
        folder=Path(t)
        strong_cloud.setup(folder,(XDIR/ENGINE/'out/bundle.sh').read_text())
        for file in ('packed_bp.c','decoder_fast.py','schedules.py','pipeline.py','venv.sh'):
            assert (folder/file).read_bytes()==(ROOT/'src/v2'/file).read_bytes()
        text=(folder/'strong_worker.py').read_text().replace('/tmp/examples.json',str(path))
        # Compare just the synthesized Stim files. Monte Carlo runs on Linux.
        text=text[:text.index('def outcome_bits')].replace('from decoder_fast import matrices,pack,decode','')
        env={};exec(text,env)
        for n,s in EXTRA[tag]:
            doc=load_doc(n)
            for v in read(CIR/'selective'/n/'refine'/s/'archive.json'):
                job=[n,s,v['basis'],v['model'],.001,v['rounds']]
                c=env['circuit'](job)
                assert hashlib.sha256(str(c).encode()).hexdigest()==v['files'][0]['sha256']
        print('PASS additional clock worker matches the Stim archive',len(EXTRA[tag])*8,flush=True)
def design(tag):
    rid,cmd,files=payload(tag,True)
    points(tag,rows(tag))
    (MC/tag/'source.json').write_text(json.dumps(dict(bundle=ENGINE,id=rid)))
    test(tag)
def launch_extra(tag,mem=3,minutes=60):
    rid,cmd,files=payload(tag)
    assert read(MC/tag/'jobs.json')==rows(tag)
    cloud.start(tag,files,cmd,MC/tag/'points',16,minutes,reduce=cloud.zipped(['env.jsonl','outcomes.jsonl']),memory=mem,extra=['--in',rid])
if __name__=='__main__':
    tag=sys.argv[2]if len(sys.argv)>2 else 'residue'
    if sys.argv[1]=='design':design(tag)
    if sys.argv[1]=='launch':launch_extra(tag,*map(int,sys.argv[3:]))
