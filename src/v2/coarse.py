"""Batch point strings without changing cells, seed allocation or worker code."""
from codes import ROOT,OUT,put,read,digest
from coarse_worker import sha,compact,point,verify
from pathlib import Path
import sys,json,zlib,base64
import cloud
from collections import Counter
D=ROOT/'results/xiper_downloads'
C=OUT/'coarse'
M=OUT/'mc'
P=[.0008,.001,.0015,.002,.003,.004,.005]
full=['along','timing_lo','marks','pulse']
def engine(tag):
    if tag in ['along','timing_lo','timing_hi','timing_bare','peak_rot']:return 'bp_pipe'
    if tag=='selective':return 'bp_selective'
    if tag=='marks':return 'bp_marks2'
    if tag=='pulse':return 'bp_pulse2'
    return read(M/tag/'source.json')['bundle']
def lines(tag):return (M/tag/'points').read_text().splitlines()
def get(tag,i):
    j,rows=json.loads(zlib.decompress(base64.b64decode(lines(tag)[i])))
    assert i==j
    return rows
def encode(profiles,tag,row):
    name,s,k,m,p,d,n,h=row
    if [name,s,d]not in profiles:profiles.append([name,s,d])
    a=profiles.index([name,s,d])
    a=2*a+'XZ'.index(k)
    a=2*a+['standard','si1000'].index(m)
    a=7*a+P.index(p)
    assert n%4096==0 and 0<n<64*4096
    a=64*a+n//4096
    r,=[u for u in range(8)if int(sha(compact([tag,*row[:6],u]))[:15],16)==h]
    return a*8+r
def config(assign,ex):
    profiles=[];shards=[[]for _ in range(8)];engines=[];ids=[]
    idx=0
    for tag,points in assign.items():
        d=D/engine(tag)
        h=read(d/'manifest-input.json')['digest']
        assert h==digest(d/'bundle.sh')
        if h not in engines:
            engines.append(h)
            ids.append(engine(tag))
        j=engines.index(h)
        for i in points:
            a=get(tag,i)
            b=[encode(profiles,tag,x) for x in a]
            assert point(tag,profiles,b)==a
            shards[idx%8].append([tag,i,j,b])
            idx+=1
    assert all(shards)
    cfg=dict(profiles=profiles,engines=engines,ex=ex,shards=shards)
    cfg['check']=verify(cfg)
    return cfg,ids
def static(name,save=False):
    from leaf_promote import winners,certify_one,PATH,location
    import ex_cloud
    d=OUT/'cert'/name
    if save:d.mkdir(exist_ok=True)
    paths=[]
    for key,row in winners().items():
        if key[2]<20:continue
        if save:certify_one(key,row)
        paths.append(PATH/(location(key)+'.json'))
    a=[str(f.relative_to(ROOT))for f in paths]
    jobs=[ex_cloud.job(read(f))for f in paths]
    if save:
        put(d/'paths.json',a)
        (d/'ex_input.json').write_bytes(compact(jobs))
    assert a==read(d/'paths.json') and jobs==read(d/'ex_input.json')
    return d/'ex_input.json'
def command(name,assign,ex,save=False):
    d=C/name;files=['src/v2/coarse_worker.py',str((d/'work.json').relative_to(ROOT))]
    if ex:files.extend(['src/v2/exclude_worker.py',str(static(name,save).relative_to(ROOT))])
    cfg,ids=config(assign,ex)
    if save:
        d.mkdir(exist_ok=True,parents=True)
        put(d/'assignment.json',dict(tasks=assign,ex=ex))
        (d/'work.json').write_bytes(compact(cfg))
    assert read(d/'work.json')==cfg
    cmd='python3 -u /tmp/coarse_worker.py'
    if name=='close2':
        from final_overlay import materialize
        files,cmd=materialize(d,files,cfg,ids,save)
    keys=['events.jsonl']+(['ex.jsonl']if ex else [])
    return files,cmd,ids,cloud.zipped(keys)
def minutes(name):
    # The last batch may include several of the longer rotated-patch points.
    return {'close1':180, 'close2':360}[name]
def prepare(name,assign,ex,submit=False):
    if (D/name/'scope.txt').exists():
        raise ValueError('preserving inputs of a launched scope')
    files,cmd,ids,reducer=command(name,assign,ex,True)
    size=len(cloud.payload(files,cmd))
    print(name,ids,'point strings',sum(map(len,assign.values())),'payload',size,flush=True)
    if not submit:return
    extra=[]
    for t in ids:
        d=D/t;rid=read(d/'manifest.json')['runId']
        assert digest(d/'bundle.sh')==digest(d/'out/bundle.sh')
        assert read(d/'manifest.json')['result']=='passed'
        extra+=['--in',rid]
        for tag in assign:
            if t==engine(tag):
                f=M/tag/'source.json'
                source=dict(bundle=t,id=rid)
                if not f.exists():put(f,source)
                assert read(f)==source
    assert size<8192
    cloud.start(name,files,cmd,8,8,minutes(name),reduce=reducer,memory=6,threads=4,extra=extra)
def standard(name):
    if name=='close1':return dict(along=list(range(16)),timing_lo=list(range(16)),selective=[1]),True
    if name=='close2':
        tasks=dict(marks=list(range(16)),pulse=list(range(16)))
        import unissued
        for t,(base,*_) in unissued.CASES.items():
            unissued.verify(t)
            tasks[base]=unissued.indices(t)
        for p in sorted((OUT/'recovery').glob('*/close2.json')):
            r=read(p)
            assert r['retry']==name and r['original']==p.parent.name
            tag=r['coarse']
            assert tag not in full and len(r['lost'])==len(r['points'])
            for v,i in zip(r['lost'],r['points'],strict=True):
                assert v['state']=='canceled' or v['result'] in ('inconclusive','failed')
                q=tasks.setdefault(tag,[])
                assert i not in q
                q.append(i)
        return tasks,False
    raise ValueError(name)
if __name__=='__main__':
    name=sys.argv[1]
    prepare(name,*standard(name),'submit'in sys.argv)
