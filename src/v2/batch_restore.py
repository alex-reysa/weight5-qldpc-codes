"""One loss-only recovery for scope 82, gated by the original terminal index.

The original reducer, including every failed attempt, remains unchanged.
A new shard runs only whole, unrecovered point strings with their original
simulation sources and original seeds. No network use in offline checks.
"""
from datetime import datetime, timezone, timedelta
from itertools import chain
import json,sys,zlib
import cloud
from coarse import ROOT,D,C,point,verify,compact,engine,get,digest,put,read
from stats import checkfiles
from ledger import shape
from resume_points import incomplete

ORIGINAL='close2'
TAG='restore82'
OLD=C/ORIGINAL
NEW=C/TAG
DELAY=timedelta(seconds=120)
def now():
    return datetime.now(timezone.utc)

def index(tag, n):
    d=D/tag
    checkfiles(tag)
    m=read(d/'manifest.json')
    assert {q['path'] for q in m['files']}=={'out/index.json','out/events.jsonl.b64'}
    raw=read(d/'out/index.json')
    assert raw['kind']=='sweep' and raw['scope']==(d/'scope.txt').read_text().strip()
    assert len(raw['entries'])==len({v['runId'] for v in raw['entries']})==n
    for i,v in enumerate(raw['entries'],1):
        assert v['ended'] and v['index']==i and v['point']==str(i)
        if incomplete(v):
            assert tag==ORIGINAL and v['outputs']=='none'
        else:
            assert (v['state'],v['result'],v['outputs'])==('completed','passed','mounted')
    return raw

def terminal(save=False):
    """Take the timestamp only after all attempts and their reducer have ended."""
    d=D/ORIGINAL
    view=index(ORIGINAL,8)
    assert view['scope']=='scope-82'
    meta=NEW/'finished.json'
    lost={}
    source=zlib.decompress((d/'source.z').read_bytes()).decode()
    for k,v in enumerate(view['entries']):
        if not incomplete(v):continue
        f=OLD/('worker-%d.json'%(1046+k))
        if save and not f.exists():
            from retrieve import call
            cloud.project()
            put(f,call('read',v['runId'],'--lines',2))
        w=read(f)
        assert w['checks'][0]['label']==source and w['number']==1046+k
        assert (v['runId'],v['state'],v['result'])==(w['runId'],w['state'],w['result'])
        if w['number']==1053:
            assert w['how']=='executor lost' and w['state']=='canceled' and w['result']is None
            assert w['log']['total']==0 and not w['log']['lines']
        lost[k]=dict(index=k+1,number=w['number'],runId=w['runId'],how=w['how'],sha256=digest(f))
    assert 7 in lost
    data=dict(scope=view['scope'],reducer=read(d/'manifest.json')['runId'],
              manifest=digest(d/'manifest.json'),index=digest(d/'out/index.json'),
              lost=list(lost.values()))
    if save and not meta.exists():
        put(meta,dict(**data,confirmed_at=now().isoformat()))
    actual=read(meta)
    when=datetime.fromisoformat(actual.pop('confirmed_at'))
    assert when.tzinfo and actual==data and when>datetime.fromisoformat(read(d/'job.json')['utc'])
    return lost,when

def partition(cfg,failed):
    """Balance intact points, keeping the pulse module available to residue."""
    assert not cfg['ex'] and verify(cfg)==cfg['check']
    bundles=[]
    for k in sorted(failed):
        shard=cfg['shards'][k]
        pulses=[v for v in shard if v[0]=='pulse']
        for v in shard:
            if v[0]=='residue':
                bundles.append([pulses.pop(0),v])
            elif v[0]!='pulse':
                bundles.append([v])
        bundles.extend([v]for v in pulses)
    def weight(bundle):
        return sum((3 if t=='residue' else 1)*sum(r[-2]for r in get(t,i))for t,i,_,_ in bundle)
    n=min(8,len(bundles),4*len(failed))
    assert n>=4
    shards=[[]for _ in range(n)]
    for b in sorted(bundles,key=weight,reverse=True):
        min(shards,key=weight).extend(b)
    original=[p for k in failed for p in cfg['shards'][k]]
    actual=list(chain.from_iterable(shards))
    assert all(shards) and sorted(actual)==sorted(original)
    assert len(actual)==len({(t,i)for t,i,_,_ in actual})
    jobs=[]
    for part in shards:
        ready=False
        for t,i,j,tape in part:
            if t=='pulse':ready=True
            if t=='residue':assert ready
            assert point(t,cfg['profiles'],tape)==get(t,i)
            assert cfg['engines'][j]==digest(D/engine(t)/'bundle.sh')
            jobs.extend(get(t,i))
    assert len({job[-1]for job in jobs})==len(jobs)
    plan=dict(indices=[k+1 for k in sorted(failed)],seeds=len(jobs),shots=sum(r[-2]for r in jobs),
              points=[[[t,i]for t,i,j,tape in p]for p in shards])
    out=dict(cfg,shards=shards)
    out['check']=verify(out)
    return plan,out

def materialize(failed,save=False):
    from coarse_audit import audit_plan
    cfg=audit_plan(ORIGINAL)
    plan,out=partition(cfg,failed)
    src=(OLD/'final_worker.py').read_text()
    check="assert int(os.environ['XIPER_SHARD_TOTAL'])=="
    assert src.count(check+'8')==1
    runner=src.replace(check+'8',check+str(len(out['shards'])))
    worker=NEW/'retry_worker.py'
    compile(runner,str(worker),'exec')
    if save:
        put(NEW/'plan.json',plan)
        (NEW/'work.json').write_bytes(compact(out))
        worker.write_text(runner)
    assert read(NEW/'plan.json')==plan and read(NEW/'work.json')==out and worker.read_text()==runner
    files=[str(p.relative_to(ROOT))for p in (worker,NEW/'work.json',ROOT/'src/v2/strong_cloud.py',OLD/'orders.json')]
    cmd='python3 -u /tmp/retry_worker.py'
    old=read(D/ORIGINAL/'job.json')['cmd']
    extra=old[old.index('--in'):old.index('--shards')]
    assert extra[::2]==['--in']*4
    assert len(cloud.payload([ROOT/f for f in files],cmd))<8192
    print(TAG,plan,flush=True)
    return out,files,cmd,extra

def submit():
    if not __debug__:raise RuntimeError('assertions required')
    cloud.project()
    if (D/TAG/'job.json').exists():raise RuntimeError('launch already recorded')
    lost,when=terminal()
    if now()<when+DELAY:raise RuntimeError('wait through '+(when+DELAY).isoformat())
    cfg,files,cmd,extra=materialize(lost,True)
    cloud.start(TAG,files,cmd,len(cfg['shards']),8,360,reduce=cloud.zipped(['events.jsonl']),
                memory=6,threads=4,extra=extra)

def audit():
    lost,when=terminal()
    cfg,files,cmd,extra=materialize(lost)
    d=D/TAG
    j=read(d/'job.json')
    shape(d,j,j['cmd'])
    launch=datetime.fromisoformat(j['utc'])
    assert launch>=when+DELAY
    assert j['command']==cmd and j['files']=={f:digest(ROOT/f)for f in files}
    assert zlib.decompress((d/'source.z').read_bytes())==cloud.payload([ROOT/f for f in files],cmd).encode()
    n=len(cfg['shards'])
    assert j['cmd'][7:]==['--threads','4','--memory','6','--minutes','360',*extra,
                          '--shards',str(n),'--width','8','--reduce',cloud.zipped(['events.jsonl'])+' # v2-'+TAG]
    v=index(TAG,n)
    assert v['scope']!='scope-82'
    print('verified recovery delay',launch-when,'scope',v['scope'],flush=True)
    return lost,cfg,d,v

if __name__=='__main__':
    if sys.argv[1:]==['record']:
        lost,t=terminal(True)
        print(lost,'confirmed',t.isoformat(),'earliest launch',(t+DELAY).isoformat())
        print(partition(read(OLD/'work.json'),lost)[0])
    elif sys.argv[1:]==['submit']:submit()
    elif sys.argv[1:]==['audit']:audit()
    else:raise SystemExit('expected record, submit, or audit')
