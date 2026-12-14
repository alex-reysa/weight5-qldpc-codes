"""Re-run only lost Xiper points. Keep all original successful output unchanged.
Each replacement inherits the exact point string and packed source.
"""
import json,sys,hashlib,zlib,base64
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import cloud
from cloud import project
from retrieve import call
from codes import OUT,ROOT,put,read,digest
D=ROOT/'results/xiper_downloads'
R=OUT/'recovery'
def pointfile(cmd):
    f=Path(cmd[cmd.index('--points')+1])
    if f.is_absolute():return ROOT/f.relative_to(next(a for a in f.parents if a.name=='qldpc-frontier'))
    return ROOT/f
def incomplete(v):
    return v['state']=='canceled' or (v['state']=='completed' and v.get('result')=='inconclusive')
def lost(job):
    j,i=job
    v=call('read',i,'--lines',1)
    assert incomplete(v),(i,v['state'])
    if v['state']=='completed':
        assert 'outputs did not come home' in v['said'] and v['exit']['code']==0
    return dict(index=j,**{k:v.get(k)for k in ('runId','number','state','result','how','said')})
def dispatch(tag,retry,miss,mem,minutes):
    project()
    if (D/retry/'scope.txt').exists():raise ValueError('launched')
    src=D/tag;cfg=read(src/'job.json');cmd=cfg['cmd']
    assert cfg['project']==cloud.PROJECT and cmd[2:4]==['--ref','main']
    pts=pointfile(cmd).read_text().splitlines()
    assert len(set(pts))==len(pts) and len(miss)==len(set(j for j,i in miss))
    files=list(cfg['files'])
    assert all(digest(p)==h for p,h in cfg['files'].items())
    assert zlib.decompress((src/'source.z').read_bytes())==cloud.payload(files,cfg['command']).encode()
    with ThreadPoolExecutor(3)as ex:broken=list(ex.map(lost,miss))
    rd=R/tag;rd.mkdir(exist_ok=True,parents=True);pt=rd/(retry+'.points')
    pt.write_text(''.join(pts[j]+'\n'for j,i in miss))
    put(rd/(retry+'.json'),dict(original=tag,retry=retry,lost=broken))
    extra=['--in',cmd[cmd.index('--in')+1]]if '--in'in cmd else []
    r=cmd[cmd.index('--reduce')+1].removesuffix(' # v2-'+tag)
    cloud.start(retry,files,cfg['command'],pt,16,minutes,reduce=r,threads=int(cmd[cmd.index('--threads')+1]),memory=mem,extra=extra)
    assert (D/retry/'source.z').read_bytes()==(src/'source.z').read_bytes()
def metadata(tag):
    return [read(f)for f in sorted((R/tag).glob('*.json'))if (D/f.stem/'scope.txt').exists()]
def failures():
    return {t['runId']for rd in R.glob('*') for e in metadata(rd.name)for t in e['lost']}
def no_reduction(tag):
    """A wholly canceled scope can have no reducer at all. Return an
    explicit view of its recorded failures, never a fabricated manifest."""
    x=D/tag
    if (x/'out/index.json').exists():return
    if (R/tag/'unissued.trace').exists():
        import unissued
        return unissued.verify(tag)
    records=metadata(tag)
    if not records:return
    pts=pointfile(read(x/'job.json')['cmd']).read_text().splitlines()
    a=sorted((v for r in records for v in r['lost']),key=lambda v:v['index'])
    if len(a)!=len(pts):return
    assert [v['index']for v in a]==list(range(len(pts)))
    assert len({v['runId']for v in a})==len(pts)
    assert all(v['state']=='canceled' and v['result']is None for v in a)
    meta=read(R/tag/'cancellations.trace')
    assert meta['scope']==(x/'scope.txt').read_text().strip()
    assert meta['source']==digest(x/'source.z') and meta['points']==list(zip_fingerprints(pts,a))
    return dict(scope=meta['scope'],entries=[dict(v,point=p,outputs='none')for p,v in zip(pts,a,strict=True)])
def zip_fingerprints(pts,a):
    for p,v in zip(pts,a,strict=True):yield [v['number'],v['runId'],hashlib.sha256(p.encode()).hexdigest()]
def document(tag):
    project()
    x=D/tag
    pts=pointfile(read(x/'job.json')['cmd']).read_text().splitlines()
    s=zlib.decompress((x/'source.z').read_bytes()).decode()
    a=sorted((v for r in metadata(tag)for v in r['lost']),key=lambda v:v['index'])
    assert [v['index']for v in a]==list(range(len(pts)))
    for r in a:
        u=call('read',r['number'],'--lines',1)
        assert u['state']==r['state']=='canceled'and u['runId']==r['runId']
        assert u['checks'][0]['label']==s and len(u['log']['lines'])==0
    put(R/tag/'cancellations.trace',dict(scope=(x/'scope.txt').read_text().strip(),
        points=list(zip_fingerprints(pts,a)),source=digest(x/'source.z')))
    print('confirmed canceled before execution',tag,len(a),flush=True)
def collect(tag,files,save=False):
    """Return an audit view. The reducer's original index is never rewritten."""
    from stats import checkfiles
    import point_view
    if (R/tag/'unissued.trace').exists():
        import unissued
        return unissued.collect(tag,files,save)
    x=D/tag;missing=no_reduction(tag);direct=point_view.direct(tag)
    parts=[] if missing else [x/('points-audit' if direct else 'out')]
    a=missing or (point_view.view(tag)[0]if direct else read(parts[0]/'index.json'))
    records=metadata(tag)
    if not records:return parts[0],a
    if not (missing or direct):checkfiles(tag)
    src=read(x/'job.json')
    pts=pointfile(src['cmd']).read_text().splitlines()
    data=a['entries']
    assert len(data)==len(pts)and [z['point']for z in data]==pts
    byid={v['runId']:i for i,v in enumerate(data)}
    for rec in records:
        more=D/rec['retry']
        if not no_reduction(rec['retry']):checkfiles(rec['retry'])
        if 'coarse' in rec:
            import coarse_audit
            orig=rec['coarse']
            assert src['command']==read(D/orig/'job.json')['command']
            assert (D/orig/'source.z').read_bytes()==(x/'source.z').read_bytes()
            assert src['cmd'][src['cmd'].index('--in')+1]==read(OUT/'mc'/orig/'source.json')['id']
            part,b=coarse_audit.take(rec['retry'],orig)
            assert [u['index']for u in b['entries']]==rec['points']
        else:
            c=read(more/'job.json');assert src['files']==c['files'] and src['command']==c['command']
            assert (more/'source.z').read_bytes()==(x/'source.z').read_bytes()
            if '--in'in src['cmd']:assert src['cmd'][src['cmd'].index('--in')+1]==c['cmd'][c['cmd'].index('--in')+1]
            # An initial replacement can itself be canceled before checkout.
            # Recurse on its original point strings, preserving both attempts.
            part,b=collect(rec['retry'],files,save)
        assert len(b['entries'])==len(rec['lost'])
        for lost,y in zip(rec['lost'],b['entries'],strict=True):
            i=byid[lost['runId']];z=data[i]
            assert lost['state']==z['state'] and incomplete(z) and z['outputs']=='none'
            assert lost['result']==z['result']
            assert y['point']==pts[i] and i==lost['index']
            data[i]=y
            if 'runId'in y:byid[y['runId']]=i
        parts.append(part)
    assert all(v['state']=='completed' and v['result']=='passed' for v in data)
    assert len({(v['runId'],)if 'runId'in v else (v['shard_id'],v['index'])for v in data})==len(data)
    dest=R/tag/'merged'
    if save:dest.mkdir(exist_ok=True)
    for f in files:
        text=b''.join((path/f).read_bytes()for path in parts)
        if save:(dest/f).write_bytes(text)
        assert text==(dest/f).read_bytes()
    return dest,a
if __name__=='__main__':
    if sys.argv[1]=='document':
        for tag in sys.argv[2:]:document(tag)
    elif sys.argv[1]=='launch':
        tag,retry,mem,minutes=sys.argv[2:6]
        dispatch(tag,retry,[tuple(map(int,z.split(',')))for z in sys.argv[6:]],int(mem),int(minutes))
    else:collect(sys.argv[1],sys.argv[2:],True)
