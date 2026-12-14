"""Offline evidence audit. Never contacts Xiper or runs a downloaded program."""
from pathlib import Path
import hashlib,zlib,base64,json,re,sys,collections,gzip
from cloud import PROJECT
from codes import ROOT,OUT,read,digest
from stats import checkfiles,csvout,XDIR
def sha(x):return hashlib.sha256(x).hexdigest()
def relative(p):
    p=Path(p)
    if p.is_absolute():
        i=p.parts.index('qldpc-frontier');p=Path(*p.parts[i+1:])
    assert '..' not in p.parts
    return ROOT/p
def shape(d,j,cmd):
    raw=zlib.decompress((d/'source.z').read_bytes())
    assert len(raw)==j['bytes'] and raw.endswith(j['command'].encode())
    key=re.search(rb'b64decode\("([A-Za-z0-9+/=]+)"',raw)
    assert key
    data=json.loads(zlib.decompress(base64.b64decode(key[1],validate=True)))
    # Launch format changed from nested base64 to latin1 to fit Xiper's command limit.
    unpack=(lambda b:base64.b64decode(b,validate=True)) if b'write_bytes(base64.b64decode(v))' in raw else (lambda b:b.encode('latin1'))
    assert {f:sha(unpack(b))for f,b in data.items()}=={Path(p).name:v for p,v in j['files'].items()}
    for p,h in j['files'].items():
        # Retain old, semantically narrower kernels inside source.z. The
        # replay checks the resulting excluded matrices against both solvers.
        if d.name in ('tiles','controls','peak23','top400') and Path(p).name=='exclude_worker.py':continue
        if d.name=='fastpilot' and Path(p).name in ('packed_bp.c','decoder_fast.py'):continue
        assert digest(relative(p))==h,(d.name,p)
    assert j['project']==PROJECT and cmd[:5]==['xiper','run','--ref','main','--detach']
    assert cmd[5:7]==['--key','qldpc-v2-'+d.name]
    assert int(cmd[cmd.index('--threads')+1]) in range(1,5)
    assert '--width' not in cmd or int(cmd[cmd.index('--width')+1])<=16
    return sha(raw)
def details(tag):
    d=XDIR/tag
    j=read(d/'job.json');cmd=j['cmd'];h=shape(d,j,cmd)
    scope=(d/'scope.txt').read_text().strip()
    th=int(cmd[cmd.index('--threads')+1]);mem=int(cmd[cmd.index('--memory')+1])
    def entry(rec,kind,number='',point=''):
        return dict(tag=tag,scope=scope if scope.startswith('scope-')else '',kind=kind,
                    index=rec.get('index',''),number=number,run_id=rec['runId'],state=rec['state'],
                    result=rec.get('result')or '',project=PROJECT,ref=cmd[3],
                    requested_threads=th if kind!='reducer'else '',requested_GiB=mem if kind!='reducer'else '',
                    utc_launch=j['utc'],launch_sha256=h,point_sha256=sha(point.encode())if point else '',
                    manifest_sha256=digest(d/'manifest.json')if kind!='point'and tag not in ('bases','bp_marks','bp_pulse') and (d/'manifest.json').exists() else '')
    if tag in ('bp_marks','bp_pulse'):
        import stage_history
        prev,reducer=stage_history.verify(tag)
        pts=(d/'points').read_text().splitlines()
        return [entry(dict(v,index=i),'point',v['number'],x)for i,(v,x)in enumerate(zip(prev,pts,strict=True),1)]+[entry(reducer,'reducer',reducer['number'])]
    if tag!='bases' and (d/'failure.json').exists():
        rec=read(d/'failure.json')
        assert rec['state']=='canceled' and rec['result']is None and rec['runId']==scope
        assert rec['checks'][0]['label']==zlib.decompress((d/'source.z').read_bytes()).decode()
        return [entry(rec,'single',rec['number'])]
    import point_view
    if point_view.direct(tag):
        view,rec=point_view.view(tag)
        return [entry(v,'point',v['number'],v['point'])for v in view['entries']]+([entry(rec,'reducer',rec['number'])]if rec else [])
    if tag=='bases':
        rec=read(d/'failure.json')
        assert rec['result']=='failed' and scope==rec['runId'] and rec['number']==22
        return [entry(rec,'single',22)]
    import resume_points,restore_reduce
    missing=resume_points.no_reduction(tag)
    if missing:
        return [entry(dict(v,index=i),'point',v['number'],v['point'])for i,v in enumerate(missing['entries'],1)]
    checkfiles(tag)
    m=read(d/'manifest.json')
    assert m['total']==len(m['files']) and sum(v['bytes']for v in m['files'])==m['totalBytes']
    if not scope.startswith('scope-'):
        assert m['runId']==scope
        return [entry(m,'single',m['number'])]
    t=read(d/'out/index.json')
    assert t['scope']==scope and t['kind']=='sweep'
    if '--shards'in cmd:
        points=list(map(str,range(1,int(cmd[cmd.index('--shards')+1])+1)))
    else:
        points=relative(cmd[cmd.index('--points')+1]).read_text().splitlines()
    assert len(points)==len(t['entries'])
    import resume_points
    lost=resume_points.failures()
    if tag=='close2':
        from batch_restore import terminal
        lost.update(u['runId'] for u in terminal()[0].values())
    res=[]
    for i,(r,pt)in enumerate(zip(t['entries'],points),1):
        assert r['index']==i and r['point']==pt and r['ended'],(tag,i)
        if r['runId']in lost or (tag,i)in [('ringB',2),('csp1',3),('four_lower',5),('four_lower',9),('four_patch',1)]:
            assert resume_points.incomplete(r) and r['outputs']=='none'
        else:assert r['state']=='completed' and r['result']=='passed' and r['outputs']=='mounted',(tag,i,r['state'])
        res.append(entry(r,'point','',pt))
    if restore_reduce.retries(tag):
        for u in restore_reduce.verify(tag):
            row=entry(u,'reducer',u['number'])
            row['manifest_sha256']=''
            res.append(row)
    else:res.append(entry(m,'reducer',m['number']))
    return res
def verify(save=False,trial=False):
    allrows=[];pending=[];tags=sorted((f.parent.name for f in XDIR.glob('*/job.json')),key=lambda t:read(XDIR/t/'job.json')['utc'])
    for tag in tags:
        d=XDIR/tag
        if trial and tag!='bases':
            from secure import valid
            # A reducer can pass with failed workers. Until the replacement
            # batch is submitted, list the campaign as pending in trial mode.
            if any(not (XDIR/f.stem/'scope.txt').exists()
                   for f in (OUT/'recovery'/tag).glob('close*.json')):
                pending.append(tag);continue
            if not (d/'scope.txt').exists() or (d/'scope.txt').read_text().strip().startswith('scope-') and not valid(tag) or not (d/'manifest.json').exists():
                pending.append(tag);continue
        try:allrows.extend(details(tag))
        except Exception:
            print('evidence at',d,flush=True);raise
    assert len(set(r['run_id']for r in allrows))==len(allrows)
    print('Xiper',len(tags),'launches',len(allrows),'IDs',collections.Counter((r['state'],r['result'])for r in allrows),'pending',pending,flush=True)
    if trial:return
    csvout(OUT/'xiper_runs.csv',allrows,save)
    import early_ex,early_search,restore_ring
    for t in ['extra6','n396','multi23']:early_ex.validate(t)
    for t in ['irregL','shape','lowdegree','leaf2']:early_search.validate(t)
    import early_decode
    for t in ['fixed_std1','peak_high','peak_low']:early_decode.validate(t)
    import read_endpoints,resume_points
    read_endpoints.check()
    resume_points.collect('endpoints',['trials.jsonl'])
    restore_ring.assemble()
    import four_restore
    four_restore.assemble()
    assert (XDIR/'csp1_3/out/hits.txt').exists()
    assert read(XDIR/'csp1_3/job.json')['command'].startswith('export XIPER_SHARD_INDEX=3 XIPER_SHARD_TOTAL=16;')
    # A second set of per-point manifests was downloaded while the reducer
    # was in the queue. Check their files as well as the union.
    for p in XDIR.glob('*/points-audit/*/manifest.json'):checkfiles(str(p.parent.relative_to(XDIR)))
    return allrows
if __name__=='__main__':verify('save'in sys.argv,'trial'in sys.argv)
