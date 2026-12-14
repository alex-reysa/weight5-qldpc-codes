"""Verify the paired decoder comparison from the saved shots, not pooled estimates."""
from stats import *
from cs_launch import CSREF,SOURCE,design as paired_jobs,source as compiled_source
from scipy.stats import binomtest
from collections import Counter

def source_check():
    checkfiles(SOURCE)
    folder=XDIR/SOURCE
    src=read(folder/'manifest-input.json')
    assert digest(folder/'bundle.sh')==src['digest']==digest(folder/'out/bundle.sh')
    msg=re.search(r'b64decode\("([A-Za-z0-9+/=]+)"',(folder/'bundle.sh').read_text())[1]
    files=json.loads(zlib.decompress(base64.b64decode(msg)))
    assert json.loads(files['examples.json'])==examples(HEAD+PRIOR+EXTRA[:1])
    assert compiled_source()==files['cs.c']
    assert set(files)=={Path(f).name for f in src['files']}
    for f,h in src['files'].items():
        assert digest(recorded_path(f))==hashlib.sha256(files[Path(f).name].encode('latin1')).hexdigest()==h

def inspect(tag,seen):
    d=MC/tag;raw=XDIR/tag/'out';checkfiles(tag)
    jobs=read(d/'jobs.json');assert jobs==paired_jobs(tag)
    assert read(d/'source.json')=={'bundle':SOURCE,'id':read(XDIR/SOURCE/'manifest.json')['runId']}
    import resume_points
    raw,trace=resume_points.collect(tag,['outcomes.jsonl','env.jsonl'])
    points=(d/'points').read_text().splitlines()
    assert trace['scope']==(XDIR/tag/'scope.txt').read_text().strip()
    all_jobs=[]
    for i,r in enumerate(trace['entries']):
        assert r['result']=='passed' and r['point']==points[i]
        j,bag=json.loads(zlib.decompress(base64.b64decode(r['point'])))
        assert j==i;all_jobs+=bag
    assert sorted(jobs)==sorted(all_jobs) and len(points)==len(trace['entries'])
    env=list(map(json.loads,open(raw/'env.jsonl')))
    assert sorted(r['point']for r in env)==list(range(len(points)))
    for r in env:
        assert r==dict(stim='1.16.0',ldpc='2.4.1',numpy='2.5.5',scipy='1.18.1',arch='x86_64',python='3.13.5',
                       point=r['point'],source=digest(MC/SOURCE/'cs.c'))
    results=[];done=[];validation=defaultdict(Counter);discord=Counter()
    for row in map(json.loads,open(raw/'outcomes.jsonl')):
        key=tuple(row[k]for k in KEY);name,kind,b,m,p,d0=key
        N=row['shots'];seed0=row['seed']
        assert row['batch']==128 and seed0 not in seen and 0<=row['osd']<=N
        done.append([*key,N,seed0]);seen.add(seed0)
        if kind=='rot':c=surface(d0,b,p,m,d0)
        else:c=build(*compile_schedule(name,kind)[1:],b,d0,p,m,kind)[0]
        assert hashlib.sha256(str(c).encode()).hexdigest()==row['stim_sha256']
        assert structure(c.detector_error_model())==row['structure']
        if d0>7:
            meta=record(name,kind,b,m)[0]
            assert row['structure']==meta['structure'] and not row['ref']
        else:
            assert tag==CSREF and N==64
            assert set(row['ref'])=={'0','2','3','4'}
            for k,(same,label,price,post) in row['ref'].items():
                assert 0<=same<=min(label,price)<=N and max(label,price,post)<=N
                validation[k].update(shots=N,same=same,logical=label,cost=price,post=post)
        assert row['orders']==[0,2,3,4] and len(row['failure_le'])==len(row['failures'])==4
        for j,order in enumerate(row['orders']):
            y=base64.b64decode(row['failure_le'][j],validate=True);assert 8*len(y)==N
            v=int.from_bytes(y,'little');h=v.bit_count();assert h==row['failures'][j]
            if not j:baseline=v
            if j==1:second=v
            if j==2:
                third=v
                discord['2-3']+=(second^third).bit_count()
            if j==3:
                discord['2-4']+=(second^v).bit_count()
                discord['3-4']+=(third^v).bit_count()
            gained=(baseline&~v).bit_count();lost=(v&~baseline).bit_count()
            assert h-row['failures'][0]==lost-gained and lost+gained<=row['osd']
            out=dict(zip(KEY,key))
            delta=(lost-gained)/N
            pval=binomtest(gained,gained+lost).pvalue if gained+lost else 1.
            out.update(order=order,seed=seed0,shots=N,failures=h,osd=row['osd'],rescued=gained,spoiled=lost,
                       delta_block=delta,paired_p=float(pval),**rates(h,N,d0))
            results.append(out)
    assert sorted(done)==sorted(jobs)
    if tag=='cs_hi':
        assert dict(discord)=={'2-3':6,'2-4':21,'3-4':15}
        print('paired order discordance',dict(discord),flush=True)
    print(tag,dict(validation) if validation else len(done),flush=True)
    return sorted(results,key=lambda a:(tuple(a[k]for k in KEY),a['order'])),dict(validation)
def verify_cs(save=False,pilot=False):
    source_check();seen=set()
    rows,v=inspect(CSREF,seen);file=MC/'cs_calibration.json'
    assert set(v)=={'0','2','3','4'}
    assert all(s==dict(shots=384,same=384,logical=384,cost=384,post=175) for s in v.values())
    timings=[r for r in rows if r['order']==0 and r['rounds']>7]
    assert {r['code'] for r in timings}=={'qc_300_8_15','qc_400_8_19','ibm_144_12_12','rot18'}
    assert len(timings)==4 and all(r['shots']==128 for r in timings)
    if save:put(file,v)
    else:assert read(file)==v
    csvout(MC/'cs_calibration.csv',rows,save)
    if pilot:return
    main,v=inspect('cs_hi',seen)
    assert not v and len(main)==512 and all(q['shots']==4096 for q in main)
    csvout(MC/'osd_paired.csv',main,save)
    for i in [0,2,3,4]:
        items=[v for v in main if v['order']==i]
        print('CS',i,' '.join(f'{k}={sum(v[k] for v in items)}'for k in ('shots','osd','failures','rescued','spoiled')),flush=True)
    return seen
if __name__=='__main__':verify_cs('save'in sys.argv,'pilot'in sys.argv)
