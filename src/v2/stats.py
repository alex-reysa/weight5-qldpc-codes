"""Trial accounting. Pool independent predetermined batches within a cell only."""
from fixed_bp import *
from bench import surface
from collections import defaultdict
from scipy.special import betaincinv
from statistics import NormalDist
import io,math,csv
XDIR=ROOT/'results/xiper_downloads'
PILOT=['curves1','curves2']
KEY=('code','schedule','basis','model','p','rounds')
REFINED=('full21','seven21','full22')
def recorded_path(f):
    """Rebase original launch paths for an offline copy of this checkout."""
    q=Path(f)
    if q.is_absolute():
        q=Path(*q.parts[q.parts.index('qldpc-frontier')+1:])
    assert '..'not in q.parts
    return ROOT/q
def clock_path(name,kind):
    directory=CIR/'selective'/name
    if kind in REFINED:return directory/'refine'/kind
    return directory if kind=='selective10' else directory/kind
@lru_cache(None)
def record(name,kind,b,model):
    if kind in REFINED:
        doc=load_doc(name);d=doc['d']
        meta=next(row for row in read(clock_path(name,kind)/'archive.json')if row['rounds']==d and row['model']==model and row['basis']==b)
        return meta,meta['files'][0]['sha256'],meta['bare']['distance'],doc['k']
    if kind in ('selective10','cycle11','free7'):
        doc=load_doc(name);d=doc['d']
        meta=next(row for row in read(clock_path(name,kind)/'archive.json')if row['rounds']==d and row['model']==model and row['basis']==b)
        return meta,meta['files'][0]['sha256'],meta['projection']['d_circ'],doc['k']
    if kind=='rot':
        d=int(name[3:])
        meta=next(row for row in read(CIR/name/'proof.json')[b] if row['rounds']==d and row['noise']==model)
        return meta,meta['files'][0]['sha256'],meta['d_circ'],1
    r=read(CIR/name/f'{kind}_{b}.json');meta=r['memory'][-1]
    return meta,meta['files'][model][0]['sha256'],r['d_circ'],r['k']
def ctemplate(item):
    (name,kind,b),cells=item
    if kind in REFINED:
        from strong_clock import reindex
        from pulse_memory import memory_clock
        clock=read(clock_path(name,kind)/'design.json')
        x,z,idx,H=reindex(name,clock['refine'])
    elif kind in ('selective10','cycle11','free7'):
        if kind=='selective10':from striped import memory_clock
        else:from pulse_memory import memory_clock
        _,x,z,_=compile_schedule(name,'shared')
        clock=read(clock_path(name,kind)/'design.json')
    elif kind!='rot':doc,x,z,s=compile_schedule(name,kind)
    for m,p,d,h in cells:
        if kind=='rot':c=surface(d,b,p,m,d)
        elif kind in ('selective10','cycle11','free7',*REFINED):c=memory_clock(x,z,clock,b,d,p,m)[0]
        else:c=assemble(x,z,s,b,d,p,m,kind)[0]
        assert hashlib.sha256(str(c).encode()).hexdigest()==h,(item[0],m,p)
    return len(cells)
def checkfiles(tag):
    if tag in ('flow3','flow3_retry3'):
        import cached_inputs
        cached_inputs.verify()
    d=XDIR/tag
    import point_view
    if point_view.direct(tag):
        point_view.view(tag)
        return
    h=read(d/'manifest.json')
    assert h['state']=='completed' and h['result']=='passed'
    for item in h['files']:
        p=d/item['path']
        assert digest(p)==item['sha256'].split(':')[-1]
        if p.suffix=='.b64':
            assert gzip.decompress(base64.b64decode(p.read_bytes()))==p.with_suffix('').read_bytes()
def design_rows(tag):
    if tag in PILOT:
        return list(jobs(tag,grid() if tag==PILOT[0] else extra_grid(),lambda n,s,*args:8192 if s=='rot' else 4096))
    return list(campaign(tag))
def check_tag(tag,seen,corpus,bycell,design_fn=design_rows,bundle=None):
    d=MC/tag;raw=XDIR/tag/'out'
    import coarse,coarse_audit
    combined=tag in coarse.full
    if not combined:checkfiles(tag)
    a=read(d/'jobs.json')
    assert a==design_fn(tag)
    src=read(d/'source.json')
    assert src['bundle']==(bundle or ('bp64' if tag=='curves1' else 'bp64b'))
    assert src['id']==read(XDIR/src['bundle']/'manifest.json')['runId']
    import resume_points
    group=coarse_audit.group_for(tag) if combined else tag
    if combined:raw,trace=coarse_audit.take(group,tag)
    else:raw,trace=resume_points.collect(tag,['outcomes.jsonl','env.jsonl'])
    points=(d/'points').read_text().splitlines()
    assert trace['scope']==(XDIR/group/'scope.txt').read_text().strip()
    shard=[]
    for i,row in enumerate(trace['entries']):
        assert row['result']=='passed' and row['point']==points[i],(tag,i)
        t,bag=json.loads(zlib.decompress(base64.b64decode(row['point'])))
        assert i==t;shard+=bag
    assert sorted(shard)==sorted(a) and len(points)==len(trace['entries'])
    env=[json.loads(l) for l in open(raw/'env.jsonl')]
    assert sorted(r['point'] for r in env)==list(range(len(points)))
    for r in env:
        assert r==dict(stim='1.16.0',ldpc='2.4.1',numpy='2.5.5',scipy='1.18.1',arch='x86_64',python='3.13.5',
                       point=r['point'],source=digest(ROOT/'src/v2/packed_bp.c'))
    matched=[]
    for line in open(raw/'outcomes.jsonl'):
        v=json.loads(line);key=tuple(v[k] for k in KEY)
        name,kind,b,m,p,d=key
        n=v['shots'];i=v['seed']
        assert i not in seen and v['batch']==256 and n%256==0
        seen.add(i)
        matched.append([*key,n,i])
        bits=base64.b64decode(v['failure_le'],validate=True)
        assert len(bits)*8==n and int.from_bytes(bits,'little').bit_count()==v['failures']
        assert 0<=v['osd']<=n and n-v['osd']<=v['bp_iter']<=30*(n-v['osd'])
        meta,sha,dc,k=record(name,kind,b,m)
        for field,other in [('rounds','rounds'),('columns','errors'),('ticks','ticks'),('detectors','detectors'),('structure','structure')]:
            assert v[field]==meta[other],(tag,key,field)
        h=v['stim_sha256']
        assert p!=.001 or sha==h
        assert corpus.setdefault(key,h)==h
        bycell[key].append((tag,i,n,v['failures'],v['osd'],v['bp_iter']))
    assert sorted(matched)==sorted(a)
    print('verified',tag,len(a),sum(x[-2] for x in a),flush=True)
def rates(h,n,d,blocks=1):
    v=h/n;z=NormalDist().inv_cdf(.975)
    l=0. if h==0 else float(betaincinv(h,n-h+1,.025))
    u=1. if h==n else float(betaincinv(h+1,n-h,.975))
    off=z*math.sqrt(h*(1-v)+z*z/4);center=h+z*z/2
    # Keep the exact score-test endpoints at both boundaries. An ulp
    # below one at h == n is amplified by taking a d-th root.
    a=0. if h==0 else max(0.,(center-off)/(n+z*z))
    b=1. if h==n else min(1.,(center+off)/(n+z*z))
    def pt(x):return 1. if x>=1 else -math.expm1(blocks*math.log1p(-x)/d)
    return dict(P_block=v,CP_low=l,CP_high=u,Wilson_low=a,Wilson_high=b,
                p_L=pt(v),low=pt(l),high=pt(u),wilson_L_low=pt(a),wilson_L_high=pt(b))
def summary(bycell):
    rows=[]
    for k,rep in sorted(bycell.items()):
        name,kind,b,m,p,d=k;meta,_,dc,qubits=record(name,kind,b,m);r=dict(zip(KEY,k))
        n,h,fb,it=[sum(t[j] for t in rep) for j in range(2,6)]
        r.update(k=qubits,d_circ=dc,physical=meta['qubits'],ticks=meta['ticks'],shots=n,failures=h,osd=fb,bp_iter=it,
                 **rates(h,n,d),seeds=' '.join(str(t[1]) for t in sorted(rep)))
        rows.append(r)
    return rows
def csvout(filename,rows,save):
    out=io.StringIO()
    wr=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator='\n')
    wr.writeheader()
    for r in rows:wr.writerow({k:format(v,'.13g') if isinstance(v,float) else v for k,v in r.items()})
    if save:filename.write_text(out.getvalue())
    else:assert filename.read_text()==out.getvalue(),filename
def compare(rows):
    lookup={tuple(r[k] for k in KEY[:5]):r for r in rows}
    result=[]
    for target,other,K in zip(HEAD+EXTRA[:1],['prior180','prior192','prior240','prior288','prior264'],[8,8,8,12,8]):
        d=load_doc(target)['d']
        for name,kind in panel([target],[other],[d]):
            for b,m,p in itertools.product('XZ',MODELS,PGRID):
                r=lookup[name,kind,b,m,p]
                assert r['rounds']==d and K%r['k']==0
                rep=K//r['k'];vol=r['ticks']*rep*r['physical']
                t=dict(target=target,K=K,code=name,schedule=kind,model=m,p=p,basis=b,rounds=d,d_circ=r['d_circ'],
                       matched_dc=int(r['d_circ']==d),copies=rep,hardware=rep*r['physical'],qubit_ticks=vol)
                for key,value in rates(r['failures'],r['shots'],d,rep).items():
                    if key in ['p_L','low','high']:t[key]=value
                result.append(t)
    assert len(result)==840
    return result
def verify(save=False,full=True,regen=True):
    seen=set();corpus={};allrows=[]
    for bundle in ('bp64','bp64b'):
        checkfiles(bundle)
        dd=XDIR/bundle;source=read(dd/'manifest-input.json')
        assert digest(dd/'out/bundle.sh')==source['digest']==digest(dd/'bundle.sh')
        # The first pilot preceded the addition of the 400 matching selector.
        packed=re.search(r'b64decode\("([A-Za-z0-9+/=]+)"',(dd/'bundle.sh').read_text())[1]
        files=json.loads(zlib.decompress(base64.b64decode(packed)))
        names=HEAD+([a for a in PRIOR if a!='prior264'] if bundle=='bp64' else PRIOR+EXTRA[:1])
        assert json.loads(files['examples.json'])==examples(names)
        for f,h in source['files'].items():
            name=Path(f).name
            content=files[name].encode('latin1')
            assert hashlib.sha256(content).hexdigest()==h
            src=((MC/bundle) if name=='examples.json' else (ROOT/'src/v2'))/name
            body=src.read_bytes()
            if bundle=='bp64':
                if name=='schedules.py':body=body.split(b'\n\ndef choose_cubic_matching(')[0]+b'\n'
                if name=='mc_worker.py':
                    u=body.index(b"        if 'matching' in a:")
                    body=body[:u]+body[body.index(b"    return x,z,s",u):]
            assert body==content,(bundle,name)
    for tags,nam in [(PILOT,'pilot'),(TAGS if full else [],'main')]:
        if not tags:continue
        bycell=defaultdict(list)
        for tag in tags:check_tag(tag,seen,corpus,bycell)
        rows=summary(bycell);assert len(rows)==1008
        if nam=='main':
            for v in rows:assert design(v['code'],v['schedule'],v['rounds'],v['basis'],v['model'],v['p'])==v['shots']
            csvout(MC/'matched.csv',compare(rows),save)
        csvout(MC/(nam+'.csv'),rows,save)
        print(nam,len(rows),sum(v['shots'] for v in rows),sum(v['failures']==0 for v in rows),'zero cells',flush=True)
        allrows.append(rows)
    if regen:
        batches=defaultdict(list)
        for (name,kind,b,m,p,d),h in corpus.items():batches[name,kind,b].append((m,p,d,h))
        with ProcessPoolExecutor(4) as pool:assert sum(pool.map(ctemplate,batches.items()))==1008
    return allrows
if __name__=='__main__':
    verify('save' in sys.argv,'pilot' not in sys.argv,'quick' not in sys.argv)
