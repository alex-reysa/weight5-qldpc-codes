"""A second comparison at distance 16. Reuse controls without inflating N."""
from expanded_stats import *
import marks_mc as a,pulse_mc as pm
COMPARISON=[a.NAME,HEAD[1],'prior192','rot16']
def sources(experiment):
    checkfiles(experiment.ENGINE)
    d=XDIR/experiment.ENGINE
    gl=read(d/'manifest-input.json')
    assert digest(d/'bundle.sh')==gl['digest']==digest(d/'out/bundle.sh')
    m=re.search(r'b64decode\("([A-Za-z0-9+/=]+)"',(d/'bundle.sh').read_text())[1]
    files=json.loads(zlib.decompress(base64.b64decode(m)))
    if experiment==a:
        assert json.loads(files['examples.json'])==examples([a.NAME])
        assert e.source()==files['pipe_worker.py']
    else:
        assert json.loads(files['examples.json'])==pm.config()
        assert pm.source()==files['pulse_worker.py']
    assert set(files)=={Path(t).name for t in gl['files']}
    for f,h in gl['files'].items():
        assert digest(recorded_path(f))==hashlib.sha256(files[Path(f).name].encode('latin1')).hexdigest()==h

def costs():
    K=24
    for name in COMPARISON:
        variants={a.NAME:a.MODES+pm.MODES,HEAD[1]:a.MODES,'prior192':[s for s in a.MODES if s!='shared'],'rot16':['rot']}[name]
        for kind in variants:
            info=[record(name,kind,b,m)for b,m in itertools.product('XZ',MODELS)]
            values={(meta['qubits'],meta['ticks'],meta['rounds'],k)for meta,h,dc,k in info}
            assert len(values)==1
            q,t,d,k=values.pop()
            assert K%k==0 and d==16
            dc=min(r[2] for r in info)
            assert all(r[2]==dc for r in info)
            copies=K//k
            yield dict(target=a.NAME,K=K,code=name,schedule=kind,rounds=d,d_Xmem=info[0][2],d_Zmem=info[2][2],
                    d_circ=dc,matched_dc=int(d==dc),copies=copies,k=k,physical=q,ticks=t,hardware=copies*q,qubit_ticks=copies*q*t)

def panel(rows,save):
    book={tuple(r[k] for k in KEY[:5]):r for r in rows if r['code'] in COMPARISON}
    out=[];charges=list(costs())
    csvout(MC/'marks_hardware.csv',charges,save)
    for q in charges:
        for b,m,p in itertools.product('XZ',MODELS,PGRID):
            r=book.pop((q['code'],q['schedule'],b,m,p))
            assert r['rounds']==16 and r['d_circ']==q['d_circ']
            h,n=r['failures'],r['shots']
            u=rates(h,n,16,q['copies'])
            out.append(dict(q,basis=b,model=m,p=p,block_shots=n,block_failures=h,
                P_block=u['P_block'],P_any=1-(1-u['P_block'])**q['copies'],
                p_L=u['p_L'],low=u['low'],high=u['high'],wilson_low=u['wilson_L_low'],wilson_high=u['wilson_L_high']))
    assert not book and len(out)==644
    csvout(MC/'marks_matched.csv',out,save)
    return out

def verify(rows,save=False,regen=True):
    for study in (a,pm):sources(study)
    seen=set()
    for tag in PILOT+TAGS+[CSREF,'cs_hi']+e.BATCHES+[hc.TAG]:
        for v in read(MC/tag/'jobs.json'):
            assert v[-1]not in seen
            seen.add(v[-1])
    samples={};cells=defaultdict(list)
    for study in (a,pm):check_tag(study.TAG,seen,samples,cells,design_fn=study.rows,bundle=study.ENGINE)
    data=summary(cells)
    assert len(data)==252 and sum(v['shots']for v in data)==19857408
    for v in data:
        study=pm if v['schedule']in pm.MODES else a
        assert study.count(v['code'],v['schedule'],v['rounds'],v['basis'],v['model'],v['p'])==v['shots']
    csvout(MC/'marks.csv',data,save)
    if regen:
        batches=defaultdict(list)
        for (name,kind,b,m,p,d),h in samples.items():batches[name,kind,b].append((m,p,d,h))
        with ProcessPoolExecutor(4) as pool:assert sum(pool.map(ctemplate,batches.items()))==len(samples)==252
    if rows:panel(rows+data,save)
    print('marks',len(data),sum(v['shots']for v in data),sum(v['failures']==0 for v in data),'zero cells',len(seen),'independent seeds incl pilots',flush=True)
    return data
if __name__=='__main__':
    save='save'in sys.argv
    if 'hardware'in sys.argv:csvout(MC/'marks_hardware.csv',list(costs()),save)
    else:
        pool=[]
        for t in ('main','expanded'):
            f=MC/(t+'.csv')
            if not f.exists():break
            for row in csv.DictReader(open(f)):
                row['p']=float(row['p'])
                for s in ('rounds','shots','failures','d_circ'):row[s]=int(row[s])
                pool.append(row)
        else:verify(pool,save,'quick'not in sys.argv)
        if not all((MC/(t+'.csv')).exists()for t in ('main','expanded')):verify([],save,'quick'not in sys.argv)
