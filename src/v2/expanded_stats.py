"""Audit all additional decoder runs and construct like-for-like memory panels."""
from stats import *
import expanded as e
import hybrid_mc as hc
from cs_launch import CSREF
from statistics import median

# The common number of logical observables is the least common multiple.
# Extra even factors are never used to silently equalize physical cost.
PANELS=[
    ('qc_240_8_12','ibm_144_12_12',24),
    ('qc_260_8_13',None,8),
    ('qc_280_8_14','prior300',8),
    (HEAD[0],'prior180',8),
    (HEAD[1],'prior192',8),
    ('qc_340_8_17',None,8),
    (HEAD[2],'prior240',8),
    (EXTRA[0],'prior264',8),
    (HEAD[3],'prior288',12),
    (hc.NEXT,None,6),
    (e.PEAK,'prior420',12),
]
def source_check(tag=e.ENGINE):
    assert tag in (e.ENGINE,hc.ENGINE)
    checkfiles(tag)
    folder=XDIR/tag
    src=read(folder/'manifest-input.json')
    assert digest(folder/'bundle.sh')==src['digest']==digest(folder/'out/bundle.sh')
    msg=re.search(r'b64decode\("([A-Za-z0-9+/=]+)"',(folder/'bundle.sh').read_text())[1]
    files=json.loads(zlib.decompress(base64.b64decode(msg)))
    if tag==e.ENGINE:
        assert json.loads(files['examples.json'])==examples(e.NAMES)
        assert e.source()==files['pipe_worker.py']
    else:
        assert json.loads(files['examples.json'])==hc.config()
        assert hc.source()==files['selective_worker.py']
    assert set(files)=={Path(f).name for f in src['files']}
    for f,h in src['files'].items():
        assert digest(recorded_path(f))==hashlib.sha256(files[Path(f).name].encode('latin1')).hexdigest()==h
def hardware():
    for target,prior,K in PANELS:
        d=load_doc(target)['d']
        for name in [target]+([prior] if prior else [])+[f'rot{d}']:
            if name.startswith('rot'):kinds=['rot']
            elif name==hc.NEXT:kinds=list(PERIOD)
            elif name==target:kinds=['bare','flag','shared']
            else:kinds=['bare','flag']
            if name in (e.BASE+e.P5+[e.PEAK]):kinds.extend(PERIOD)
            if name in (hc.PEAK,hc.NEXT):kinds.append('selective10')
            for kind in kinds:
                # Pipeline controls are included only where the corresponding
                # case is also actually in the grid.
                assert (name,kind) in allgrid()+e.variants()+hc.variants()
                info=[record(name,kind,b,m) for b,m in itertools.product('XZ',MODELS)]
                values={(meta['qubits'],meta['ticks'],meta['rounds'],k) for meta,h,dc,k in info}
                assert len(values)==1
                q,t,D,k=values.pop()
                assert D==d and K%k==0
                assert info[0][2]==info[1][2] and info[2][2]==info[3][2]
                dc=min(item[2] for item in info)
                rep=K//k
                yield dict(target=target,K=K,code=name,schedule=kind,rounds=d,d_Xmem=info[0][2],d_Zmem=info[2][2],
                           d_circ=dc,matched_dc=int(dc==d),copies=rep,k=k,physical=q,ticks=t,
                           hardware=rep*q,qubit_ticks=rep*q*t)
def all_panels(rows,save):
    index={tuple(r[k] for k in KEY[:5]):r for r in rows}
    assert len(index)==len(rows)
    costs=list(hardware())
    csvout(MC/'hardware.csv',costs,save)
    result=[]
    for row in costs:
        for b,m,p in itertools.product('XZ',MODELS,PGRID):
            c=row['code'],row['schedule'],b,m,p
            v=index[c]
            assert v['rounds']==row['rounds'] and row['d_'+b+'mem']==v['d_circ']
            d=row['rounds'];rep=row['copies']
            # Report raw failures of a single block, and the estimated
            # per-round probability for at least one failure among copies.
            r=dict(row,basis=b,model=m,p=p,block_shots=v['shots'],block_failures=v['failures'])
            val=rates(v['failures'],v['shots'],d,rep)
            r.update(P_block=val['P_block'],P_any=1-(1-val['P_block'])**rep,
                     p_L=val['p_L'],low=val['low'],high=val['high'],
                     wilson_low=val['wilson_L_low'],wilson_high=val['wilson_L_high'])
            result.append(r)
    assert len(result)==len(index)
    csvout(MC/'all_matched.csv',result,save)
    return result
def verify_expanded(main,save=False,regen=True):
    source_check()
    seen=set()
    for t in PILOT+TAGS+[CSREF,'cs_hi']:
        for v in read(MC/t/'jobs.json'):
            assert v[-1] not in seen
            seen.add(v[-1])
    corpus={};bycell=defaultdict(list)
    for tag in e.BATCHES:
        check_tag(tag,seen,corpus,bycell,design_fn=e.rows,bundle=e.ENGINE)
    rows=summary(bycell)
    assert len(rows)==len(e.variants())*28==2016
    for v in rows:assert e.count(v['code'],v['schedule'],v['rounds'],v['basis'],v['model'],v['p'])==v['shots']
    csvout(MC/'expanded.csv',rows,save)

    print('expanded',len(rows),sum(v['shots']for v in rows),sum(v['failures']==0 for v in rows),'zero cells',len(seen),'independent seeds incl pilots',flush=True)
    if regen:
        batches=defaultdict(list)
        for (name,kind,b,m,p,d),h in corpus.items():batches[name,kind,b].append((m,p,d,h))
        with ProcessPoolExecutor(4) as pool:assert sum(pool.map(ctemplate,batches.items()))==len(corpus)==2016
    return rows
def verify_selective(main,rows,save=False,regen=True):
    source_check(hc.ENGINE)
    seen=set()
    for t in PILOT+TAGS+[CSREF,'cs_hi']+e.BATCHES:
        for v in read(MC/t/'jobs.json'):
            assert v[-1] not in seen
            seen.add(v[-1])
    corpus={};bycell=defaultdict(list)
    check_tag(hc.TAG,seen,corpus,bycell,design_fn=hc.rows,bundle=hc.ENGINE)
    opt=summary(bycell)
    assert len(opt)==len(hc.variants())*28==196
    assert sum(v['shots']for v in opt)==5472256
    for v in opt:assert hc.count(v['code'],v['schedule'],v['rounds'],v['basis'],v['model'],v['p'])==v['shots']
    csvout(MC/'selective.csv',opt,save)
    all_panels(main+rows+opt,save)
    if regen:
        batches=defaultdict(list)
        for (name,kind,b,m,p,d),h in corpus.items():batches[name,kind,b].append((m,p,d,h))
        with ProcessPoolExecutor(4) as pool:assert sum(pool.map(ctemplate,batches.items()))==len(corpus)==196
    print('selective',len(opt),sum(v['shots']for v in opt),sum(v['failures']==0 for v in opt),'zero cells',len(seen),'independent seeds incl pilots',flush=True)
    return opt
if __name__=='__main__':
    save='save'in sys.argv;regen='quick' not in sys.argv
    if 'hardware' in sys.argv:csvout(MC/'hardware.csv',list(hardware()),save)
    else:
        main=verify(save,True,regen)[1]
        rows=verify_expanded(main,save,regen)
        verify_selective(main,rows,save,regen)
