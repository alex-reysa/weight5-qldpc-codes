"""Offline validation of the independently seeded residue-dependent orders."""
from stats import *
import strong_mc as study
from ledger import relative
from cs_launch import CSREF
import expanded,hybrid_mc,marks_mc,pulse_mc
def costs():
    for n,s in sum(study.EXTRA.values(),[]):
        doc=load_doc(n);d=doc['d'];K=6 if d==21 else 12
        info=[record(n,s,b,m)for b,m in itertools.product('XZ',MODELS)]
        key={(r['qubits'],r['ticks'],r['rounds'],dc,k)for r,h,dc,k in info}
        assert len(key)==1
        q,t,T,dc,k=key.pop()
        assert T==d and q==2*doc['n'] and k==6
        copies=K//k
        yield dict(target=n,K=K,code=n,schedule=s,rounds=d,d_Xmem=dc,d_Zmem=dc,d_circ=dc,matched_dc=int(dc==d),
             copies=copies,k=k,physical=q,ticks=t,hardware=copies*q,qubit_ticks=copies*q*t)
def audit(save=False,regen=True):
    seen=set()
    for t in PILOT+TAGS+[CSREF,'cs_hi']+expanded.BATCHES+[hybrid_mc.TAG,marks_mc.TAG,pulse_mc.TAG]:
        for q in read(MC/t/'jobs.json'):
            assert q[-1] not in seen
            seen.add(q[-1])
    samples={};cells=defaultdict(list)
    for tag in study.EXTRA:
        d=XDIR/tag
        run=read(d/'job.json')
        rid,cmd,files=study.payload(tag)
        assert cmd==run['command'] and rid==run['cmd'][run['cmd'].index('--in')+1]
        assert {relative(f) for f in run['files']}=={ROOT/f for f in files}
        study.test(tag)
        check_tag(tag,seen,samples,cells,design_fn=study.rows,bundle=study.ENGINE)
    raw=summary(cells)
    assert len(raw)==28*sum(map(len,study.EXTRA.values()))
    for v in raw:assert v['shots']==study.count(v['code'],v['schedule'],v['rounds'],v['basis'],v['model'],v['p'])
    out=[];charges=list(costs())
    csvout(MC/'residue.csv',raw,save)
    csvout(MC/'residue_hardware.csv',charges,save)
    for row in charges:
        for v in raw:
            if (v['code'],v['schedule'])!=(row['code'],row['schedule']):continue
            h,n=v['failures'],v['shots']
            r=rates(h,n,row['rounds'],row['copies'])
            out.append(dict(row,basis=v['basis'],model=v['model'],p=v['p'],block_shots=n,block_failures=h,
                P_block=r['P_block'],P_any=1-(1-r['P_block'])**row['copies'],
                p_L=r['p_L'],low=r['low'],high=r['high'],wilson_low=r['wilson_L_low'],wilson_high=r['wilson_L_high']))
    assert len(raw)==len(out)
    csvout(MC/'residue_matched.csv',out,save)
    if regen:
        batches=defaultdict(list)
        for (name,kind,b,m,p,d),h in samples.items():batches[name,kind,b].append((m,p,d,h))
        with ProcessPoolExecutor(4)as pool:assert sum(pool.map(ctemplate,batches.items()))==len(samples)==len(raw)
    print('PASS supplementary residue schedules',len(raw),sum(v['shots']for v in raw),sum(v['failures']==0 for v in raw),'zero cells',flush=True)
    return raw
if __name__=='__main__':
    if 'hardware'in sys.argv:csvout(MC/'residue_hardware.csv',list(costs()),'save'in sys.argv)
    else:audit('save'in sys.argv,'quick'not in sys.argv)
