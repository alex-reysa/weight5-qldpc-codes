"""Validate the finite endpoint screen.

Only the fixed list of scalar shifts in endpoint_launch.parts() is tested.
A contradiction is checked by reconstructing a perfect matching model,
including the two quartet projections, and adding cost cuts re-derived
from explicit undeformed logical words. No SAT timeout counts as UNSAT.
"""
from endpoint_learn import D,solve,make,labels,translate,support,mapper,run,signs,update
from codes import OUT,ROOT,read,put
from collections import defaultdict,Counter
from concurrent.futures import ProcessPoolExecutor
from pysat.card import CardEnc,EncType
from pysat.solvers import Solver
from itertools import combinations
from pathlib import Path
from functools import lru_cache
import numpy as np
import json,sys,time
cloud=ROOT/'results/xiper_downloads'
def lines(f):return [json.loads(t)for t in f.open()]
def pending():
    return sorted((i,v,g,100,275000)for i,v,L,g,a,c,dt,m in lines(cloud/'endpoints_retry/out/trials.jsonl')if a is not False)
@lru_cache(None)
def source():return lines(OUT/'search/ceiling.jsonl')
def substrate(i,v):
    if isinstance(i,str):return signs(i,v)
    a=source()[i]
    L=a['L']
    return a['s'],L,[(v*j)%L for j in a['shifts']]
def attach(S,n,L,g,p,x,z,learned):
    # For a perfect matching M, X cost for (a,u) equals
    # |a + M^T u| + |u| = |a| + 2|u| - 2|M(a) intersect u|.
    top=3*n
    for key,weight,u,a in learned:
        assert key in ('X','Z')and 0<weight<g
        assert all(w==sorted(set(w))and all(0<=i<n for i in w)for w in (u,a))
        if key=='X':support(z,x,a+[n+j for j in u]);q=p.T
        else:support(x,z,u+[n+j for j in a]);q=p
        cap=(len(a)+2*len(u)-g)//2
        assert (len(a)+2*len(u)-weight)%2==0
        for shift in range(L):
            M=q[np.ix_(translate(a,L,shift),translate(u,L,shift))]
            terms=M[M!=0].tolist()
            assert len(terms)==len(set(terms))
            if shift==0:assert 0<=(len(a)+2*len(u)-weight)//2<=len(terms)
            if cap>=len(terms):continue
            if cap<0:S.add_clause([]);break
            if len(terms)<10:
                for group in combinations(terms,cap+1):S.add_clause([-j for j in group])
            else:
                add=CardEnc.atmost(lits=terms,bound=cap,top_id=top,encoding=EncType.seqcounter)
                S.append_formula(add.clauses);top=max(top,add.nv)
def test(job):
    (i,v,g),initial,records=job
    s,L,t=substrate(i,v);n=s*L
    original=initial[0]
    if v not in (1,-1):raise ValueError
    if initial[1] is not None or records:
        p=labels(s,L,t)
        x,z=make(s,L,t)
        assert np.array_equal(p>0,x[:,:n])
    with Solver(name='cadical195',bootstrap_with=mapper(s,L,t,g))as S:
        if initial[1] is not None:
            assert original is True and len(initial[1])==n
            bits=np.zeros(3*n+1,np.uint8);bits[initial[1]]=1
            M=bits[p]
            assert (M.sum(0)==1).all()and (M.sum(1)==1).all()
            assert S.solve(assumptions=initial[1])
        if records:
            assert all(r['status']in ('budget','cap') for r in records[:-1])
            for rec in records:
                assert tuple(rec['job'][:3])==(i,v,g)
                attach(S,n,L,g,p,x,z,rec['cuts'])
            final=records[-1]
            if final['status']=='candidate':
                assert isinstance(i,str)
                match=final['model']
                assert len(match)==n and S.solve(assumptions=match)
                sel=np.zeros(3*n+1,np.uint8);sel[match]=1
                X,Z=update(x,z,sel[p])
                assert all(solve(X,Z,k)['exact_distance']>=g for k in 'XZ')
                return 'Fano screen retained'
            assert final['status']=='unsat'
        else:assert original is False
        assert S.solve()is False,(i,v,g)
    return 'negative'
def verify(save=False,partial=False,workers=4):
    import endpoint_launch as ee,read_endpoints
    t=time.monotonic()
    if not partial:
        ee.verify(save)
        read_endpoints.check()
    orig=lines(cloud/'endpoints/points-audit/trials.jsonl')
    replay=[]if partial else lines(cloud/'endpoints_retry/out/trials.jsonl')
    tests={(i,v,g):(a,m)for i,v,L,g,a,c,dt,m in orig+replay}
    assert len(orig)+len(replay)==len(tests)
    recs=defaultdict(list)
    for tag in ['surviving','stubborn']+([]if partial else ['remainder']):
        for a in lines(D/(tag+'.jsonl')):
            assert a['model']is None
            recs[tuple(a['job'][:3])].append(a)
    assert set(recs)=={k for k,(a,m)in tests.items()if a is not False}
    for a in lines(D/'firstFano.jsonl'):
        v=tuple(a['job'][:3]);assert v not in tests
        tests[v]=(None,None);recs[v].append(a)
    count=Counter();group=Counter()
    jobs=[(k,w,recs.get(k,[]))for k,w in tests.items()]
    with ProcessPoolExecutor(workers)as pool:
        for j,(key,result)in enumerate(zip(tests,pool.map(test,jobs,chunksize=8),strict=True),1):
            if j%400==0:print('audited',j,round(time.monotonic()-t,1),flush=True)
            s,L,_=substrate(*key[:2])
            count[result]+=1;group[s,L,key[-1],result]+=1
    print('PASS endpoint screen',dict(count),round(time.monotonic()-t,1),'s',flush=True)
    print(sorted(group.items()),flush=True)
    if partial:return
    q=dict(trials=len(tests),initial=len(orig),retry=len(replay),
           cuts=sum(len(v['cuts'])for r in recs.values()for v in r),
           by_class=[[*k,n]for k,n in sorted(group.items())])
    dest=D/'summary.json'
    if save:put(dest,q)
    assert read(dest)==q
if __name__=='__main__':
    if 'finish'in sys.argv:run(pending(),'remainder',3)
    verify('save'in sys.argv,'partial'in sys.argv,3)
