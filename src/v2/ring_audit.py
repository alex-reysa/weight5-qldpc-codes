"""Recompute all sampled whole-lift ranks and the paired differences over Z/L."""
from codes import *
from collections import defaultdict,Counter
from math import gcd,prod
from ring_plan import systems
import fast,time
from itertools import combinations
BASE=ROOT/'results/xiper_downloads'

def audit(tag='ringB',save=True):
    d=OUT/'search'/tag
    start=time.monotonic()
    cfg=list(map(json.loads,open(d/'inputs.jsonl')))
    src=d if tag=='ringB' else BASE/tag/'out'
    info={i:sys for i,kind,item,sys in systems() if sys}
    samples=defaultdict(list);hist=Counter();summary=Counter();saved=Counter();counts=defaultdict(Counter)
    for line in open(src/'hits.txt'):
        i,h,j,a,b,*v=map(int,line.split())
        assert 0<=i<len(cfg) and 0<=h<4 and j%4==h and a+b>=3 and min(a,b)>=0
        samples[i].append((j,a,b,v));saved[i,h,a+b]+=1
    seen=set()
    for line in open(src/'budget.txt'):
        i,h,n,w,c,*bins=line.split()
        i,h,n,w,c=map(int,(i,h,n,w,c))
        q=cfg[i]
        assert (i,h) not in seen and 0<=h<4 and 0<=c<=w<=n==(q['budget']+3-h)//4
        seen.add((i,h));summary.update(draws=n,no4=w,connected=c)
        counts[q['kind']].update(draws=n,no4=w,connected=c)
        bb=dict(tuple(map(int,p.split(':'))) for p in bins)
        assert sum(bb.values())==c and len(bb)==len(bins)
        hist.update(bb)
        for k,nc in bb.items():
            if k>=3:assert min(q['cap'],nc)==saved.pop((i,h,k),0)
    assert len(seen)==4*len(cfg) and not saved and sum(hist.values())==summary['connected']
    print('budgets',summary,hist,flush=True)
    summary['tasks']=len(cfg);summary['samples']=sum(map(len,samples.values()))
    records=[]
    for i,q in enumerate(cfg):
        m=q['cols'];L=q['L'];mx=q['mx'];sy=info[q['sys']]
        n=m*L;units=[k for k in range(1,L) if gcd(k,L)==1]
        assert 100<=n<=420 and prod(q['rad'])==q['size'] and gcd(q['step'],q['size'])==1
        uniq=set();used=set()
        for j,a,b,v in sorted(samples[i]):
            assert 0<=j<q['budget'] and j not in used;used.add(j)
            t=(j*q['step']+q['seed'])%q['size']
            assert len(v)==len(q['rad'])
            for z,r in zip(v,q['rad']):assert z==t%r;t//=r
            assert t==0
            def f(r):return sum(x*y for x,y in zip(r,v))%L
            assert all(f(g) for g in q['bad'])
            E={(r,c):f(g) for r,c,*g in q['edges']}
            assert gcd(L,*E.values())==1 and list(E)==sy['e']
            assert all((E[x,u]-E[y+mx,u]-E[x,w]+E[y+mx,w])%L==0 for x,y,u,w in sy['pairs'])
            vv=min(tuple(y*k%r for y,r in zip(v,q['rad'])) for k in units)
            if vv in uniq:continue
            uniq.add(vv)
            spec=dict(family='masked',mx=mx,mz=m-mx,cols=m,L=L,ex=[[r,c,e]for (r,c),e in E.items() if r<mx],
                      ez=[[r-mx,c,e]for (r,c),e in E.items() if r>=mx])
            x,z,_=construct(spec)
            assert x.shape[1]==z.shape[1]==n and (x.sum(1)==5).all() and (z.sum(1)==5).all() and (x.sum(0)+z.sum(0)==5).all()
            assert fast.rank(x)==len(x)-a and fast.rank(z)==len(z)-b,(i,j,a,b)
            # Every nontrivial shift is gauged off a spanning tree. The gcd
            # test implies connectivity. Cross pairing implies CSS exactly.
            if j%137==0:
                assert not (x@z.T%2).any()
                assert connected_components(csr_matrix(x.T@x + z.T@z),directed=False,return_labels=False)==1
            records.append(dict(label=q['kind'],spec=spec,n=n,k=a+b,origin=[i,j],voltage=v))
            counts[q['kind']]['distinct']+=1
        if i%1000==999:print(i,len(records),round(time.monotonic()-start,2),flush=True)
    summary['distinct']=len(records)
    a=dict(summary=summary,histogram={str(k):v for k,v in sorted(hist.items())},groups=counts)
    if save:
        put(d/'stats.json',a)
        with open(d/'hits.jsonl','w') as out:
            for v in records:print(json.dumps(v,separators=(',',':')),file=out)
    else:
        assert read(d/'stats.json')==a and all(u==v for u,v in zip(map(json.loads,open(d/'hits.jsonl')),records,strict=True))
    print(a,time.monotonic()-start)
if __name__=='__main__':audit()
