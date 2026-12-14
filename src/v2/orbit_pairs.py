"""Schedule orbits under verified physical graph automorphisms and translations."""
from split_pairs import *
from all_match import seed as witnesses
from collections import defaultdict
from functools import lru_cache
@lru_cache(None)
def induce(n,k,p):
    d,C,S,L,m,sets,Ms=case(n,k)
    pairs,modes,terms,ins,slots=layout(n,k)
    out=[]
    for flip,g in permute(n):
        target=('Z' if k=='X'else 'X') if flip else k
        terms={v:(u//L*p+u%p,j)for(u,j),v in layout(n,target)[3].items()}
        for w in range(p):
            def f(u):
                t=int(g[u]);return t//L*L+(t+w)%L
            table={}
            for (u,j),v in ins.items():
                key=(u//L*p+u%p,j)
                val=terms[tuple(sorted(map(f,v)))]
                assert table.setdefault(key,val)==val
            out.append((target,table))
    return out
def images(n,k,p,opt):
    for target,table in induce(n,k,p):
        res=[[] for t in opt]
        for i,row in enumerate(opt):
            for j in row:
                u,r=table[i,j];res[u].append(r)
        out=tuple(tuple(sorted(v))for v in res)
        assert all(row in layout(n,target)[1]for row in out)
        yield target,out
def classes(n,p,goal):
    obj=defaultdict(set)
    for k in 'XZ':
        for opt in read(DIR/n/'refine'/f'{k}{goal}.json'):
            t=(k,tuple(tuple(u)for u in opt))
            group=set(images(n,k,p,opt))
            assert t in group
            obj[min(group)].update(group)
    print('distinct',n,len(obj),Counter(map(len,obj.values())),Counter(t[0]for t in obj),flush=True)
    return obj
def rejects(n,k,p,goal,words,options):
    d,C,S,L,m,sets,Ms=case(n,k)
    terms={v:(i//L*p+i%p,j)for(i,j),v in layout(n,k)[3].items()}
    obs=[]
    for a,h in words:
        cap=len(a)+2*len(h)-goal
        if cap>=len(h):continue
        w=set(a)
        for t in h:w.symmetric_difference_update(t)
        support(C,S,sorted(w))
        ids=[terms[tuple(t)]for t in h]
        for t in range(p):
            obs.append((cap,[(i//p*p+(i+t)%p,j)for i,j in ids]))
    for opt in options:
        for v,edges in obs:
            if sum(j in opt[i]for i,j in edges)>v:
                yield (k,opt);break
def screen(n,p,goal):
    base=classes(n,p,goal)
    left=set(base)
    for k in 'XZ':
        orders={opt for group in base.values() for key,opt in group if key==k}
        bank=witnesses(n,k)
        bad=set(rejects(n,k,p,goal,bank,orders))
        known={}
        for f in (DIR/n/'refine'/'exact').glob(k+'*.json'):
            r=read(f)
            if r['period']==p:known[(k,tuple(tuple(q)for q in r['choice']))]=r['d']
        for name,group in base.items():
            if bad & group:left.discard(name)
            for t in known.keys()&group:
                if known[t]>=goal:print('EXACT',n,k,known[t],t[1],flush=True)
                left.discard(name)
        print(k,len(orders),'witnesses',len(bank),'bad',len(bad),'unchecked',len(left),flush=True)
    return [(n,k,p,list(map(list,o)))for k,o in sorted(left)]
def main(cap=0):
    jobs=[]
    for n,p in [(NEXT,3),(PEAK,2)]:
        jobs+=screen(n,p,21)
    todo=[]
    for k in 'XZ':
        for n in NEXT,PEAK:
            todo.extend([r for r in jobs if r[:2]==(n,k)][:cap])
    if cap:
        with ThreadPoolExecutor(4)as t:list(t.map(solve_opt,todo))
if __name__=='__main__':main(int(sys.argv[1])if len(sys.argv)>1 else 0)
