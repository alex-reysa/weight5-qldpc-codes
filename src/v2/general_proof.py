"""Replay the flag lower bound on all 15 choices of disjoint pairs.
Use explicit supports. No SAT solver, quotient by symmetries or CP required.
"""
from hybrid import case,read,put,DIR,PEAK,NEXT,support
from hook_general import layout
from itertools import combinations,product
from collections import Counter
from math import comb
import numpy as np
import sys

def weights(n,k,rows):
    doc,C,S,L,m,sets,Ms=case(n,k);pairs,modes,terms,ins,slots=layout(n,k)
    assert m==9*L and len(pairs)==10 and len(modes)==15
    costs=np.zeros((len(rows),9,16),np.int32)
    limit=np.empty(len(rows),np.int32)
    for p,(a,h)in enumerate(rows):
        w=set(a);assert len(w)==len(a)
        assert len({tuple(v)for v in h})==len(h)
        for u in h:
            i,j=terms[tuple(u)]
            w.symmetric_difference_update(u)
            for z,mode in enumerate(modes):
                if j in mode:costs[p,i,z]+=1
        support(C,S,sorted(w))
        limit[p]=len(a)+2*len(h)-doc['d']
        assert 0<=limit[p]<len(h)
    assert not costs[:,:,15].any()
    return costs,limit

def remaining(costs,limit):
    valid=np.all(costs<=limit[:,None,None],axis=0)
    options=[np.flatnonzero(row[:15]).tolist()for row in valid]
    def allowed(f):return [[15]if i in f else o for i,o in enumerate(options)]
    total=0
    for f in combinations(range(9),2):total+=int(np.prod([len(v)for v in allowed(f)]))
    assert total<1000000
    g=np.array([p for f in combinations(range(9),2) for p in product(*allowed(f))],np.int8).reshape((-1,9))
    assert len(g)==total
    return g
def broken(cost,b,g):
    v=np.zeros(len(g),np.int32)
    for i in range(9):
        if cost[i].any():v+=cost[i,g[:,i]]
    return v>b
def verify(n,k):
    f=read(DIR/n/f'general_{k}.json');rows=f['words']
    assert f['code']==n and f['sector']==k and f['flagged_fibres']==2
    costs,limit=weights(n,k,rows)
    g=remaining(costs,limit);r=len(g)
    for c,b in zip(costs,limit):
        g=g[~broken(c,b,g)]
        if not len(g):break
    assert len(g)==0
    schedule=read(DIR/n/'design.json')
    assert schedule['choice'][k].count(-2)==3
    assert schedule['period']==10 and schedule['capacity']==18 and 18*7+6*9==180
    print('PASS disjoint pairs',n,k,len(rows),'witnesses,',r,'survived single restrictions of',comb(9,2)*15**7,flush=True)

def create(n,k):
    from general_witness import record,restrict,explore
    candidates=record(n,k)
    if n==PEAK:restrict(n,k,candidates)
    pr=[];assert not len(explore(n,k,candidates,2,True,pr))
    pool=[[a,h]for t,b,a,h in pr]
    costs,limit=weights(n,k,pool)
    # Greedy selection, preferring constraints with many single-mode exclusions.
    selected=[]
    single=(costs>limit[:,None,None]).reshape((len(pool),-1))
    while single.any():
        v=int(np.argmax(single.sum(1)))
        selected.append(v)
        single[:,single[v]]=False
    g=remaining(costs[selected],limit[selected])
    violations=[int.from_bytes(np.packbits(broken(c,b,g),bitorder='little'),'little')for c,b in zip(costs,limit)]
    live=(1<<len(g))-1
    for j in selected:live&=~violations[j]
    while live:
        j=max(range(len(pool)),key=lambda i:(violations[i]&live).bit_count())
        assert live&violations[j]
        selected.append(j)
        live&=~violations[j]
    put(DIR/n/f'general_{k}.json',dict(code=n,sector=k,flagged_fibres=2,words=[pool[i]for i in selected]))
    verify(n,k)
def allchecks():
    for n in (PEAK,NEXT):
        for k in 'XZ':verify(n,k)
if __name__=='__main__':
    if 'save'in sys.argv:
        for n in (PEAK,NEXT):
            for k in 'XZ':create(n,k)
    else:allchecks()
