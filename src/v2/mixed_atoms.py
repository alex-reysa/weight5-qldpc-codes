"""Witnesses supported by a forest of incidence orbits at mixed periods.
Choose origins so all voltages on this induced forest vanish. At the
primitive scale the entire fibre of inputs can be treated at once.
"""
from mixed_cycle import *
from functools import reduce
from operator import xor
def forests(M,N,mat):
    # Enumerate maximal subsets of input vertices whose incident edges
    # admit a simultaneous zero gauge.
    feasible=[]
    for j in range(len(N)-1,-1,-1):
        for chosen in combinations(range(len(N)),j+1):
            if any(set(chosen)<=w for w in feasible):continue
            C=set(chosen)
            comp=list(range(len(M)+len(N)))
            for i,v,t in mat:
                if v not in C:continue
                a,b=comp[i],comp[len(M)+v]
                if a==b or t>1:break
                comp=[a if h==b else h for h in comp]
            else:
                feasible.append(C);yield chosen
def pivots(cols):
    table={}
    for j,(v,mask)in enumerate(cols):
        y=1<<j
        while v:
            p=v.bit_length()-1
            if p not in table:table[p]=v,mask,y;break
            r,jm,u=table[p]
            v^=r;mask^=jm;y^=u
        if not v and mask:yield y,mask

def atoms(M,N,mat):
    E,F=arrays(M,N,mat)
    active=kernel(F.T%2)
    if not active and not kernel(E%2):return
    starts=[sum(M[:i])for i in range(len(M))]
    columns=[[]for _ in N]
    target=[((1<<s)-1)<<starts[i]for i,s in enumerate(M)]
    for j,n in enumerate(N):
        column=[0]*n
        for i,t,w in mat:
            if t!=j or w>1:continue
            g=gcd(M[i],N[j])
            for u in range(g):
                sites=sum(1<<(starts[i]+r)for r in range(u,M[i],g))
                for v in range(u,n,g):column[v]^=sites
        columns[j]=column
    for S in forests(M,N,mat):
        col=[(v,1<<j)for j in S for v in columns[j]]
        for y,a in pivots(col):
            yield y.bit_count()
        # Moves on a whole input subinterval are boundaries except
        # for a nontrivial XOR of output cycles.
        if not active:continue
        c=[(v,0)for v,q in col]
        c.extend((v,sum(1<<b for b,k in enumerate(active)if k>>i&1))for i,v in enumerate(target))
        for y,a in pivots(c):
            cost=0;start=0
            for j in S:
                n=N[j];mask=(1<<n)-1;bits=(y>>start)&mask;start+=n
                cost+=(bits^(((bits<<1)&mask)|(bits>>(n-1)))).bit_count()
            assert cost
            yield cost

def bound(v):
    M,N,mat=(v[p]for p in ('M','N','mat'))
    best=999
    for A,B,T in [(M,N,mat),(N,M,[[j,i,t]for i,j,t in mat])]:
        for cap in atoms(A,B,T):
            if cap<12:return cap
            best=min(best,cap)
    return best
def test(p,save=False):
    d=read(DIR/f'size{p}.json')
    hits=[];stats=Counter()
    for j,v in enumerate(d['projections']):
        c=bound(v)
        choices=[[s,g]for s,g in v['scales']if g<=c]
        if not choices:continue
        hits.append(dict(j=j,**dict(v,scales=choices)))
        stats[sum(e[2]for e in v['mat'])-p+1]+=len(choices)
    target=DIR/f'left{p}.json'
    print('forest',p,len(d['projections']),len(hits),sum(stats.values()),stats,flush=True)
    if save:put(target,hits)
    else:assert read(target)==hits
    return hits
if __name__=='__main__':
    for p in range(2,int(sys.argv[1])+1):test(p,'save'in sys.argv)
