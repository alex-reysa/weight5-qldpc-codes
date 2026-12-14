"""Necessary SAT clauses from shifted copies of all path fillings on a K4.
Each physical cubic incidence has one variable indicating the endpoint change.
Each selected input column moves exactly one of its three images forward.
The dual calculation uses both reversed coordinates and the transposed shifts.
"""
from itertools import combinations,product
from functools import lru_cache
from collections import Counter
import numpy as np
from pysat.solvers import Solver
import time,sys,json
P=list(combinations(range(4),2))
@lru_cache(4)
def grid(L):
    g=np.indices((L,L,L),dtype=np.int16).reshape(3,-1)
    return np.vstack([np.zeros(g.shape[1],np.int16),g])
def clauses(L,h,g,sides=1):
    # h are the last three gauge-fixed differences. E coordinates are
    # physical column times, reduced for each edge by the tree gauges.
    p=grid(L)
    u=np.array([(p[j]-p[i]+e)%L for (i,j),e in zip(P,(0,0,0,*h))])
    bill=8+np.minimum(u,L-u).sum(0)
    cap=(bill-g)//2
    if cap.min()<0:return {()}
    out=set()
    for t in np.flatnonzero(cap<4):
        # enumerate all possible orientations, including the half-cycle tie
        a=[[(2*e,i)] if 0<2*v<L else [(2*e+1,j)] if 2*v>L else [(2*e,i),(2*e+1,j)]if v else []for e,((i,j),v)in enumerate(zip(P,u[:,t]))]
        for sel in combinations([k for k,q in enumerate(a)if q],int(cap[t])+1):
            for idx in product(*(a[k]for k in sel)):
                if len(set(i for e,i in idx))<len(sel):continue
                off=p[idx[0][1],t]
                clause=tuple((e,int((p[i,t]-off)%L)) for e,i in idx)
                out.add(clause)
    # Only undominated clauses modulo translation
    alive=set()
    for q in sorted(out,key=lambda z:(len(z),z)):
        if any(tuple((a,(b-r[0][1])%L)for a,b in r)in alive for k in range(1,len(q))for r in combinations(q,k)):continue
        alive.add(q)
    return alive
def small(L,h,g,solver='cadical195'):
    m=clauses(L,h,g)
    assert ()not in m
    def var(a,t):return a*L+t%L+1
    formula=[]
    for t in range(L):
        for v in range(4):
            vs=[var(2*e+z.index(v),t)for e,z in enumerate(P)if v in z]
            formula.append(vs)
            for a,b in combinations(vs,2):formula.append([-a,-b])
        for e,v in enumerate((0,0,0,*h)):formula.append([-var(2*e,t+v),-var(2*e+1,t)])
        for q in m:formula.append([-var(a,t+offset) for a,offset in q])
    with Solver(name=solver,bootstrap_with=formula)as s:
        s.conf_budget(50000);r=s.solve_limited()
    return r,Counter(map(len,m))
def extract(s,L,shifts):
    from quartet_forms import forms
    free,F=forms(s);R=F@np.array(shifts)[free]%L
    return [tuple(map(int,r))for r in R]
if __name__=='__main__':
    from codes import OUT,read
    d=read(OUT/'codes/qc_400_8_19.json')
    v=[e[-1]for e in d['spec']['edges'][10:]]
    for h in extract(10,20,v):
        t=time.monotonic()
        print(h,small(20,h,20),round(time.monotonic()-t,3))
def qr(s,L,shifts):
    # primal and dual projected differences. In the dual, reverse all
    # vertical coordinates so a selected row endpoint still moves forward.
    p=[1,2,3,4,0,6,7,8,9,5] if s==10 else [(i+1)%7 for i in range(s)]
    q=[3,5,6,8,9,0,4,2,1,7] if s==10 else [(i+3)%7 for i in range(s)]
    M=np.full((s,s),-1);E=[]
    for a,perm in enumerate((range(s),p,q)):
        for j,i in enumerate(perm):M[i,j]=len(E);E.append((i,j))
    v=np.array([0]*s+shifts)
    assert len(v)==len(E)==3*s and (M>=0).sum()==len(E)
    desc=[]
    for dual,N in enumerate((M,M.T)):
        for subset in combinations(range(s),4):
            cols=N[:,subset]
            if np.any((cols>=0).sum(1)%2):continue
            edges=[];diff=[]
            for a,b in P:
                i,=np.flatnonzero((cols[:,a]>=0)&(cols[:,b]>=0))
                g,h=int(cols[i,a]),int(cols[i,b])
                edges.extend([g,h]);diff.append(int(v[h]-v[g]))
            delta=np.array([0,*diff[:3]])
            shift=tuple(int((d+delta[a]-delta[b])%L)for (a,b),d in zip(P[3:],diff[3:]))
            adj=[]
            for e in range(12):
                j=edges[e]
                adj.append((j,(int(delta[P[e//2][e%2]])-v[j])%L if dual else (-int(delta[P[e//2][e%2]]))%L))
            desc.append((dual,shift,adj))
    assert len(desc)==(10 if s==10 else 14)
    return M,v,desc
@lru_cache(300)
def reduced(L,h,g):
    return sorted(clauses(L,h,g))
def mapper(s,L,shifts,g,period=None):
    F=L if period is None else period
    assert L%F==0
    M,v,desc=qr(s,L,shifts)
    for side,N in enumerate((M,M.T)):
        for row in N:
            edges=row[row>=0]
            assert len(edges)==3
            for i in range(F):
                z=[1+int(e*F+(i if side else (i-v[e])%F))for e in edges]
                yield z
                for a,b in combinations(z,2):yield [-a,-b]
    seen=set()
    for dual,h,adj in desc:
        sign=-1 if dual else 1
        for q in reduced(L,h,g):
            if not q:yield [];return
            vs=sorted((int(adj[a][0]),int((adj[a][1]+sign*t)%F))for a,t in q)
            r=tuple((e,(a-vs[0][1])%F)for e,a in vs)
            if r in seen:continue
            seen.add(r)
            for u in range(F):yield [-1-e*F-(u+a)%F for e,a in r]
def direct(s,L,shifts,idx):
    M,v,desc=qr(s,L,shifts)
    diff=np.asarray(idx).reshape(3*s,L)
    # Selected endpoint matrix in physical sites
    mat=np.zeros((s*L,s*L),np.uint8)
    for (i,j),e in np.ndenumerate(M):
        if e>=0:
            t=np.arange(L)
            mat[i*L+(t+v[e])%L,j*L+t]=diff[e]
    assert np.all(mat.sum(0)==1)and np.all(mat.sum(1)==1)
    out=L
    p=grid(L)
    for side,h,A in desc:
        U=np.array([(p[j]-p[i]+e)%L for (i,j),e in zip(P,(0,0,0,*h))])
        for t in range(L):
            V=np.array([diff[e,((p[P[j//2][j%2]]+t)*(1-2*side)+off)%L]for j,(e,off)in enumerate(A)])
            W=(U+V[1::2].astype(int)-V[::2].astype(int))%L
            out=min(out,4+int(np.minimum(W,L-W).sum(0).min()))
    return out
def screen(job):
    s,L,g,shifts,F,solver,limit=job
    now=time.monotonic()
    with Solver(name=solver,bootstrap_with=mapper(s,L,shifts,g,F))as S:
        S.conf_budget(limit)
        ans=S.solve_limited()
        model=None
        if ans:model=[j for j in S.get_model() if j>0]
        return [ans,model,S.accum_stats()['conflicts'],round(time.monotonic()-now,4)]
