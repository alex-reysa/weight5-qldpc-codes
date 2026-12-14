"""Multiedges on three row orbits, with two simple cycle blocks.

The degree-two columns have binary mask J-I on both sides. If A,C are
the degree-three blocks then commutativity at the trivial character
requires A=C^T mod 2. Pairings are taken on individual incidences.
"""
import itertools as it
from functools import lru_cache
from collections import Counter,defaultdict
from math import prod,gcd
import numpy as np
from codes import OUT,read,put,construct,graph,solve
import json,sys,time
from ring_plan import smith
D=OUT/'search/three_arrays'
T=list(it.permutations(range(3)))
B=np.ones((3,3),int)-np.eye(3,dtype=int)
@lru_cache(None)
def systems():
    S=[np.array(a)for a in it.product([w for w in it.product(range(4),repeat=3)if sum(w)==3],repeat=3)if (np.array(a).sum(0)==3).all()]
    seen=set();z=[]
    for A,C in it.product(S,repeat=2):
        if ((A+C)%2).any():continue
        if (tuple(A.ravel()),tuple(C.ravel())) in seen:continue
        z.append((A,C))
        for p,q in it.product(T,repeat=2):
            v=A[np.ix_(p,q)];u=C[np.ix_(p,q)]
            seen.add((tuple(v.ravel()),tuple(u.ravel())))
            seen.add((tuple(u.T.ravel()),tuple(v.T.ravel())))
    return z
def template(i):
    A,C=systems()[i]
    X=np.hstack([A,B]);Z=np.hstack([B,C.T])
    assert not (X@Z.T%2).any()
    M=np.vstack([X,Z]);e=[(i,j)for (i,j),v in np.ndenumerate(M)for k in range(v)]
    assert len(e)==30 and (M.sum(0)==5).all() and (M.sum(1)==5).all()
    return tuple(e)
@lru_cache(None)
def pairs(x):
    if not x:return [()]
    a,b=x[0];out=[]
    for j,(c,d) in enumerate(x[1:],1):
        if a==c or b==d:continue
        for rest in pairs(x[1:j]+x[j+1:]):out.append(((a,b,c,d),)+rest)
    return out
def equations(e):
    for i,j in it.product(range(3),range(3,6)):
        row=tuple((5*i+p,5*j+q)for p,q in it.product(range(5),repeat=2)if e[5*i+p][1]==e[5*j+q][1])
        assert len(row)%2==0
        yield row,pairs(row)

def stats():
    for i,(A,C)in enumerate(systems()):
        e=template(i)
        w=list(equations(e));sz=[len(a)for a,b in w];r=[len(b)for a,b in w]
        n=prod(r);group=prod([1,1,2,6][v]for v in Counter(e).values())
        print(i,''.join(map(str,A.ravel())),''.join(map(str,C.ravel())),sz,r,n,group,n/max(1,group))
if __name__=='__main__'and 'stats'in sys.argv:stats()

def act(e):
    bins=defaultdict(list)
    for i,t in enumerate(e):bins[t].append(i)
    ids=list(range(len(e)))
    for q in bins.values():
        for i,j in zip(q,q[1:]):
            f=ids.copy();f[i]=j;f[j]=i;yield tuple(f)
    group={}
    for p,q in it.product(T,repeat=2):
        for swap in (0,1):
            def perm(i):
                return ((p if i<3 else q)[i%3]+3*((i//3)^swap))
            def F(i,j):return perm(i),(perm((j+3)%6)+3)%6
            if Counter(F(i,j)for i,j in e)!=Counter(e):continue
            s=ids.copy()
            for a,b in bins.items():
                for i,j in zip(b,bins[F(*a)]):s[i]=j
            group[tuple(s)]=swap
    known={tuple(ids)};generators=[]
    for h in group:
        if h in known:continue
        yield h
        generators.append(h);work=list(known)
        while work:
            v=work.pop()
            for g in generators:
                w=tuple(g[t]for t in v)
                assert w in group
                if w not in known:work.append(w);known.add(w)
    assert known==set(group)
def canon(t):
    return tuple(sorted((a,b,c,d)if a<c else(c,d,a,b)for a,b,c,d in t))
def classes(i):
    e=template(i);seen=set()
    A=[t for r,t in equations(e)]
    acts=list(act(e))
    for group in it.product(*A):
        key=canon(it.chain(*group))
        if key in seen:continue
        seen.add(key);queue=[key];size=0
        while queue:
            v=queue.pop();size+=1
            for s in acts:
                if s[0]<15:k=canon((s[a],s[b],s[c],s[d])for a,b,c,d in v)
                else:k=canon((s[b],s[a],s[d],s[c])for a,b,c,d in v)
                if k not in seen:queue.append(k);seen.add(k)
        yield key,size
    assert len(seen)==prod(map(len,A))
def tree(e):
    comp=list(range(12));free=[]
    for k,(i,j)in enumerate(e):
        a,b=comp[i],comp[j+6]
        if a==b:free.append(k)
        else:comp=[a if t==b else t for t in comp]
    assert len(free)==19 and len(set(comp))==1
    return np.asarray(free)
def parity(e,pair):
    n=len(pair);a=np.zeros((n,len(e)),int)
    assert n==18
    for i,(j,k,u,v)in enumerate(pair):
        assert e[j][0]==e[u][0]and e[k][0]==e[v][0]and e[j][1]==e[k][1]and e[u][1]==e[v][1]
        a[i,[j,v]]=1;a[i,[k,u]]=-1
    return a
def bad(e):
    # Distinct parallel edges and absence of all same-sector four-cycles.
    z=np.eye(len(e),dtype=int)
    for i,j in it.combinations(range(len(e)),2):
        if e[i]==e[j]:yield z[i]-z[j]
    for side in range(2):
        for i,j in it.combinations_with_replacement(range(side*3,side*3+3),2):
            p=[z[a]-z[b]for a,b in it.product(range(i*5,i*5+5),range(j*5,j*5+5))if a!=b and e[a][1]==e[b][1]]
            for a,b in it.combinations(p,2):yield a-b

def solve_family(i,key):
    e=template(i);free=tree(e);a=parity(e,key)
    aa=a[:,free]
    diag,b=smith(dict(free=free,rows=[list(enumerate(r.tolist()))for r in aa]))
    ids=[j for j,x in enumerate(diag)if abs(x)!=1]
    G=np.abs(np.array(diag)[ids])
    V=np.zeros((len(e),len(ids)),np.int64)
    V[free]=np.array(b)[:,ids]
    assert ((a@V)%np.where(G>0,G,10**14)==0).all()
    B=np.asarray(list(bad(e)))@V
    if any(np.all((row%np.where(G>0,G,10**14))==0)for row in B):return None
    return dict(diag=G.tolist(),basis=V.tolist())
def classify(save=False):
    t=time.monotonic();data=[];raw=orbits=0
    assert len(systems())==11
    for i in range(len(systems())):
        g=Counter();num=0
        for j,(key,times)in enumerate(classes(i)):
            sol=solve_family(i,key)
            num+=times
            if sol is not None:
                g[tuple(sol['diag'])]+=1
                data.append(dict(i=i,j=j,times=times,pattern=key,**sol))
            else:g[()]+=1
        raw+=num;orbits+=sum(g.values())
        if num:print('patterns',i,num,sum(g.values()),g,round(time.monotonic()-t,2),flush=True)
    assert (raw,orbits,len(data))==(85603,559,21)
    print('surviving patterns',len(data),flush=True)
    if save:put(D/'families.json',data)
    else:assert read(D/'families.json')==json.loads(json.dumps(data))
    return data
if __name__=='__main__'and 'patterns'in sys.argv:classify('save'in sys.argv)
