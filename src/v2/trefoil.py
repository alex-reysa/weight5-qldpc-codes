"""Two graphs with four-valent vertices. Each has two factors S,U.
For each vertex use two S and three U edges to bound a pentagon.
In permutation notation this asks S U S = U^2, hence (S U)^2 = U^3.
Glue the two factors S with opposite orientation for mixed checks.
"""
import numpy as np
from itertools import product
from collections import Counter,defaultdict
from random import Random
from codes import graph,solve,put,read,gf2_rank,OUT
from pathlib import Path
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_matrix
import math,sys

def inverse(s):return np.argsort(s)
def matrix(s,u,v):
    t=len(s)
    def layer(f,a,b):
        assert np.array_equal(f[a[f]],a[a])
        G=np.zeros((2*t,4*t),np.uint8)
        j=np.arange(t)
        for q in (j,a[f],t+j,t+a,t+f):G[j,q]=1
        for q in (j,2*t+j,2*t+f,3*t+j,3*t+inverse(b)):G[t+j,q]=1
        return G
    X=layer(s,u,v);Z=layer(inverse(s),v,u)
    Z=np.roll(Z,2*t,axis=1)
    assert (X.sum(1)==5).all() and (Z.sum(1)==5).all() and (X.sum(0)+Z.sum(0)==5).all()
    assert not (X@Z.T%2).any()
    return X,Z
def cycles(u):
    v=np.ones(len(u),bool);ls=[]
    for j in range(len(u)):
        if not v[j]:continue
        row=[]
        while v[j]:row.append(int(j));v[j]=False;j=u[j]
        ls.append(row)
    return sorted(ls,key=len)
def conjugate(u,v,r):
    cu,cv=cycles(u),cycles(v);r.shuffle(cv);cv.sort(key=len)
    t=np.zeros(len(u),int)
    for i,j in zip(cu,cv):
        if len(i)!=len(j):return
        q=r.randrange(len(j));t[i]=j[q:]+j[:q]
    assert np.array_equal(t[u],v[t])
    return t
def permute(a,q):return q[a[inverse(q)]]
def order(h,m,r,tri=0,single=0):
    # Central shift z moves one step in a block of h. Generate cube
    # and square roots in its centralizer on m such blocks.
    def root(k,a):
        xs=list(range(m));r.shuffle(xs)
        o=np.arange(m*h).reshape(m,h);v=o.copy()
        for i in xs[:a]:v[i]=np.roll(o[i],-pow(k,-1,h))
        for j in range(a,m,k):
            q=xs[j:j+k];w=1
            for b,i in enumerate(q):
                z=r.randrange(h)if b<k-1 else w%h
                v[i]=np.roll(o[q[(b+1)%k]],-z);w-=z
        return v.ravel()
    y=np.arange(h*m)
    u=root(3,tri);q=root(2,single)
    s=q[inverse(u)]
    z= y//h*h+(y+1)%h
    assert np.array_equal(u[u[u]],z)and np.array_equal(q[q],z)
    if (s==y).any()or(u[u]==y).any()or(s==u).any()or(u[s]==y).any():return
    return s,u
def two(s,u,r):
    a=conjugate(s,inverse(s),r)
    return permute(u,a)

def rep(h,m,a,b,r,repeat=1):
    sample=order(h,m,r,a,b)
    if sample is None:return
    s,u=sample
    if repeat>1:
        s,u=[np.concatenate([q+len(q)*i for i in range(repeat)])for q in sample]
    v=two(s,u,r)
    X,Z=matrix(s,u,v)
    H=csr_matrix(np.vstack([X,Z]).astype(np.int32))
    if connected_components(H.T@H,directed=False,return_labels=False)>1:return
    n=4*len(s);k=n-gf2_rank(X)-gf2_rank(Z)
    if k>0:return n,k,s,u,v
def survey(save=False,limit=5):
    d=OUT/'search/trefoil';d.mkdir(exist_ok=True)
    r=Random(45719);stats=Counter();samples=defaultdict(list)
    for h in range(1,36):
        for m in range(1,106//h+1):
            if h*m>105:continue
            for a in range(m%3,m+1,3):
                if a and (h%3==0 or h<=2):continue
                for b in range(m%2,m+1,2):
                    if b and h%2==0:continue
                    for j in range(limit):
                        rep0=r.randint(max(1,math.ceil(25/(m*h))),105//(m*h))
                        if rep0==1 and a==b==m:continue
                        if a==m or b==m:continue
                        stats['tried']+=1
                        x=rep(h,m,a,b,r,rep0)
                        if x is None:continue
                        n,k,s,u,v=x;stats[k]+=1
                        item=dict(h=h,m=m,a=a,b=b,rep=rep0,n=n,k=k,s=s.tolist(),u=u.tolist(),v=v.tolist())
                        samples[k].append(item)
    print('trials',stats,flush=True)
    if save:put(d/'samples.json',sum(samples.values(),[]))
    return samples
def test(items,cap=40):
    c=Counter()
    for j,e in enumerate(items[:cap]):
        X,Z=matrix(*(np.asarray(e[k])for k in ('s','u','v')))
        d=min(solve(X,Z,k,timeout=180)['exact_distance']for k in 'XZ')
        c[e['k'],d]+=1
        if d>=11:print('check',j,e['n'],e['k'],d,flush=True)
    print(c,flush=True)
if __name__=='__main__':
    data=survey('save'in sys.argv,int(sys.argv[1]))
    if data:
        print('sizes',[(k,len(v),min(e['n']for e in v))for k,v in sorted(data.items())])
        if 'test'in sys.argv:test([row for k in sorted(data,reverse=True)for row in data[k]])

def audit(save=False):
    from cubic_upper import support
    from concurrent.futures import ThreadPoolExecutor
    d=OUT/'search/trefoil'
    data=read(d/'samples.json')
    def sample(e):
        X,Z=matrix(*(np.array(e[p])for p in 'suv'))
        for k in 'XZ':
            r=solve(X,Z,k,timeout=240)
            if r['exact_distance']<12:return [k,r['witness']]
        return None
    if save:
        with ThreadPoolExecutor(3)as pool:
            rows=[]
            for j,x in enumerate(pool.map(sample,data)):
                if x is None:print('trefoil survivor',j,data[j]['k'],data[j]['n'],flush=True)
                rows.append(x)
            put(d/'short.json',rows)
    counts=Counter()
    last=read(d/'last.json')
    for i,(e,w)in enumerate(zip(data,read(d/'short.json'),strict=True)):
        X,Z=matrix(*(np.array(e[p])for p in 'suv'))
        assert len(X.T)-gf2_rank(X)-gf2_rank(Z)==e['k']
        if w is None:
            a,b=last.pop(str(i))
            assert (e['n'],e['k'],len(a),len(b))in ((228,2,12,12),(400,2,14,14))
            support(Z,X,a);support(X,Z,b)
            counts[len(a)]+=1
            continue
        k,v=w
        support(*((Z,X)if k=='X'else(X,Z)),v)
        assert len(v)<12
        counts[len(v)]+=1
    assert not last and len(data)==327
    print('checked trefoil sample',len(data),counts,flush=True)
