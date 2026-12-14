"""Many-winding upper bounds for connected projected kernel words.
The jth derivative costs j on each marked horizontal fibre. At odd j
it gives the stated horizontal projection. At even j a nonzero vertical
class is needed, selected by testing the chord mask against the dual.
"""
import math,itertools,tempfile,sys
from collections import defaultdict,Counter
from functools import lru_cache
from codes import *
from dihedral import words,signed
from bases import kernel,edge_ids
from double import metric

def restrictions(m):
    E,V=edge_ids(m)
    Z=np.zeros(m.shape+(len(V),),int)
    for j,p in enumerate(V):
        Z[*E[p],j]=1
    for b,C in [(m,Z),(m.T,Z.transpose(1,0,2))]:
        W=np.array([[w>>i&1 for i in range(len(b))]for w in kernel(b.T)],int).reshape(-1,len(b))
        for q,t,h in words(b,limit=b.shape[1]):
            if not h:raise ValueError('an irregular survivor should not have a small tree')
            masks=tuple(v for v in itertools.product(range(2),repeat=len(h))
                    if (W[:,[i for x,y,i in h]]@v%2).any())
            G=np.array(signed(tuple(e[:2]for e in t),tuple(e[:2]for e in h),(0,)*len(h)))
            H=G@np.array([C[i,q[y]]-C[i,q[x]] for x,y,i in t+h])
            # Merge repeated unoriented steps. The identity is present.
            S=tuple(sorted({min(tuple(a.tolist()),tuple(-a)) for a in G.T if any(a)}))
            yield (len(q),S,masks),H
@lru_cache(180)
def dist(S,L):
    # Winding does not distinguish loops represented by the same generator.
    A=np.array(S,dtype=int).T
    assert all(tuple(-v)in S for v in np.eye(len(A),dtype=int))
    return metric(tuple(map(tuple,A.tolist())),L)
@lru_cache(64)
def table(key,L):
    w,S,masks=key;h=len(S[0])
    B=np.full((L,)*h,L,dtype=np.uint16)
    for j in range(1,L//w+1):
        if j*w>=int(B.max()):break
        f=math.gcd(L,j)
        if j%2:
            N=L//f;T=dist(S,N)
        else:
            if not masks:continue
            N=2*L//f;T=dist(S,N)
            T=np.minimum.reduce([np.roll(T,tuple(k*(N//2) for k in m),axis=tuple(range(h)))for m in masks])
        a=j//f*np.arange(L)%N
        B=np.minimum(B,j*w+f*T[np.ix_(*([a]*h))].astype(int))
    return B
def rough(col,verbose=False):
    keep=[];hist=Counter();before=Counter();cache={}
    for graph,m,ls in col:
        u=sorted(restrictions(m),key=lambda t:(len(t[1]),t[0][0]))
        assert u
        before[len(u[0][1])]+=len(ls)
        alive=[]
        for L,g in ls:
            for key,H in u:
                if len(H)>3 or (2*L)**len(H)>5_000_000:break
                if (key,L) not in cache:cache[key,L]=int(table(key,L).max())
                if cache[key,L]<g:hist[(len(H),key[0])]+=1;break
            else:alive.append((L,g));continue
            if len(H)>3 or (2*L)**len(H)>5_000_000:alive.append((L,g))
        if alive:keep.append((graph,m,alive))
        if metric.cache_info().currsize>80:metric.cache_clear()
    print('ranks',before,'reject',hist,'left',len(keep),sum(len(a)for i,m,a in keep),flush=True)
    if verbose:
        print(Counter((m.shape,gf2_rank(m))for i,m,a in keep for _ in a))
        for i,m,a in keep[:10]:print(i,m.shape,len(a),a[0],a[-1],flush=True)
    return keep
def preview():
    return [(g,np.array(m,np.uint8),a)for g,m,a in read(OUT/'search/lowdegree/preview.json')]
if __name__=='__main__':rough(preview(),True)

def lifts(m,L,g):
    forms=[(k,H)for k,H in restrictions(m)if len(H)<=3]
    u=forms[0][1].shape[1]
    @lru_cache(None)
    def cover(i,S):
        key,H=forms[i]
        if not S:return table(key,L)>=g
        j=S[-1];a=cover(i,S[:-1]);r=H[:,j]
        if not r.any()or a.all():return a
        t=1
        while t<L:
            a=a|np.roll(a,tuple(r*t),axis=tuple(range(len(r))));t*=2
        return a
    x=np.empty((1,0),np.int16);used=[];todo=tuple(range(u))
    while todo:
        def step(j):
            rem=tuple(p for p in todo if p!=j)
            q=math.prod(float(cover(i,rem).mean())for i in range(len(forms)))
            return q,j,rem
        _,j,todo=min(step(j)for j in todo)
        r=L if used else L//2+1
        x=np.column_stack([np.repeat(x,r,axis=0),np.tile(np.arange(r,dtype=np.int16),len(x))]);used.append(j)
        for i in sorted(range(len(forms)),key=lambda i:cover(i,todo).mean()):
            B=cover(i,todo)
            if B.all():continue
            H=forms[i][1][:,used]
            assert L*int(np.abs(H).sum(1).max())<32767
            x=x[B[tuple((H.astype(np.int16)@x.T)%L)]]
            if not len(x):return []
    x=x[:,np.argsort(used)]
    # The leading comparison is on the FIRST variable in elimination order.
    z=x[:,used];w=(-z)%L
    i=np.argmax(z!=w,axis=1);j=np.arange(len(i))
    return x[z[j,i]<=w[j,i]]
def tail(col):
    for graph,m,ls in rough(col):
        for L,g in ls:
            u=lifts(m,L,g)
            print(graph,L,g,len(u),flush=True)
            yield graph,m,L,g,u
