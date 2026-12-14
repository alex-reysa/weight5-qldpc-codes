"""Dihedral-cycle lifts. Reflections act on the edge index with a -1 correction."""
import numpy as np,itertools,math
from functools import lru_cache
from codes import *
import classify
from bases import edge_ids,kernel
from double import metric
from collections import Counter
from antipode import check_walk

PROJ=read(OUT/'search/projections.json')
def matrices(s,L,edges):
    a=np.zeros((s*L,s*L),np.uint8)
    c=np.zeros_like(a)
    h=np.arange(L)
    for i,j,v,p in edges:
        assert p in (0,1)
        u=(1-2*p)*h+v
        a[i*L+u%L,j*L+h]^=1
        c[i*L+(u-p)%L,j*L+h]^=1
    b=np.kron(np.eye(s,dtype=np.uint8),np.eye(L,dtype=np.uint8)^np.roll(np.eye(L,dtype=np.uint8),1,0))
    return np.hstack((a,b)),np.hstack((b.T,c.T))
def profile(name):
    m=classify.base(PROJ[name]);s=len(m)
    E,V=edge_ids(m);n=len(V)
    A=np.zeros((s,s,n),int)
    for t,h in enumerate(V):A[(*E[h],t)]=1
    return m,E,V,A

def words(m,limit=4):
    for w in kernel(m):
        q=[j for j in range(m.shape[1])if w>>j&1]
        if len(q)>limit:continue
        h=[]
        for i,row in enumerate(m[:,q]):
            if not row.any():continue
            x,y=np.flatnonzero(row)
            h.append((int(x),int(y),i))
        h.sort()
        # Orient a spanning tree away from vertex 0.
        t=[];reached={0}
        while len(reached)<len(q):
            for a,b,i in h:
                if (a in reached)==(b in reached):continue
                h.remove((a,b,i))
                if a not in reached:a,b=b,a
                t.append((a,b,i));reached.add(b);break
            else:break
        if len(reached)==len(q):yield q,t,h

@lru_cache(None)
def signed(t,ch,bits):
    w=1+len(t);e=len(t)+len(ch)
    path=np.zeros((w,e),int)
    for k,(i,j) in enumerate(t):
        path[j]=path[i];path[j,k]+=1
    g=np.eye(e,dtype=int)[len(t):]
    for k,(i,j) in enumerate(ch):
        g[k]-=path[j]-(1-2*bits[k])*path[i]
    return tuple(map(tuple,g.tolist()))
def cards(name):
    m,E,V,A=profile(name);u=len(V)
    for trans,(b,arr) in enumerate(((m,A),(m.T,A.transpose(1,0,2)))):
        W=np.array([[w>>i&1 for i in range(len(m))] for w in kernel(b.T)],int)
        for q,t,h in words(b):
            e=t+h;n=len(h)
            masks=tuple(v for v in itertools.product(range(2),repeat=n)
                    if (W[:,[i for x,y,i in h]]@v%2).any())
            assert masks
            # Restriction of edge signs to the independent cycles.
            G=np.array(signed(tuple(z[:2]for z in t),tuple(z[:2]for z in h),(0,)*n))
            M=np.array([arr[i,q[y]]-arr[i,q[x]] for x,y,i in e])
            yield trans,q,t,h,masks,G@M%2
def desc(t,h,masks,bits):
    return tuple(e[:2]for e in t),tuple(e[:2]for e in h),masks,bits
@lru_cache(128)
def unitmetric(G,bits,L):
    t=metric(G,L)
    if not any(bits):return t
    # Minimise over the independent fibre origin by revolving through a
    # subgroup of order L/gcd(2,L). Binary doubling avoids a long loop.
    u=t.copy();step=2
    while step<2*L:
        u=np.minimum(u,np.roll(u,tuple(step*p for p in bits),axis=tuple(range(len(bits)))))
        step*=2
    return u

@lru_cache(1024)
def bound(key,L):
    t,ch,masks,bits=key
    G=signed(t,ch,bits);w=len(t)+1
    S=unitmetric(G,bits,L)
    first=w+S
    f=math.gcd(2,L);N=2*L//f
    T=unitmetric(G,bits,N)
    for v in masks:
        r=tuple(-((L+2-f)//f*b+L//f*a) for a,b in zip(v,bits))
        g=np.roll(T,r,axis=tuple(range(len(bits))))[(slice(None,None,2//f),)*len(bits)]
        first=np.minimum(first,2*w+f*g)
    return first
def screening(name,mode=0):
    m,E,V,A=profile(name);u=len(V)
    allsigns=np.array([v for v in itertools.product(range(2),repeat=u)if any(v)])
    tabs=list(cards(name));groups={}
    for i,(a,q,t,h,masks,C) in enumerate(tabs):
        z=allsigns@C.T%2
        for bits in itertools.product(range(2),repeat=len(h)):
            hits=np.flatnonzero((z==bits).all(1));key=desc(t,h,masks,bits)
            if not len(hits):continue
            if key not in groups:groups[key]=np.zeros(len(allsigns),bool)
            groups[key][hits]=1
    lens=list(classify.bounds(len(m),int(math.log2(len(kernel(m))+1)),len(m) in (3,6)and name in ['a3_0','a6_3']))
    print(name,'groups',len(groups),'sign count',len(allsigns),flush=True)
    for L,g in lens:
        if mode and L not in [lens[-1][0],lens[0][0]]:continue
        B=np.full(len(allsigns),L)
        for key,mask in groups.items():
            if (B[mask]<g).all():continue
            B[mask]=np.minimum(B[mask],int(bound(key,L).max()))
        if (B>=g).any():print(name,L,g,'alive',int((B>=g).sum()),'max',int(B.max()),flush=True)
    bound.cache_clear();unitmetric.cache_clear();metric.cache_clear()
if __name__=='__main__':
    for name in sys.argv[1:]:screening(name)

@lru_cache(None)
def signreps(name):
    from double_compile import action_group
    m,E,V,A=profile(name);u=len(V)
    acts=action_group(name)%2
    choices=set(itertools.product(range(2),repeat=u))-{(0,)*u}
    reps=[]
    while choices:
        rep=min(choices)
        images=set(map(tuple,(acts@rep%2).tolist()))
        assert rep in images and images<=choices
        choices-=images
        reps.append((rep,len(images)))
    return tuple(reps)

@lru_cache(None)
def linear(name,v):
    m,E,V,A=profile(name);u=len(V)
    neg=A@v%2
    aug=np.concatenate([A,np.zeros_like(A[:,:,:1])],axis=2)
    models=[]
    for trans,q,t,h,masks,C in cards(name):
        w=neg.T if trans else neg
        x=aug
        if trans:
            # Reverse both index sets after transposition to restore the +1 direction.
            x=aug.transpose(1,0,2)*(1-2*w[:,:,None])
            x[:,:,-1]-=w*(1-2*w)
        sign=1-2*w
        pot=np.ones(len(t)+1,int)
        for i,j,k in t:pot[j]=pot[i]*sign[k,q[i]]*sign[k,q[j]]
        bits=tuple(map(int,C@v%2))
        assert bits==tuple(int(pot[i]*pot[j]*sign[k,q[i]]*sign[k,q[j]]<0)for i,j,k in h)
        key=desc(t,h,masks,bits)
        G=np.array(signed(key[0],key[1],bits))
        R=G@np.array([pot[j]*sign[k,q[j]]*(x[k,q[j]]-x[k,q[i]])for i,j,k in t+h])
        assert np.array_equal(R[:,:u]@v,(1 if trans else -1)*np.array(bits))
        models.append((key,R))
    return models

def strict(name):
    m,E,V,A=profile(name);s=len(m);u=int(math.log2(len(kernel(m))+1))
    for L,g in classify.bounds(s,u,name in ('a6_3','a3_0')):
        n=2*s*L;gate=max(12,1+math.isqrt(n*(18 if n<=300 else 22)//(6*u)))
        if gate<=L:yield L,gate
def inspect(name):
    reps=signreps(name);print(name,len(reps))
    u=len(reps[0][0])
    for v,num in reps:
        forms=linear(name,v)
        gates=[(L,g) for L,g in strict(name)if all(int(bound(key,L).max())>=g for key,R in forms)]
        if gates:
            print(''.join(map(str,v)),num,len(gates),sum(any(k[3])for k,R in forms),np.linalg.matrix_rank(np.vstack([m[:,:-1]for k,m in forms])),u)
            if name=='a6_5':print(np.vstack([z for k,z in forms[:2]]))
