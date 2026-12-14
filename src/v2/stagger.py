"""Period-two monotone chain transports, regular checks and columns.
A vertex t maps to t+u-b*(t%2), b in {0,1,-1}. Its edge maps to
the whole interval from f(t) to f(t+1). Half steps are paired in each
column and row. Profiles b and the dual b' are oriented by the origin
on each fibre. Every paired incidence has u even iff b'=1.
"""
import itertools as it,sys,time
from functools import lru_cache
from collections import Counter
import numpy as np
from quartet_forms import forms, get
from bases import kernel
from codes import OUT,read,put,graph,solve
P=list(it.combinations(range(4),2))
G=np.array([[1,-1,0,1,0,0],[1,0,-1,0,1,0],[0,1,-1,0,0,1]],int)
def array(u,b,L):
    assert u.shape==b.shape
    s=len(u);I=np.eye(s*L,dtype=np.uint8)
    B=I.copy()
    idx=np.arange(s*L);B[idx//L*L+(idx+1)%L,idx]^=1
    A=np.zeros_like(B);C=np.zeros_like(B)
    for i,j in np.argwhere(u>=0):
        for t in range(L):
            f=t+u[i,j]-b[i,j]*(t%2)
            A[i*L+f%L,j*L+t]=1
            step=1-(-1)**t*b[i,j]
            for v in range(f,f+step):C[i*L+v%L,j*L+t]=1
    assert (A.sum(0)==3).all()and (A.sum(1)==3).all()
    assert (C.sum(0)==3).all()and (C.sum(1)==3).all()
    assert not ((A@B+B@C)%2).any()
    return np.hstack([A,B]),np.hstack([B.T,C.T])
def dual(u,b,L):
    a=(1-2*(u%2))*(b!=0)
    return np.where(u<0,-1,(-u+(a+b)//2+1)%L).T,a.T

@lru_cache(10)
def dist(L):
    """K4 quotient by even vertex translations. Coordinates are the
    first three tree parities and the three fundamental cycle residues."""
    assert L%2==0
    d=np.full((2,2,2,L,L,L),255,np.uint8);d[0,0,0,0,0,0]=0
    wave=d==0;k=0
    for k in range(1,4*L):
        b=np.zeros_like(wave)
        for j in range(6):
            z=tuple([int(t==j)for t in range(3)]+list(G[:,j]))
            for r in (1,-1):b|=np.roll(wave,tuple(r*i for i in z),tuple(range(6)))
        wave=b&(d==255)
        if not wave.any():break
        d[wave]=k
    assert d.max()<255
    return d
def roll(D,v):
    p=tuple(list(v[:3])+list(G@v))
    return np.roll(D,tuple(-int(x)for x in p),tuple(range(6)))
def pulses(half):
    """half[i] is the one unsplit edge neighbour or i for inactive node."""
    Bh=np.zeros((4,4),int)
    for i,j in enumerate(half):
        if i!=j:
            a,b=sorted(set(range(4))-{i,j})
            Bh[i,a],Bh[i,b]=1,-1
    V=np.array([[t[j]*(1-Bh[j,i])-t[i]*(1-Bh[i,j])for i,j in P]for t in it.product(range(2),repeat=4)])
    return Bh,V
def patterns():
    def move(h,p):return tuple(p[h[p.index(i)]] for i in range(4))
    for h in it.product(range(4),repeat=4):
        if h==min(move(h,p)for p in it.permutations(range(4))):yield h
@lru_cache(50)
def score0(L):
    assert L%4==0
    D=dist(L);H=L//2
    return np.minimum(4+D,8+2*np.minimum.reduce([np.roll(D,tuple(H*i for i in p),axis=(3,4,5))for p in it.product(range(2),repeat=3)if any(p)]))
@lru_cache(6)
def maskdist(L):
    from antipode import metric
    d=metric(L)
    return np.minimum.reduce([np.roll(d,tuple(x*L//2 for x in row),axis=(0,1,2))for row in it.product(range(2),repeat=3)if any(row)])
def antipodal(B,L):
    assert L%4==2
    # A half interval beginning at t has image of length H - b*(-1)^t
    # and midpoint t + u - b/2 + H/2. Odd midpoint differences have
    # minimum unit cost. Two split transports from the same row have
    # opposite output parities, so even cost at most max(2, separation).
    d=maskdist(L);base=0
    for k,(i,j)in enumerate(P):
        b,c=B[i,j],B[j,i]
        charge=int(abs(b)+abs(c))
        base+=charge
        # 2*w + b-c +2*cut + L*mask. The first charge units allow
        # contributions in {-charge, -charge+2, ..., charge}.
        delta=[int((b-c-q)//2) for q in range(-charge,charge+1,2)]
        d=np.minimum.reduce([np.roll(d,tuple(-q*G[:,k]),axis=(0,1,2)) for q in delta])
    return 8+base+2*d
def score(B,L):
    assert B.shape==(4,4)
    v=np.array([[t[j]*(1-B[j,i])-t[i]*(1-B[i,j])for i,j in P]for t in it.product(range(2),repeat=4)])
    d=score0(L)if L%4==0 else 4+dist(L)
    t=np.minimum.reduce([roll(d,r) for r in v])
    if L%4==2:t=np.minimum(t,antipodal(B,L)[None,None,None])
    return t
def profile(L,g):
    W=np.indices(dist(L).shape)
    for h in patterns():
        B,_=pulses(h)
        T=score(B,L)
        for f,(i,j) in enumerate(P):
            if not(B[i,j]and B[j,i]):continue
            z=W[f] if f<3 else (W[f]+W[i-1]+W[j-1])%2
            T[z==0]=0
        print(''.join(map(str,h)),T.max(),np.sum(T>=g),np.sum(T>=g-1),flush=True)
if __name__=='__main__':
    profile(*map(int,sys.argv[1:]))
