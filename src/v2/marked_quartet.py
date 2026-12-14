"""Nonuniform Fano and Desargues lifts with a moving matching.
Phase data at the two ends of an incidence can be chosen independently.
For three equally frequent colours fix the phase of the first socket at
each vertex and encode its cyclic orientation by one bit. The untwisted
coordinates live on Z_(L/3) and still admit a tree gauge.
"""
from stagger_search import *
from bound_classes import mats
from itertools import product
from pathlib import Path
from functools import lru_cache
from statistics import median
B=OUT/'search/threecolour'
@lru_cache(3)
def distances(L,T):
    assert L%T==0
    d=np.full((T,)*3+(L,)*3,255,np.uint8);d[(0,)*6]=0
    wave=d==0
    for k in range(1,5*L):
        b=np.zeros_like(wave)
        for e in range(6):
            v=tuple([int(j==e)for j in range(3)]+list(G[:,e]))
            for f in (1,-1):b|=np.roll(wave,tuple(f*t for t in v),tuple(range(6)))
        wave=b&(d==255)
        if not wave.any():break
        d[wave]=k
    assert d.max()<255
    # One-site and (if compatible) complementary antipodal tests.
    a=d+4
    if L%(2*T)==0:
        for q in product((0,L//2),repeat=3):
            if any(q):np.minimum(a,8+2*np.roll(d,q,(3,4,5)),out=a)
    return a

def localbits(M,edges):
    # column phase index on every incidence, normalized by the row order
    ids=np.cumsum(M,axis=0)-1
    C=np.array([[ids[e]for e in terms]for terms in edges])
    vertices=np.array(P)
    return C,vertices

def word(orient):
    return np.array([1 if not (orient>>j)&1 else -1 for j in range(4)])

def angular(T,C,c):
    return C*word(c)[np.array(P)]%T

def costs(L,C,c):
    T=3;H=L//T
    # For each of 2^6 signs of the output phase difference (without
    # quotienting by a difference convention) and each Z_H^3 voltage.
    a=angular(T,C,c)
    y=np.array(list(product((1,-1),repeat=6)))
    u=y-a[:,1]+a[:,0]
    t=np.array(list(product(range(T),repeat=4)))[:,np.array(P)]
    f=t+(t==a);v=f[:,:,1]-f[:,:,0]
    # Quotient each word by translations which are multiples of three.
    D=distances(L,T)
    orbit=np.indices((H,)*3).reshape(3,-1).T*T
    R=np.full((64,len(orbit)),255,np.uint8)
    for delta in v:
        q=u+delta
        W=(q@G.T)[:,None,:]+orbit[None,:,:]
        value=D[tuple(q[:,:3].T[:,:,None]%T)+tuple((W%L).transpose(2,0,1))]
        np.minimum(R,value,out=R)
    return R.reshape((64,H,H,H))

@lru_cache(256)
def cost0(L,c):
    # canonical neighbour ordering at each of four vertices
    C=np.array([[b-1,a]for a,b in P])
    return costs(L,C,c)
def selfcheck(L):
    t=time.monotonic()
    R=np.array([cost0(L,i)for i in range(16)])
    print('local',L,'max',R.max(),'profiles',Counter(R.max((2,3,4)).ravel().tolist()),'entries',Counter(R.ravel().tolist()),round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':
    for k in sys.argv[1:]:selfcheck(int(k))
