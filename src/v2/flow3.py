"""Classify ternary circulations on a cubic projection.
Signs -1,0,+1 encode one backward, no, or one forward pulse per
three input sites. At every vertex the three signs add to zero mod 3.
A nonzero circulation has two or three active incidences at each
touched vertex. Their phases are fixed up to an origin and an
orientation at each saturated vertex. Inactive incidences supply a
residual phase for each edge outside an anchored forest.
"""
from colour_search import *
from stagger_solve import autos
import json

def circulation_basis(s):
    M=base(s);edges,unused=edge_ids(M)
    others=[j for j in range(3*s)if j not in unused]
    R=np.zeros((2*s,3*s),int)
    for j,(u,v)in enumerate(edges):
        R[u,j]=R[s+v,j]=1
    T=np.zeros((3*s,len(unused)),int)
    T[unused]=np.eye(s+1,dtype=int)
    T[others]=-np.rint(np.linalg.solve(R[:-1,others],R[:-1,unused])).astype(int)
    assert not (R@T).any()
    return edges,T
@lru_cache(2)
def records(s):
    E,H=circulation_basis(s);indices=np.arange(3**(s+1))
    powers=3**np.arange(s+1)
    field=indices[:,None]//powers%3
    A=autos(s);cover=np.zeros(len(indices),bool);out=[]
    free=edge_ids(base(s))[1]
    for i in indices[1:]:
        if cover[i]:continue
        F=H@field[i]%3
        V=F[A[:,free]]
        ix=np.unique(np.r_[V@powers,((-V)%3)@powers])
        assert not cover[ix].any()
        cover[ix]=True
        x=np.zeros((s,s),int)
        x[tuple(np.array(E).T)]=(F+1)%3-1
        out.append((x,len(ix)))
    assert cover.sum()==len(indices)-1
    return out

def frame(F):
    s=len(F);M=base(s)
    n=np.r_[np.abs(F).sum(1),np.abs(F).sum(0)]
    assert set(n)<={0,2,3}
    full=np.flatnonzero(n==3)
    sign=[]
    for T in (F,F.T):
        a=np.zeros_like(T)
        for i,r in enumerate(T):
            if np.count_nonzero(r)==3:a[i,r!=0]=[0,1,2]
        sign.append(a)
    tag=[0 if t else j+1 for j,t in enumerate(n)];free=[]
    for i,j in np.argwhere((F==0)&(M>0)):
        a,b=tag[i],tag[s+j]
        if a==b:free.append([int(i),int(j)])
        else:tag=[a if z==b else z for z in tag]
    assert 2*len(free)+len(full)==2*s and len(set(tag))==1
    return full,free,sign[0],sign[1].T

def options(F,ids):
    full,free,outp,inp=frame(F);s=len(F)
    rules=np.ones((len(ids),2*s),int)
    rules[:,full]=1-2*((ids[:,None]>>np.arange(len(full)))&1)
    c=rules[:,None,s:]*inp%3
    # a negative input mark contributes a shift at dual coordinate 1-d.
    y=rules[:,:s,None]*outp%3
    u=(1*(F<0)-c-y)%3
    if free:
        a,b=np.array(free).T
        u[:,a,b]=(ids[:,None]>>len(full))//(3**np.arange(len(free)))%3
    return u,c,y
def profiles(s):
    groups=Counter();n=Counter()
    for f,a in records(s):
        full,free,r,c=frame(f)
        groups[len(full)]+=1
        n[len(full)]+=(2**len(full))*3**len(free)
    print(s,len(records(s)),groups,n,sum(n.values()),flush=True)
if __name__=='__main__':
    for s in (7,10):profiles(s)
