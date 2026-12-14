"""Transport signed pulse patterns into the canonical tree and chord coordinates.
A K4 projection is a test expressed in the integer voltage variables of the
original Fano or Desargues graph. The transformed variables are still integral.
"""
import transport_blocks as tb,flow3 as ff,flow_read as fr
from stagger import P,G
from stagger_search import tests,base
from bound_classes import mats
from quartet_forms import forms,get
from functools import lru_cache
from itertools import product
import numpy as np
import time,sys
P0=np.array(P);ORDER=np.argsort(P0.ravel(),kind='stable').reshape(4,3)
# The ordered star of each vertex is sorted by neighbour index.
assert all([P[j//2][1-j%2]for j in q]==tb.neighbours(i) for i,q in enumerate(ORDER))
NUM=len(tb.profiles())
@lru_cache(None)
def mapcases():
    return {key:i for i,(key,n,v)in enumerate(tb.cases())}
@lru_cache(None)
def orbit(key):
    rep,p,r=tb.canonical(key)
    case=mapcases()[rep];sign=1-2*r
    extra=[tb.maprow(key[p[i]],p,r,i)[1]*sign for i in range(4)]
    select=[]
    Z=np.zeros((6,3),int);Z[3:]=np.eye(3,dtype=int)
    C=np.empty((6,3),int)
    for t,(i,j)in enumerate(P):
        a,b=p[i],p[j];e=P.index((min(a,b),max(a,b)))
        C[t]=sign*(1 if a<b else -1)*Z[e]
        select.extend([2*e+int(b<a),2*e+int(a<b)])
    H=G@C;assert abs(round(np.linalg.det(H)))==1
    return case,list(p),sign,extra,select,tb.GROUP.index(p)*2+r,H

@lru_cache(None)
def star_lookup():
    tab=np.full((3,)*6+(2,),-1,np.int16)
    for z in product(range(3),repeat=6):
        eps=np.asarray(z[:3])-1;c=np.asarray(z[3:])
        t=np.arange(4)
        a=np.diff(t+eps[:,None]*(t%3==c[:,None]),axis=1)
        if not (a.sum(0)==3).all():continue
        key,k=tb.shifts(tuple(map(tuple,a.tolist())))
        tab[z]=tb.profiles().index(key),k
    return tab
@lru_cache(None)
def transforms():
    # Signed permutations of the K4 act linearly on its cohomology.
    Z=np.eye(6,dtype=int)[:,3:]
    a=[]
    for p in tb.GROUP:
        C=np.asarray([(1 if p[i]<p[j]else-1)*Z[P.index(tuple(sorted((p[i],p[j]))))]for i,j in P])
        a.extend([G@C,-G@C])
    return np.array(a)

@lru_cache(6)
def displacements(H):
    grid=np.indices((H,)*3).reshape(3,-1)
    return ((transforms()@grid)%H).astype(np.int16)
@lru_cache(6)
def edges_for(s):
    ans=[]
    for side,edges in tests(base(s)):
        q=np.asarray(edges)
        if side:q=q[:,:,::-1]
        ix,iy=q.reshape(-1,2).T
        ans.append((side,ix,iy))
    return ans

def canonical(F,u,c,y,edge):
    side,ix,iy=edge
    E=F[ix,iy]
    t=(y if side else c)[:,ix,iy];v=u[:,ix,iy]
    s=t.shape[0]
    prof=star_lookup()[tuple((E[ORDER]+1).T)+tuple(t[:,ORDER].transpose(2,0,1))]
    assert prof.shape==(s,4,2)and (prof>=0).all()
    a,b,d,e=prof[:,:,0].T.astype(np.int32)
    r=((a*NUM+b)*NUM+d)*NUM+e
    ids,rev=np.unique(r,return_inverse=True)
    Q=[orbit((int(j//(NUM**3)),int(j//(NUM*NUM)%NUM),int(j//NUM%NUM),int(j%NUM)))for j in ids]
    cases,p,sign,extra,select,pi,matrix=[np.asarray(w)[rev]for w in zip(*Q)]
    assert np.array_equal(matrix,transforms()[pi])
    row=np.arange(s)[:,None]
    t0=prof[:,:,1][row,p]+extra
    # Effective source offset in each canonical star is its original
    # normalization plus the signed rotation in the permuted frame.
    z=t0[:,P0.ravel()]
    offset=sign[:,None]*(z+v[row,select]+E[select]*(z%3==t[row,select]))
    w=offset[:,1::2]-offset[:,::2]
    tree=w[:,:3]%3
    chord=w@G.T-tree@G[:,:3].T
    return cases,pi,tree,chord

def table(L,A,lookup,coord):
    H=L//3
    classes,pi,t,z=coord
    rows=lookup[classes]
    arr=np.zeros((len(pi),H**3),bool)
    q=np.nonzero(rows)[0]
    if not len(q):return arr.reshape(-1,H,H,H)
    r=t[q]@np.array([9,3,1])
    x,y,w=((z[q,:,None]+3*displacements(H)[pi[q]])%L).transpose(1,0,2)
    arr[q]=A[rows[q,None],r[:,None],x,y,w]
    return arr.reshape(-1,H,H,H)

def field(s,F,id0,word):
    u,c,y=ff.options(F,np.asarray([id0],int));u=u[0]
    a,b=get(s)
    for t,x in zip(forms(s)[0],word):
        j=t%s;i=(b if t>=s else a)[j];u[i,j]+=3*x
    return u,c[0],y[0]

def construct(s,L,F,id0,word):
    u,c,y=field(s,F,id0,word)
    m=L*s;B=np.eye(m,dtype=np.uint8)
    j=np.arange(m);B[j//L*L+(j+1)%L,j]=1
    A=np.zeros_like(B);C=np.zeros_like(B)
    t=np.arange(L+1)
    for i,j in np.argwhere(base(s)):
        f=t+u[i,j]+F[i,j]*(t%3==c[i,j]);dz=np.diff(f)
        assert dz.min()>=0 and dz.max()<=2
        A[i*L+f[:-1]%L,j*L+t[:-1]]=1
        C[i*L+(f[0]+t[:-1])%L,j*L+np.repeat(t[:-1],dz)]=1
        dual=t[:-1]+u[i,j]+F[i,j]*(t[:-1]%3==y[i,j])
        assert C[i*L+(-t[:-1])%L,j*L+(-dual)%L].all()
    X=np.hstack((A,B));Z=np.hstack((B.T,C.T))
    assert (X.sum(1)==5).all() and (Z.sum(1)==5).all() and (X.sum(0)+Z.sum(0)==5).all()
    assert not (X@Z.T%2).any()
    return X,Z

def check(s=7,L=18,count=4):
    # Compare with the unreduced quotient metric for each star and cochain.
    from marked_quartet import distances
    t0=time.monotonic();rng=np.random.default_rng(83013)
    D=distances(L,3)
    pos=np.asarray(list(product(range(3),repeat=4)))[:,P0].reshape(-1,12)
    Flist=ff.records(s);E=edges_for(s);g=forms(s)[1]
    def costs(v):
        return D[tuple((v[:,:3]%3).T)+tuple((v@G.T%L).T)]
    for rr in range(count):
        F=Flist[int(rng.integers(len(Flist)))][0];full,free,*_=ff.frame(F)
        idx=int(rng.integers((2**len(full))*3**len(free)))
        u,c,y=ff.options(F,np.array([idx]))
        w=rng.integers(0,L//3,s+1)
        construct(s,L,F,idx,w)
        u1,c1,y1=field(s,F,idx,w)
        for j,e in enumerate(E):
            side,x,z=e
            f=pos+u1[x,z]+F[x,z]*(pos%3==(y1 if side else c1)[x,z])
            raw=costs(f[:,1::2]-f[:,::2])
            a,pi,tree,chord=canonical(F,u,c,y,e)
            key=tb.cases()[int(a[0])][0]
            back=np.array([tb.profiles()[i]for i in key]).reshape(-1,3)[np.argsort(ORDER.ravel())]
            curve=np.cumsum(np.c_[np.zeros(12,int),back],axis=1)
            new=curve[np.arange(12),pos]
            w1=chord[0]+3*transforms()[pi[0]]@g[j]@w
            cmp=costs(new[:,1::2]-new[:,::2]+np.r_[tree[0],w1])
            assert np.array_equal(np.sort(raw),np.sort(cmp)),(j,raw,cmp)
    print('PASS transport coordinate changes',s,L,count,len(E)*count,round(time.monotonic()-t0,3),flush=True)
if __name__=='__main__':
    check(7,18,36);check(7,21,7);check(10,21,18)
