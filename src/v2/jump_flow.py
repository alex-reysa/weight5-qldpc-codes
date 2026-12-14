"""Nonnegative, degree-one period-three maps with increments up to three.
Transform the local cost table to the tree gauge of each projected K4.
A passing assignment remains only a sieve result until two exact solves.
"""
from flow_solve import *
from flow_map import orbit,P0,ORDER,G,NUM,transforms,forms,get
from collections import defaultdict
import networkx as nx

# The four possible cyclic classes of a side have a convenient integral
# representative f(t)=t+u+delta(t). Class 2 is a plateau with a length-3 step.
def diff(kind,c,t):
    return np.where(kind==2,-((t-c)%3),kind*(t%3==c))
def extend(F):
    n=len(F)
    Q=np.argwhere((F==0)&(base(n)>0))
    parts=list(nx.connected_components(nx.Graph([(int(i),int(j+n))for i,j in Q])))
    for z in range(1,1<<len(parts)):
        H=F.copy();h=set().union(*(v for j,v in enumerate(parts)if z>>j&1))
        for i,j in Q:
            if i in h:H[i,j]=2
        yield H
def frame(F):
    s=len(F);M=base(s)
    saturated=[];pos=[];acted=np.zeros(2*s,bool)
    for t,A in enumerate((F,F.T)):
        y=np.zeros((s,s),int)
        for i,row in enumerate(A):
            q=row[row!=0];u=i+s*t
            if len(q)==0:continue
            acted[u]=True
            if len(q)==3 and len(set(q))==1:
                y[i,row!=0]=np.arange(3);saturated.append(u)
            elif len(q)==2:
                assert set(q)=={-1,1}
            else:
                assert sorted(q)==[-1,1,2]
                y[i,row==1]=2
        pos.append(y)
    tag=[0 if v else j+1 for j,v in enumerate(acted)];free=[]
    for i,j in np.argwhere((M>0)&(F==0)):
        a,b=tag[i],tag[s+j]
        if a==b:free.append((int(i),int(j)))
        else:tag=[a if z==b else z for z in tag]
    assert len(set(tag))==1
    return saturated,free,pos[0],pos[1].T
def parameters(n):
    j=0
    for f in [np.zeros((n,n),int)]+[y for y,c in ff.records(n)]:
        for a in extend(f):
            b,d,*_=frame(a)
            yield j,a,(1<<len(b))*3**len(d)
            j+=1
def options(F,ids):
    full,free,outp,inp=frame(F);s=len(F)
    rules=np.ones((len(ids),2*s),int)
    rules[:,full]=1-2*((ids[:,None]>>np.arange(len(full)))&1)
    c=rules[:,None,s:]*inp%3
    y=rules[:,:s,None]*outp%3
    u=(1*((F<0)|(F==2))-c-y)%3
    if free:
        a,b=np.array(free).T
        u[:,a,b]=(ids[:,None]>>len(full))//(3**np.arange(len(free)))%3
    return u,c,y
@lru_cache(None)
def stars():
    r=np.arange(4)
    x=np.full((12,12,12,2),-1,np.int16)
    for v in product(range(12),repeat=3):
        a=np.array(v)
        m=np.diff(r+diff(a[:,None]//3-1,a[:,None]%3,r),axis=1)
        if not (m.sum(0)==3).all():continue
        key,k=tb.shifts(tuple(map(tuple,m.tolist())))
        x[v]=tb.profiles().index(key),k
    return x
def canonical(F,u,c,y,edge):
    side,ix,iy=edge
    E=F[ix,iy];t=(y if side else c)[:,ix,iy];v=u[:,ix,iy];s=len(v)
    e=((1+E)*3+t)[:,ORDER].transpose(2,0,1)
    prof=stars()[tuple(e)]
    assert prof.shape==(s,4,2)and (prof>=0).all()
    a,b,d,h=prof[:,:,0].T.astype(np.int32)
    r=((a*NUM+b)*NUM+d)*NUM+h
    ids,rev=np.unique(r,return_inverse=True)
    Q=[orbit((int(j//(NUM**3)),int(j//(NUM*NUM)%NUM),int(j//NUM%NUM),int(j%NUM)))for j in ids]
    cases,p,sign,extra,select,pi,matrix=[np.asarray(w)[rev]for w in zip(*Q)]
    assert np.array_equal(matrix,transforms()[pi])
    row=np.arange(s)[:,None]
    z=(prof[:,:,1][row,p]+extra)[:,P0.ravel()]
    offset=sign[:,None]*(z+v[row,select]+diff(E[select],t[row,select],z))
    w=offset[:,1::2]-offset[:,::2];tree=w[:,:3]%3
    chord=w@G.T-tree@G[:,:3].T
    return cases,pi,tree,chord
def field(s,F,id0,word):
    u,c,y=options(F,np.asarray([id0],int));u=u[0]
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
        f=t+u[i,j]+diff(F[i,j],c[i,j],t);dz=np.diff(f)
        assert dz.min()>=0 and dz.max()<=3
        A[i*L+f[:-1]%L,j*L+t[:-1]]=1
        C[i*L+(f[0]+t[:-1])%L,j*L+np.repeat(t[:-1],dz)]=1
        v=t[:-1];dual=v+u[i,j]+diff(F[i,j],y[i,j],v)
        assert C[i*L+(-v)%L,j*L+(-dual)%L].all()
    X=np.hstack((A,B));Z=np.hstack((B.T,C.T))
    assert (X.sum(1)==5).all() and (Z.sum(1)==5).all() and (X.sum(0)+Z.sum(0)==5).all()
    assert not (X@Z.T%2).any()
    return X,Z

def check(s=7,L=18,count=38):
    from marked_quartet import distances
    rng=np.random.default_rng(59204)
    D=distances(L,3)
    pos=np.asarray(list(product(range(3),repeat=4)))[:,P0].reshape(-1,12)
    allq=list(parameters(s));E=edges_for(s);g=forms(s)[1]
    def costs(v):
        return D[tuple((v[:,:3]%3).T)+tuple((v@G.T%L).T)]
    for j0 in rng.integers(len(allq),size=count):
        j0,F,num=allq[j0];idx=int(rng.integers(num))
        w=rng.integers(0,L//3,s+1)
        u,c,y=options(F,np.asarray([idx]))
        construct(s,L,F,idx,w)
        u1,c1,y1=field(s,F,idx,w)
        for j,e in enumerate(E):
            side,x,z=e
            f=pos+u1[x,z]+diff(F[x,z],(y1 if side else c1)[x,z],pos)
            raw=costs(f[:,1::2]-f[:,::2])
            a,pi,tree,chord=canonical(F,u,c,y,e)
            key=tb.cases()[int(a[0])][0]
            back=np.array([tb.profiles()[i]for i in key]).reshape(-1,3)[np.argsort(ORDER.ravel())]
            curve=np.cumsum(np.c_[np.zeros(12,int),back],axis=1)
            new=curve[np.arange(12),pos]
            w1=chord[0]+3*transforms()[pi[0]]@g[j]@w
            cmp=costs(new[:,1::2]-new[:,::2]+np.r_[tree[0],w1])
            assert np.array_equal(np.sort(raw),np.sort(cmp)),(j,raw,cmp)
    print('PASS plateau transports',s,L,len(allq),sum(q[2]for q in allq),count*len(E),flush=True)
if __name__=='__main__':
    check(7,18);check(7,21)
