"""An edge-deleted Fano factor for edge switching and pendant products."""
from codes import *
from bases import edge_ids,kernel
from quartet_forms import get
from antipode import table
from itertools import combinations,product
from functools import lru_cache
import networkx as nx
@lru_cache(None)
def piece():
    a=np.eye(7,dtype=np.uint8);p,q=get(7)
    a[p,np.arange(7)]=1;a[q,np.arange(7)]=1;a[0,0]=0
    E,V=edge_ids(a);assert len(E)==20 and len(V)==7
    edge=np.zeros((7,7,7),int)
    for j,i in enumerate(V):edge[tuple(E[i])][j]=1
    M=[]
    for h,u in ((a,edge),(a.T,edge.transpose(1,0,2))):
        for w in kernel(h):
            assert not w&1 and w.bit_count()==4
            f=[i for i in range(7) if w>>i&1];v=[]
            for i,j in combinations(f,2):
                r,=np.flatnonzero(h[:,i]*h[:,j])
                v.append(u[r,j]-u[r,i])
            b,c,d,e,g,t=v
            M.append([e+b-c,g+b-d,t+c-d])
    M=np.array(M)
    assert M.shape==(6,3,7)
    group=[];G=nx.Graph((i,j+7)for i,j in E)
    tags=[(i,j+7) for i,j in E]
    for perm in nx.isomorphism.GraphMatcher(G,G).isomorphisms_iter():
        Q=[edge[min(perm[i],perm[j]),max(perm[i],perm[j])-7] for i,j in tags]
        T=[None]*14;T[0]=np.zeros(7,int)
        for _ in range(14):
            for i,(r,c) in enumerate(tags):
                if i in V:continue
                if T[r] is not None:T[c]=T[r]-Q[i]
                elif T[c] is not None:T[r]=T[c]+Q[i]
        reduced=np.array([u+T[c]-T[r] for u,(r,c) in zip(Q,tags)])
        assert all(not reduced[j].any() for j in range(20) if j not in V)
        group.extend([reduced[V],-reduced[V]])
    group=np.unique(group,axis=0)
    R=[]
    for row in M.reshape(-1,7):
        if np.linalg.matrix_rank(R+[row])>len(R):R.append(row)
    P=np.rint(np.linalg.inv(R)).astype(int)
    assert np.array_equal(P@R,np.eye(7))
    H=M@P
    last=[1+np.where(g.any(0))[0].max() for g in H]
    assert np.array_equal(H[0],np.eye(7,dtype=int)[:3])
    return E,V,P,H,last,np.array(R)@group@P
def instance(L,h):
    E,V,P,*_=piece()
    u=np.zeros(len(E),int);u[V]=P@h%L
    return dict(family='cycle',a=7,b=7,L=L,edges=[[0,0,0]]+[[i,j,int(t)]for (i,j),t in zip(E,u)])
def gates():
    E,V,P,H,last,aut=piece()
    print('last',last,'action',len(aut),'height',np.max(np.sum(abs(aut),axis=2)))
    for L in range(12,16):
        T=table(L)
        print(L,np.sum(T>=L),L**7*((T>=L).mean()**6),flush=True)
if __name__=='__main__':gates()
def replay(L,g=None):
    if g is None:g=L
    E,V,P,H,last,aut=piece();T=table(L)
    u=np.argwhere(T>=g)
    u=u[u[:,0]<=L//2]
    for r in sorted(set(last)-{3}):
        if not len(u):return []
        extra=r-u.shape[1];add=np.indices((L,)*extra).reshape(extra,-1).T
        F=H[np.array(last)==r,:,:r].reshape(-1,r)
        x=np.column_stack([np.repeat(u,len(add),0),np.tile(add,(len(u),1))])
        w=(x@F.T%L).reshape(len(x),-1,3)
        u=x[(T[tuple(w.transpose(2,0,1))]>=g).all(1)]
    for g in aut:
        v=u@g.T%L
        ix=np.argmax(u!=v,axis=1);h=np.arange(len(u));u=u[u[h,ix]<=v[h,ix]]
    return u.tolist()
def library(save=False):
    counts={}
    for L in range(13,16):
        u=replay(L);print(L,len(u),flush=True);counts[str(L)]=u
    f=OUT/'search/fano_parts.json'
    if save:put(f,counts)
    else:assert read(f)==counts
    return counts
