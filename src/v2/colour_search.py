"""Cyclic orientations on each vertex of a cubic incidence configuration."""
from marked_quartet import *
from itertools import combinations
from functools import lru_cache
import networkx as nx
@lru_cache(8)
def representatives(s):
    M=base(s);E,_=edge_ids(M)
    graph=nx.Graph([(i,s+j)for i,j in E]);actions=[]
    for f in nx.isomorphism.GraphMatcher(graph,graph).isomorphisms_iter():
        # The dual reverses both cyclic coordinates to retain the forward mark.
        b=int(f[0]>=s)
        flip=0
        for i in range(2*s):
            ys=[f[j] for j in sorted(graph[i])]
            odd=sum(int(a>z)for a,z in combinations(ys,2))&1
            flip|=(odd^b)<<i
        actions.append([flip]+[f[j]for j in range(2*s)])
    F=np.array(actions,dtype=np.int64)
    def part(w,offset):
        mask=(((np.arange(1<<s)[:,None,None]<<offset)>>F[None,:,1:])&1)
        return mask@(1<<np.arange(2*s))
    lo,hi=part(s,0),part(s,s)
    covered=np.zeros(1<<(2*s),bool);keep=[]
    for j in range(len(covered)):
        if covered[j]:continue
        b=(lo[j%(1<<s)]^hi[j>>s]^F[:,0])
        assert b.min()==j and not covered[b].any()
        covered[b]=True;keep.append(j)
    return np.array(keep,dtype=np.int64)

def inputs(s,signs):
    M=base(s)
    z=1-2*((signs[:,None]>>np.arange(2*s))&1)
    c=(M.cumsum(0)-1)*z[:,None,s:]%3 # input colour
    d=(M.cumsum(1)-1)*z[:,:s,None]%3 # output colour
    return c,d

def project(s,L,signs):
    M=base(s);c,d=inputs(s,signs)
    for k,edges in tests(M):
        ix=np.array(edges)
        if k:ix=ix[:,:,::-1]
        x,y=ix.transpose(2,0,1)
        u=(d-c)[:,x,y]
        a=(-d if k else c)[:,x,y]
        phase=np.array([a[:,list(P).index((min(i,j),max(i,j))),int(j<i)]for i in range(4)for j in range(4)if i!=j]).T.reshape(len(a),4,3)
        off=phase[:,:,0]
        canon=(phase-off[:,:,None])%3
        assert (np.sort(canon,axis=2)==[0,1,2]).all()
        code=(canon[:,:,1]-1)@(1<<np.arange(4))
        delta=off[:,np.array(P)]
        const=(u+delta+(a-delta)%3)
        difference=const[:,:,1]-const[:,:,0]
        assert not (difference%3==0).any()
        eps=(difference%3==2)
        extra=(difference-1+2*eps.astype(int))//3
        field=eps@(1<<np.arange(5,-1,-1))
        yield code,field,extra@G.T

@lru_cache(maxsize=3)
def tables(L):return np.asarray([cost0(L,c)for c in range(16)])
def restrictions(s,L,g,signs):
    H=L//3;A=tables(L)
    iv,h,last=mats(s)
    for j,(c,k,z) in enumerate(project(s,L,signs)):
        Q=A[c,k]
        r=np.indices((H,H,H),dtype=np.int16)[:,None]+z.T[:,:,None,None,None]
        vals=Q[(np.arange(len(c))[:,None,None,None],)+tuple(r%H)]>=g
        yield vals,h[j],last[j]

def complete(s,L,g,signs,cap=1800000):
    H=L//3;assert 3*H==L
    tabs=list(restrictions(s,L,g,signs));iv,_,_=mats(s)
    placements=np.arange(len(signs),dtype=np.int32)[:,None];visits=[]
    for j in range(s+2):
        visits.append(len(placements));probes=[]
        for A,m,idx in tabs:
            if j>idx:continue
            for z in m[:,j:idx].T:
                if not z.any():continue
                p=1
                while p<H:
                    A=A|np.roll(A,tuple(p*z),(1,2,3));p*=2
            if A.all():continue
            probes.append((A.mean(),A,m[:,:j]))
        for _,A,m in sorted(probes,key=lambda v:v[0]):
            placements=placements[A[(placements[:,0],)+tuple(m@placements[:,1:].T%H)]]
            if not len(placements):break
        if j==s+1 or not len(placements):break
        if len(placements)*H>cap:raise OverflowError(visits)
        placements=np.column_stack((np.repeat(placements,H,axis=0),np.tile(np.arange(H,dtype=np.int32),len(placements))))
    if len(placements):
        placements[:,1:]=placements[:,1:]@iv.T%H
        placements[:,0]=signs[placements[:,0]]
    return placements.tolist(),visits

def search(s,L,g,group=256,save=False):
    t=time.monotonic();R=representatives(s)
    print('orientations',s,L,g,len(R),flush=True)
    visits=np.zeros(s+2,np.int64);kept=[]
    for j in range(0,len(R),group):
        r,v=complete(s,L,g,R[j:j+group])
        visits[:len(v)]+=v;kept.extend(r)
    print('retained',s,L,g,len(kept),visits.tolist(),round(time.monotonic()-t,2),flush=True)
    o={'s':s,'L':L,'g':g,'visits':visits.tolist(),'hits':kept,'signs':R.tolist()}
    B.mkdir(exist_ok=True)
    f=B/f'{s}_{L}_{g}.json'
    if save:put(f,o)
    else:assert read(f)==o
    return o
def fields(s,L,record):
    root=record[0];c,d=inputs(s,np.array([root]));M=base(s)
    u=(d-c)[0];p,q=get(s)
    assert len(record)==s+2
    for t,x in zip(forms(s)[0],record[1:]):
        j=t%s;i=(q if t>=s else p)[j];u[i,j]+=3*x
    return np.where(M>0,u%L,-1),np.where(M>0,c[0],-1)
def parameters(s,L,record):
    u,c=fields(s,L,record)
    A=np.zeros((s*L,s*L),np.uint8);M=np.zeros_like(A)
    w=np.arange(L)
    for i,j in np.argwhere(u>=0):
        a=i*L+(w+u[i,j])%L;b=j*L+w
        A[a,b]=1;M[a,b]=w%3==c[i,j]
    assert (M.sum(0)==1).all()and(M.sum(1)==1).all()
    B=np.kron(np.eye(s,dtype=np.uint8),np.eye(L,dtype=np.uint8)^np.roll(np.eye(L,dtype=np.uint8),1,axis=0))
    X=np.hstack((A^(B@M%2),B))
    Z=np.hstack((B.T,A.T^(B.T@M.T%2)))
    assert (X.sum(1)==5).all()and(Z.sum(1)==5).all()and(X.sum(0)+Z.sum(0)==5).all()
    assert not (X@Z.T%2).any()
    return X,Z
if __name__=='__main__':
    for key in sys.argv[1:]:
        a=list(map(int,key.split('_')))
        search(*a,save=True)
