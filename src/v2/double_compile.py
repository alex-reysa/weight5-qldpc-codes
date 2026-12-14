"""Make integer tables and cycle-coordinate actions for parallel-pair screens."""
from double import *
import itertools as it
import networkx as nx
from completions import gauge,reorder
from functools import lru_cache
from pathlib import Path
import json
@lru_cache(None)
def action_group(key):
    m=base(json.load(open(OUT/'projections.json'))[key]);n=m.shape[0];assert m.shape==(n,n)
    edges,ids=edge_ids(m);k=len(ids);G=nx.Graph()
    E=[(u,n+v) for u,v in edges];G.add_edges_from(E)
    F=np.eye(len(E),dtype=int)[:,ids]
    def regauge(A):
        h=[None]*(2*n);h[0]=np.zeros(k,int)
        for _ in range(2*n):
            for i,(u,v) in enumerate(E):
                if i in ids:continue
                if h[u] is None and h[v] is not None:h[u]=h[v]+A[i]
                if h[v] is None and h[u] is not None:h[v]=h[u]-A[i]
        assert all(t is not None for t in h)
        Z=np.array([a+h[v]-h[u] for a,(u,v) in zip(A,E)])
        assert not any(t.any() for i,t in enumerate(Z) if i not in ids)
        return Z[ids]
    mats=[]
    for p in nx.isomorphism.GraphMatcher(G,G).isomorphisms_iter():
        h=np.array([F[E.index(tuple(sorted((p[u],p[v]))))] for u,v in E])
        B=regauge(h);assert abs(round(np.linalg.det(B)))==1
        mats.extend([B,-B])
    return np.unique(mats,axis=0)
@lru_cache(None)
def layout(key):
    all4=list(pkg(key));n=all4[0][-1].shape[1]
    assert len(all4)==6
    j0={'a6_5':[0,5,1,4,2,3],'a9_28':[0,3,1,4,2,5],'a8_4':[0,1,2,3,4,5]}[key]
    vals=[all4[i] for i in j0]
    Ms=[v[-1] for v in vals];mat=[];counts=[]
    for a in [*Ms,np.eye(n,dtype=int)]:
        for row in a:
            if np.linalg.matrix_rank(mat+[row])>len(mat):mat.append(row)
        counts.append(len(mat))
    A=np.array(mat,dtype=int);R=np.rint(np.linalg.inv(A)).astype(int)
    assert np.array_equal(A@R,np.eye(n))
    U=np.array(Ms)@R
    assert np.array_equal(U[0],np.eye(n)[:3])
    F=action_group(key)
    auto=A@F@R
    gs=[v[1] for v in vals];assert len(set(gs))==1
    allowed=[sum(1<<(4*a+2*b+c) for a,b,c in v[2]) for v in vals]
    return A,R,U,auto,counts[:-1],np.array(gs[0]),allowed

def six_catalog(key):
    m=base(json.load(open(OUT/'projections.json'))[key]);n=m.shape[0]
    E,V=edge_ids(m);tags=np.zeros_like(m,dtype=int)
    for i,(u,v) in enumerate(E):tags[u,v]=i+1
    U=layout(key)[1]
    R=np.vstack([np.zeros((1,len(V)),int),np.eye(len(E),dtype=int)[:,V]@U])
    seen=set();graph=[];items=[]
    for t in (6,4):
        for a in (tags,tags.T):
            for w in kernel((a!=0).astype(np.uint8)):
                if w.bit_count()!=t:continue
                base0=[i for i in range(n) if w>>i&1]
                for q in ([-1] if t==6 else range(n)):
                    support=base0 if t==6 else base0+[q,q]
                    h=a[:,support]
                    def patterns(row):
                        idx=list(np.flatnonzero(row))
                        if not idx:return [[]]
                        if len(idx)==2:return [[idx]]
                        assert len(idx)==4
                        return [[(idx[0],b),tuple(j for j in idx[1:] if j!=b)] for b in idx[1:]]
                    for v in it.product(*(patterns(r) for r in h)):
                        pairs=[(i,j,h[r,i],h[r,j]) for r,p in enumerate(v) for i,j in p]
                        assert len(pairs)==9
                        sigma=reorder(tuple((i,j) for i,j,x,y in pairs),6)
                        pairs=sorted((sigma[i],sigma[j],x,y) if sigma[i]<sigma[j] else (sigma[j],sigma[i],y,x) for i,j,x,y in pairs)
                        G=gauge(tuple((i,j) for i,j,x,y in pairs),6)
                        if G is None:continue
                        C=G@np.array([R[y]-R[x] for i,j,x,y in pairs])
                        ident=G.tobytes(),C.tobytes()
                        if ident in seen:continue
                        seen.add(ident)
                        if G.tolist() not in graph:graph.append(G.tolist())
                        items.append((graph.index(G.tolist()),C))
    return graph,items
def encode(key):
    A,R,U,auto,last,G,masks=layout(key)
    graph,terms=six_catalog(key)
    a=[len(A),len(auto),len(graph),len(terms)]
    for v in [U,auto,last,G,masks,graph]:a+=np.ravel(v).tolist()
    for j,M in terms:a+=[j]+np.ravel(M).tolist()
    t=np.array(a,dtype=np.int32)
    assert t.min()>=-128 and t.max()<=32767
    print(key,len(A),len(auto),len(graph),len(terms),len(t),t.min(),t.max(),last,flush=True)
    return t.astype('<i2').tobytes()
if __name__=='__main__':
    import zlib
    for key in ['a6_5','a9_28','a8_4']:
        v=encode(key);print(len(zlib.compress(v,9)))
