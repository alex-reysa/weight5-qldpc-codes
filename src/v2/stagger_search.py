"""Constraint search on the small quotient tables for staggered transports."""
from stagger import *
from bases import edge_ids
def base(s):
    p,q=get(s)
    m=np.eye(s,dtype=int);m[p,np.arange(s)]=1;m[q,np.arange(s)]=1
    return m
def masks(M):
    e,_=edge_ids(M);s=len(M)
    H=np.zeros((2*s,len(e)),np.uint8)
    for t,(i,j)in enumerate(e):H[i,t]=H[s+j,t]=1
    for w in kernel(H):
        h=np.zeros_like(M)
        for j,t in enumerate(e):h[tuple(t)]=(w>>j)&1
        yield h
def orient(F):
    B=F.copy()
    for c in B.T:
        if c.sum():
            a,b=np.flatnonzero(c);c[b]=-1
    return B
def tests(M):
    for tp,m in enumerate([M,M.T]):
        for w in kernel(m):
            if w.bit_count()!=4:continue
            sites=[i for i in range(len(m))if w>>i&1]
            edges=[]
            for i,j in P:
                a,=np.flatnonzero(m[:,sites[i]]*m[:,sites[j]])
                edges.append([(a,sites[i]),(a,sites[j])])
            assert len(set(a[0][0]for a in edges))==6
            yield tp,edges
def table_key(B,edges):
    F=np.zeros((4,4),int)
    for (i,j),(u,v)in zip(P,edges):
        F[i,j]=B[u];F[j,i]=B[v]
    return F
@lru_cache(512)
def tab(key,L):
    B=np.array(key).reshape(4,4)
    return score(B,L)
def canonical(h):
    return min(tuple(p[h[p.index(i)]]for i in range(4))for p in it.permutations(range(4)))
def symbol(B):
    return tuple(i if not r.any()else next(t for t in range(4)if i!=t and r[t]==0) for i,r in enumerate(B))
def allowed(L,g):
    W=np.indices(dist(L).shape);good=set()
    for h in patterns():
        B,_=pulses(h)
        T=score(B,L)
        for f,(i,j) in enumerate(P):
            if not(B[i,j]and B[j,i]):continue
            z=W[f] if f<3 else (W[f]+W[i-1]+W[j-1])%2
            T[z==0]=0
        if T.max()>=g:good.add(h)
    return {h for h in it.product(range(4),repeat=4) if canonical(h)in good}
def eligible(M,L,g):
    good=allowed(L,g);Q=list(tests(M))
    for F in masks(M):
        if all(symbol(table_key(F.T if side else F,edges))in good for side,edges in Q):yield F
if __name__=='__main__':
    s,L,g=map(int,sys.argv[1:])
    M=base(s);A=list(eligible(M,L,g))
    print(len(A),Counter(int(F.sum())for F in A))
