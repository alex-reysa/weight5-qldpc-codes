"""Residual repeated-incidence proof using quotient words and paired paths."""
from multiclass import *
from double import metric
from completions import gauge,reorder
def qforms(m,verbose=False):
    # Return columns of coefficient matrix for all original free shifts,
    # including the differences at each doubled entry.
    s=len(m);a=(m!=0).astype(int)
    E,F=edge_ids(a);h=len(F)
    A=np.zeros((s,s,s+1),int);B=np.zeros_like(A)
    for i,j in enumerate(F):A[tuple(E[j])][i]=1
    for i,j in np.argwhere(m==2):B[i,j,h]=1;h+=1
    assert h==s+1
    for trans in range(2):
        d=m if not trans else m.T
        W=kernel(d.T%2)
        P=A if not trans else A.transpose(1,0,2)
        Q=B if not trans else B.transpose(1,0,2)
        for word in kernel(d%2):
            if word.bit_count()!=4:continue
            f=[i for i in range(s) if word>>i&1]
            h=[]
            for i,row in enumerate(d):
                sites=[(j,P[i,y]+q*Q[i,y])for j,y in enumerate(f)for q in range(row[y])]
                if not sites:continue
                (u,v),(a,b)=sites
                h.append((u,a,i,b-v))
            p=reorder(tuple(x[:2] for x in h),4)
            h=sorted([(int(min(p[x],p[y])),int(max(p[x],p[y])),j,v if p[x]<=p[y] else -v)for x,y,j,v in h],key=lambda q:q[:3])
            graph=tuple(x[:2] for x in h);G=gauge(graph,4)
            if G is None:continue
            U=np.array([[x>>j&1 for a,b,j,c in h]for x in W])
            masks=tuple(sorted(set(tuple(map(int,G@v%2)) for v in product(range(2),repeat=len(h)) if np.any(U@v%2))))
            assert (0,0,0) not in masks
            T=G@np.stack([v for a,b,j,v in h])
            if verbose:print(trans,f,graph,len(masks))
            yield graph,masks,T
@cache
def bound(graph,masks,L,steps=2):
    g=gauge(graph,4);G=tuple(map(tuple,g.tolist()));C=np.indices((L,)*3,dtype=np.int32)
    b=np.full((L,)*3,L)
    for j in range(1,steps+1):
        f=gcd(j,L)
        if j%2:
            d=metric(G,L//f)
            np.minimum(b,4*j+f*d[tuple(C*(j//f)%(L//f))].astype(int),out=b)
        elif masks:
            N=2*L//f;d=metric(G,N)
            for z in masks:
                ix=tuple((j//f*C[t]+L//f*z[t])%N for t in range(3))
                np.minimum(b,4*j+f*d[ix].astype(int),out=b)
    return b
def show():
    old=json.loads((D/'double-filters.json').read_text())
    for name in ['4664','8091']:
        p=old[name];m=np.array(p[-2])
        u=list(qforms(m,True))
        for L in p[-1]:
            g=gate(len(m),p[1],L)
            scores=[]
            for graph,mask,T in u:
                t=bound(graph,mask,L,2);scores.append((int(t.max()),int((t>=g).sum())))
            print(name,L,g,scores,flush=True)
if __name__=='__main__':show()
