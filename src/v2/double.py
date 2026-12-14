"""Cycle projections whose four-site completion graph has parallel edges."""
from bases import *
from completions import gauge,reorder
from functools import lru_cache
from run_gauge import OUT,base
from itertools import permutations
import collections,time,sys,math
def pkg(name):
    a=base(json.load(open(OUT/'projections.json'))[name])
    edges,ids=edge_ids(a);u=len(ids)
    A=np.zeros((len(a),len(a[0]),u),int)
    for i,k in enumerate(ids):
        p,q=edges[k];A[p,q,i]=1
    for trans,(B,m) in enumerate([(a,A),(a.T,A.transpose(1,0,2))]):
        dual=np.array([[x>>j&1 for j in range(len(B))] for x in kernel(B.T)],int)
        for w in kernel(B):
            if w.bit_count()>4:continue
            f=[i for i in range(len(B[0])) if w>>i&1]
            h=[]
            for j,t in enumerate(B[:,f]):
                if any(t):
                    x,y=np.where(t)[0];h.append((int(x),int(y),j))
            perm=reorder(tuple((i,j) for i,j,t in h),len(f))
            h=sorted((min(perm[i],perm[j]),max(perm[i],perm[j]),t) for i,j,t in h)
            sub=[f[i] for i in np.argsort(perm)]
            g=gauge(tuple((i,j) for i,j,t in h),len(f))
            if g is None:continue
            c=dual[:,[t for i,j,t in h]]
            mask=sorted(set(tuple(g@np.array(v,int)%2) for v in product(range(2),repeat=len(h)) if (c@np.array(v,int)%2).any()))
            assert not (0,)*len(g) in mask
            w=g@np.array([m[j,sub[y]]-m[j,sub[x]] for x,y,j in h])
            yield len(f),tuple(map(tuple,g.tolist())),tuple(mask),w
@lru_cache(None)
def metric(G,L):
    g=np.array(G);s=len(g)
    out=np.full((L,)*s,255,np.uint8);out[(0,)*s]=0;wave=out==0;dist=0
    while wave.any():
        dist+=1;t=np.zeros_like(wave)
        for v in g.T:
            for d in (1,-1):t|=np.roll(wave,tuple(d*v),tuple(range(s)))
        wave=t&(out==255)
        out[wave]=dist
    assert out.max()<255
    return out
@lru_cache(None)
def lookup(k,G,mask,L):
    f=1 if L%2 else 2
    a=metric(G,L)+k;b=metric(G,L*2//f)
    for x in mask:
        a=np.minimum(a,2*k+f*np.roll(b,tuple(i*(L//f) for i in x),tuple(range(len(G))))[(slice(None,None,2//f),)*len(G)])
    return a
def profile(name):
    a=base(json.load(open(OUT/'projections.json'))[name]);E,V=edge_ids(a)
    forms=list(pkg(name));n=len(V)
    print(name,'rank',np.linalg.matrix_rank(np.vstack([v[-1] for v in forms])),n,Counter((k,len(G),len(mask)) for k,G,mask,m in forms))
    for L in range(max(12,300//sum(a.shape)),420//sum(a.shape)+1):
        tabs=[lookup(*r[:-1],L) for r in forms]
        counts=[]
        for d in [L,L-1,L-2,L-3,L-4]:
            c=L**n*math.prod(float((t>=d).mean()) for t in tabs)
            counts.append('%.1g'%c)
        print(L,sorted(set(int(t.max()) for t in tabs)),*counts)
if __name__=='__main__':
    for name in sys.argv[1:]:profile(name)
