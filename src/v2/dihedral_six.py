"""Certificates from a projected quartet with two extra occurrences.
Only upper bounds are needed. One can cut a spanning tree, make its
displacements zero and try aligning the chords with a shared origin.
"""
from dihedral_solve import *
import networkx as nx
def synth(name,v):
    m,E,V,A=di.profile(name);u=len(V)
    neg=A@v%2
    aug=np.concatenate([A,np.zeros_like(A[:,:,:1])],axis=2)
    for trans,(M,w) in enumerate(((m,neg),(m.T,neg.T))):
        x=aug
        if trans:
            x=aug.transpose(1,0,2)*(1-2*w[:,:,None])
            x[:,:,-1]-=w*(1-2*w)
        sign=1-2*w
        for b in di.kernel(M):
            if b.bit_count()!=4:continue
            for extra in range(len(M)):
                q=[i for i in range(len(M))if b>>i&1]+[extra]*2
                def matching(i,r):
                    z=np.flatnonzero(r)
                    if not len(z):return [[]]
                    if len(z)==2:return [[(*z,i)]]
                    assert len(z)==4
                    return [[(z[0],y,i),(*[x for x in z[1:]if x!=y],i)]for y in z[1:]]
                for zz in itertools.product(*(matching(i,r)for i,r in enumerate(M[:,q]))):
                    h=[tuple(map(int,e))for z in zz for e in z]
                    assert len(h)==9
                    D=np.array([x[k,q[j]]-x[k,q[i]] for i,j,k in h],int)
                    e=np.array([sign[k,q[j]] for i,j,k in h])
                    a=e*np.array([sign[k,q[i]] for i,j,k in h])
                    yield D*e[:,None],a,[(i,j)for i,j,k in h]
def gauges(D,a,edges,root):
    # Start from each of the six possible roots. Different trees can
    # lead to much cheaper solutions when some chord pairs are costly.
    known={root};coeff={root:np.zeros(len(D[0]),int)};pot={root:1};tree=set()
    while len(known)<6:
        prev=len(known)
        for k,(i,j) in enumerate(edges):
            if (i in known)==(j in known):continue
            if i in known:
                known.add(j);coeff[j]=a[k]*coeff[i]-D[k];pot[j]=a[k]*pot[i]
            else:
                known.add(i);coeff[i]=a[k]*(coeff[j]+D[k]);pot[i]=a[k]*pot[j]
            tree.add(k)
        if len(known)==prev:return
    rows=[]
    for k,(i,j) in enumerate(edges):
        if k in tree:continue
        z=coeff[j]-a[k]*coeff[i]+D[k]
        h=pot[j]-a[k]*pot[i]
        if h<0 or (not h and tuple(z)<tuple(-z)):z=-z;h=-h
        rows.append((*map(int,z),int(h)))
    return tuple(sorted(rows))
@lru_cache(None)
def tests(name,v):
    keys=set()
    for D,a,edges in synth(name,v):
        for root in range(6):
            key=gauges(D,a,edges,root)
            if key is not None:keys.add(key)
    out=[]
    for key in sorted(keys,key=lambda r:-sum(z[-1]>0 for z in r)):
        M=np.array(key)
        assert all(p in {0,2}for p in M[:,-1]) and len(M)==4
        out.append((M[:,:-2],M[:,-2],M[:,-1]//2))
    return out

def prune(name,v,L,g,h):
    u=np.asarray(h,dtype=int)
    assert len(u)>0
    for i,(M,b,c) in enumerate(tests(name,v)):
        y=(M@u.T+b[:,None])%L
        # If L is even the displacement induced by the origin must be even.
        def ok(v):
            v=v%L
            return np.minimum(v,L-v).sum(0)>=g-6
        keep=ok(y)
        for pivot in np.where(c)[0]:
            r=y[pivot].copy()
            if L%2==0:
                r0=r-r%2
                keep&=ok(y-c[:,None]*r0)&ok(y-c[:,None]*(r0+2))
            else:keep&=ok(y-c[:,None]*r)
        u=u[keep]
        if not len(u):break
    print('trees',L,len(h),'left',len(u),'tried',i+1,flush=True)
    return u.tolist()

if __name__=='__main__':
    for name,v,L,g,h in collect(['a6_5']):
        if h:prune(name,tuple(v),L,g,h)
