"""Search affine residues after the binary timing choices of a chain transport."""
from stagger_search import *
import networkx as nx
from bound_classes import mats
@lru_cache(6)
def autos(s):
    M=base(s);E,free=edge_ids(M)
    gr=nx.Graph([(i,s+j)for i,j in E]);bank={};ls=[]
    for f in nx.isomorphism.GraphMatcher(gr,gr).isomorphisms_iter():
        seq=[]
        for i,j in E:
            a,b=sorted((f[i],f[j+s]));seq.append(E.index([a,b-s]))
        ls.append(seq)
    return np.array(ls)
def reps(M):
    s=len(M);E,_=edge_ids(M);a=autos(s);passed=set()
    for F in masks(M):
        r=F[M>0];key=tuple(r)
        if key in passed:continue
        orbit={tuple(q)for q in r[a]}
        passed.update(orbit)
        yield F,len(orbit)
    assert len(passed)==2**(s+1)-1

def residues(M,F):
    # fixed input and output phase by +/- order on each active vertex.
    # quotient remaining (inactive) parity freedom by a rooted forest.
    B=orient(F);A=orient(F.T).T
    R=np.where(M>0,(A<0)*1,-1)
    s=len(M);tag=[0 if a else j+1 for j,a in enumerate(np.r_[F.sum(1),F.sum(0)])]
    free=[]
    for i,j in np.argwhere(M-F):
        x,y=tag[i],tag[j+s]
        if x==y:free.append((i,j))
        else:tag=[x if z==y else z for z in tag]
    assert len(set(tag))==1 and len(free)==s
    Y=np.repeat(R[None],1<<s,axis=0)
    for j,k in enumerate(free):Y[:,k[0],k[1]]=(np.arange(len(Y))>>j)%2
    return Y,B

def constraints(s,F,L,g):
    M=base(s);iv,h,last=mats(s);U,B=residues(M,F);V,C=dual(U.transpose(1,0,2),B[:,None,:],L)
    V=V.transpose(1,0,2);C=C[:,0,:]
    A=np.indices((L//2,)*3)*2
    for j,(k,edges) in enumerate(tests(M)):
        W=V if k else U
        u=np.stack([W[:,v[0],v[1]]-W[:,w[0],w[1]]for w,v in edges])
        B1=table_key(C if k else B,edges)
        D=tab(tuple(B1.ravel()),L)
        shift=(G@u)[:,:,None,None,None]+(1-2*k)*A[:,None]
        ind=tuple(u[:3,:,None,None,None]%2)+tuple(shift%L)
        yield D[ind]>=g,h[j],last[j]

def complete(s,L,g,F,verbose=False,cap=2400000):
    assert L%2==0;H=L//2
    tables=list(constraints(s,F,L,g));iv,_,_=mats(s)
    h=np.arange(1<<s,dtype=np.int32)[:,None];visits=[]
    for j in range(s+2):
        visits.append(len(h))
        checks=[]
        for t,m,end in tables:
            if j>end:continue
            # Project through the unknown cyclic variables.
            if j<end:
                for w in m[:,j:end].T:
                    if not w.any():continue
                    p=1
                    while p<H:
                        t=t|np.roll(t,tuple(p*w),(1,2,3));p*=2
            if t.all():continue
            checks.append((t.mean(),t,m[:,:j]))
        for _,t,m in sorted(checks,key=lambda v:v[0]):
            h=h[t[(h[:,0],)+tuple(m@h[:,1:].T%H)]]
            if not len(h):break
        if verbose:print(j,visits[-1],len(h),len(checks),flush=True)
        if j==s+1 or not len(h):break
        if len(h)*H>cap:raise OverflowError(visits)
        h=np.column_stack((np.repeat(h,H,axis=0),np.tile(np.arange(H,dtype=np.int32),len(h))))
    if len(h):h[:,1:]=h[:,1:]@iv.T%H
    return h.tolist(),visits
def materialize(s,L,F,v):
    W,B=residues(base(s),F);u=W[v[0]].copy()
    p,q=get(s)
    for t,x in zip(forms(s)[0],v[1:]):
        j=t%s;i=(q if t>=s else p)[j];u[i,j]+=2*x
    return u,B
def sweep(s,L,g):
    rec=[]
    for j,(F,n)in enumerate(reps(base(s))):
        a=time.monotonic()
        h,v=complete(s,L,g,F)
        print(s,L,g,j,n,F.sum(),len(h),v,round(time.monotonic()-a,3),flush=True)
        rec.append([F.tolist(),n,h,v])
    return rec
if __name__=='__main__':
    s,L,g=map(int,sys.argv[1:])
    rec=sweep(s,L,g)
    put(OUT/f'search/staggered/{s}_{L}_{g}.json',rec)
