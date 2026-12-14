"""Project a family of ternary flows onto a single quartet before expanding it.

At each of the four sources choose one of the two allowed orientations if
saturated. Each of the six edges reaches a different external vertex. Test
the possible differences at that edge, allowing any orientation of its
external vertex and any free forest-complement phase. Extra compatibility
conditions from the other quartets are imposed in flow_solve.complete.
"""
import jump_flow as jf,flow_solve as fs,flow_map as fm
from flow_map import tb,P0,P,G,ORDER,NUM,fr,np,edges_for
from functools import lru_cache
import sys,time
from codes import read,put
from collections import Counter
@lru_cache(None)
def codes():
    # Compress all 19^4 local profile labels into 2906 orbit IDs.
    grid=np.indices((NUM,)*4).reshape(4,-1).T
    rank=NUM**np.arange(3,-1,-1)
    n=len(grid)
    best=np.full(n,n);pi=np.zeros(n,np.int8)
    extra=np.zeros((n,4),np.int8)
    pp=[];rr=[];ss=[]
    for i,p in enumerate(tb.GROUP):
        sel=[]
        for a,b in P:
            u,v=p[a],p[b];e=P.index((min(u,v),max(u,v)))
            sel.extend([2*e+(u>v),2*e+(v>u)])
        for r in (0,1):
            pp.append(p);rr.append(1-2*r);ss.append(sel)
            lut=np.array([[tb.maprow(j,p,r,k)for j in range(NUM)]for k in range(4)])
            v=lut[np.arange(4),grid[:,p]]
            score=v[:,:,0]@rank
            take=score<best
            best[take]=score[take];pi[take]=2*i+r
            extra[take]=v[take,:,1]*(1-2*r)
    vals,key=np.unique(best,return_inverse=True)
    assert (np.array([q for q,m,b in tb.cases()])@rank==vals).all()
    return rank,key,np.array(pp)[pi],np.array(rr)[pi],extra,np.array(ss)[pi],pi
@lru_cache(6)
def residual(L,g):
    A,idx=fr.allowed(L,g)
    # A reduced coordinate is (tree mod 3, chord DIFFERENCE mod L).
    # Reduction mod 3 commutes with L and the three remaining displacements.
    H=L//3
    a=A.reshape(-1,27,H,3,H,3,H,3).any(axis=(2,4,6))
    ids,t,x,y,z=np.nonzero(a)
    e=np.column_stack((t//9,t//3%3,t%3,x,y,z))
    vals=((1<<e)@(8**np.arange(6))).astype(np.int32)
    cnt=np.bincount(ids,minlength=len(A))
    out=np.full((len(A),cnt.max(initial=1)),(1<<19)-1,np.int32)
    start=np.cumsum(cnt)-cnt
    out[ids,np.arange(len(ids))-start[ids]]=vals
    return out,cnt,idx
def satisfied(orig,mask,info):
    out,cnt,idx=info
    j=idx[orig];v=cnt[j]
    good=np.zeros(len(j),bool)
    width=1
    while width<=2*int(v.max(initial=0)):
        use=np.flatnonzero((v>(width//2))&(v<=width))
        if len(use):
            for k in range(0,len(use),3000000//width):
                sel=use[k:k+3000000//width]
                a=out[j[sel],:width]
                good[sel]=((a&mask[sel,None])==a).any(1)
        width*=2
    return good
def family(s,m):
    return jf.parameters(s) if m else fs.parameters(s)
def positions(F):
    # u = u0-t-o (mod 3) on changed incidences, 0 or a free
    # variable elsewhere. t and o are source and external phases.
    q,free,y,c=jf.frame(F)
    act=np.zeros(2*len(F),bool);act[q]=True
    w=np.zeros_like(F,bool)
    for a,b in free:w[a,b]=1
    return act,w,y,c
def orientation(V,Eid,edge):
    # Obtain one canonical signature and six 3-bit masks per assignment
    # of the inside orientation bits. No other phase choices are expanded.
    F,b,W,Y,C=V
    s=F.shape[1];side,x,y=edge
    runs=(x if side else y)[ORDER]
    assert np.all(runs==runs[:,:1])
    sources=runs[:,0]+(0 if side else s)
    ext=(y if side else x)+(s if side else 0)
    assert len(set(ext))==6 and (ext[::2]==ext[1::2]).all()
    active=b[Eid[:,None],sources]
    # enumerate the 4-bit assignments supported on the saturated sources
    rows,bits=np.nonzero(((active@np.array([1,2,4,8]))[:,None]|np.arange(16))==(active@np.array([1,2,4,8]))[:,None])
    j=Eid[rows,None]
    eps=1-2*((bits[:,None]>>P0.ravel())&1)
    E=F[j,x,y]
    t=((Y if side else C)[j,x,y]*eps)%3
    o=(C if side else Y)[j,x,y]
    v=1*((E<0)|(E==2))-t-o
    assert (W[j,x,y]<=(E==0)).all()
    diff=-2*o*b[j,ext]
    star=jf.stars()[tuple((((E+1)*3+t)[:,ORDER]).transpose(2,0,1))]
    assert (star>=0).all()
    rank,key,per,sgn,z0,se,pi=codes()
    sig=star[:,:,0]@rank
    pp=per[sig];sign=sgn[sig,None]
    z=(np.take_along_axis(star[:,:,1],pp,1)+z0[sig])[:,P0.ravel()]
    sel=se[sig]
    order=np.arange(len(rows))[:,None]
    def delta(a):return a[:,1::2]-a[:,::2]
    def pick(a):return a[order,sel]
    offset=sign*(z+pick(v)+jf.diff(pick(E),pick(t),z))
    d=delta(offset)
    # Reversing the external orientation substitutes o -> -o, hence
    # v -> v+2o. Both selected incidences see the same external choice.
    moved=d-delta(sign*pick(diff))
    spread=pick(W[j,x,y]).reshape(-1,6,2).any(2)
    m=np.where(spread,7,(1<<(d%3))|(1<<(moved%3)))
    mask=(m@(8**np.arange(6))).astype(np.int32)
    return rows,key[sig],mask,bits
def prefilter(s,L,g,m,report=True):
    allq=list(family(s,m))
    V=[np.asarray(a)for a in zip(*[(F,*positions(F))for i,F,k in allq])]
    alive=np.arange(len(allq))
    t=time.monotonic();info=residual(L,g)
    for k,e in enumerate(edges_for(s)):
        keep=[]
        for a in range(0,len(alive),3200):
            id0=alive[a:a+3200];rows,j,mask,bits=orientation(V,id0,e)
            ok=satisfied(j,mask,info)
            keep.extend(id0[np.unique(rows[ok])].tolist())
        alive=np.asarray(keep,int)
        if report:print('local projection',s,L,g,m,k+1,len(alive),sum(allq[i][2]for i in keep),round(time.monotonic()-t,2),flush=True)
    return [allq[i]for i in alive]
def check(s=7,m=True,times=24):
    t=time.monotonic();a=list(family(s,m));rng=np.random.default_rng(3872)
    sample=[a[j]for j in rng.integers(len(a),size=times)]
    V=[np.asarray(v)for v in zip(*[(F,*positions(F))for i,F,k in sample])]
    count=0
    for edge in edges_for(s):
        sel,cases,mask,bb=orientation(V,np.arange(times),edge)
        for i,(q,F,n)in enumerate(sample):
            b,free,y,c=jf.frame(F);ids=rng.integers(n,size=46)
            u,c,y=jf.options(F,ids)
            case,pi,tree,z=jf.canonical(F,u,c,y,edge)
            side,x,h=edge
            stars=(x if side else h)[ORDER][:,0]+(0 if side else s)
            eps=np.zeros((len(ids),2*s),int);eps[:,b]=(ids[:,None]>>np.arange(len(b)))&1
            j=eps[:,stars]@(2**np.arange(4))
            idx=np.full(16,-1);idx[bb[sel==i]]=np.flatnonzero(sel==i)
            sub=idx[j]
            assert (sub>=0).all()and np.array_equal(cases[sub],case)
            v=(1<<(np.column_stack([tree,z])%3))@(8**np.arange(6))
            assert ((mask[sub]&v)==v).all()
            count+=len(ids)
    print('PASS projected quartet offsets',s,m,count,round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':
    if 'test'in sys.argv:
        for s in (7,10):
            for m in [True,False]:check(s,m)
    else:
        for q in sys.argv[1:]:prefilter(*map(int,q.split('_')))
