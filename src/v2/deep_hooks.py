"""Exact-cost hook cuts from short projections of weight four and six.
Generate physical logical words with minimum row-fibre fillings. Check all
saved support/edge witnesses by elimination; the sampler itself contributes
no assumption to any obstruction.
"""
from physical_pairs import *
from hybrid_select import kernel,product
from hybrid_orbit import permute
from functools import lru_cache
from collections import Counter
import numpy as np

def project(name,key,top,kind=(4,6)):
    doc,C,S,L,m,sets,M=case(name,key);r=m//L;sgn=1 if key=='Z'else -1
    offset=(key=='X')*m
    a=C[:,offset:offset+m]
    H=a.reshape(r,L,r,L).any((1,3))
    T=np.argmax(a[:,::L].reshape(r,L,r),axis=1)*sgn%L
    for b in kernel(H):
        if b.bit_count()not in kind:continue
        cols=np.array([j for j in range(r)if b>>j&1])
        w=len(cols)
        rows=[]
        for i in range(r):
            q=np.flatnonzero(H[i,cols])
            if len(q)==0:continue
            assert len(q)==2
            a0,a1=q
            rows.append((i,int(a0),int(a1),int(T[i,cols[a0]]),int(T[i,cols[a1]])))
        head=1 if w==4 else 2
        core=np.indices([L]*(w-head),dtype=np.int16).reshape(w-head,-1)
        p=np.vstack((np.zeros((head,core.shape[1]),np.int16),core))
        for v in range(1 if head==1 else L):
            if head>1:p[1]=v
            cost=np.full(core.shape[1],w,np.int16)
            for i,j,k,s,t in rows:
                d=(p[k]-p[j]+t-s)%L
                cost+=np.minimum(d,L-d)
            for j in np.flatnonzero(cost<=top):
                positions=p[:,j].tolist()
                seed=[int(c)*L+offset+sgn*t%L for c,t in zip(cols,positions)]
                alternatives=[]
                for i,a0,a1,s,t in rows:
                    u=positions[a0]+s;d=(positions[a1]+t-u)%L
                    def arc(h):return tuple(m-offset+i*L+sgn*(u+b)%L for b in range(min(h,0),max(h,0)))
                    if d*2==L:alternatives.append((arc(d),arc(-d)))
                    else:seed.extend(arc(d if 2*d<L else d-L))
                for links in product(*alternatives):
                    site=sorted(seed+list(chain(*links)))
                    assert len(site)==cost[j]
                    yield site

def shortsets(w,terms,r):
    e=[p for p in combinations(w,2) if p in terms]
    if r>len(e):return
    def expand(rest,used,chosen,need):
        if not need:
            yield [v for v in w if v not in used],chosen
            return
        if len(rest)<need:return
        for j,(a,b)in enumerate(rest[:len(rest)-need+1]):
            if a in used or b in used:continue
            yield from expand(rest[j+1:],used|{a,b},chosen+[(a,b)],need-1)
    yield from expand(e,set(),[],r)
def words(n,k,g,margin,kind=(4,6)):
    doc,C,S,L,m,sets,M=case(n,k)
    terms,_=variables(n,k)
    seen=set();counts=Counter();hits=Counter()
    for w in project(n,k,g+margin,kind):
        counts[len(w)]+=1
        for a,h in shortsets(w,terms,len(w)-g+1):
            need=sorted(terms[e]for e in h if terms[e])
            z=min((q-1)//3%L for q in need) if need else 0
            tag=tuple(sorted(((q-1)//3//L,(q-1)//3%L-z,(q-1)%3)for q in need))
            if tag in seen:continue
            seen.add(tag);hits[len(w)]+=1
            yield a,h
    print('projection',n,k,g,counts,hits,flush=True)
def joined(n,k,goal):
    d,C,S,L,m,sets,M=case(n,k)
    for j in 'XZ':
        v=collect(n,j,goal)
        for flip,u in permute(n):
            if flip!=(j!=k):continue
            for a,h in v:
                yield sorted(int(u[t])for t in a),[tuple(sorted((int(u[t]),int(u[v]))))for t,v in h]
def test(n,k,g,margin,save=False):
    d,C,S,L,m,sets,M=case(n,k);time0=time.monotonic()
    key=DIR/n/f'project_{g}_{k}_{margin}.json'
    if save:
        v=list(words(n,k,g,margin))
        put(key,v)
    v=read(key)
    print('generated',len(v),round(time.monotonic()-time0,2),flush=True)
    base=usable(n,k,joined(n,k,g),g)
    print('using',len(base),round(time.monotonic()-time0,2),flush=True)
    for perfect in (False,True):
        q=check_full(n,k,base+v,g,perfect,minimize=True)
        if q is not None:
            print('core',len(q),flush=True)
            for sol in ('cadical195','g4','cadical195'):
                q=check_full(n,k,q,g,perfect,sol,True)
            if save:put(DIR/n/f'uniform_free_{g}_{k}.json',dict(n=n,k=k,g=g,perfect=perfect,words=q))
            break
if __name__=='__main__':
    n=PEAK if sys.argv[1]=='396'else NEXT
    test(n,sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),'save'in sys.argv)
