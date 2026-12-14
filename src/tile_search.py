"""Full triangle enumeration, plus nonconstant parity-dependent translations."""
from itertools import combinations,product
from collections import Counter
from multiprocessing import get_context
from functools import lru_cache
import json,time
import numpy as np
from tiles import mixed
import fast

def periodic(f,g,size,bx,by):
    # f,g are pairs of offset lists indexed by the anchor colour.
    # Use adjoint on the infinite lattice before open-boundary truncation.
    def side(z):
        x,y=(np.mgrid[1-bx:size,0:size-by+1] if z else np.mgrid[0:size-bx+1,1-by:size])
        x=x.ravel();y=y.ravel();m=size*size
        H=np.zeros((len(x),2*m),np.uint8)
        for block,terms in enumerate((g,f) if z else (f,g)):
            for phase,t in enumerate(terms):
                for a,b in t:
                    dx,dy=(bx-1-a,by-1-b) if z else (a,b)
                    u=x+dx;v=y+dy
                    mask=(((u+v if z else x+y)&1)==phase)&(u>=0)&(u<size)&(v>=0)&(v<size)
                    H[mask,m*block+size*u[mask]+v[mask]]^=1
        return H[H.any(1)]
    return side(False),side(True)

def enumerate_pairs(bx,by):
    triples=list(combinations(product(range(bx),range(by)),3))
    for a,b in combinations(triples,2):
        # if the convex hulls jointly fail to touch a side we can skip the pair
        # for the maximum mixed-area search.
        if mixed_fast(a,b)<(12 if bx==3 else 14):continue
        yield (a,a),(b,b)

def mixed_fast(a,b):
    import ctypes as ct
    x=np.array(a+b,np.int32)
    return fast.lib.mixed3(ct.c_void_p(x.ctypes.data))

def alternate():
    e=[(i,j) for i in range(3) for j in range(3) if not (i+j)%2]
    odd=[(i,j) for i in range(3) for j in range(3) if (i+j)%2]
    for x,y in combinations(odd,2):
        for a,b in combinations(combinations(e,2),2):
            f=(a+(x,),a+(y,))
            yield f,(b+(x,),b+(y,))
            for u,v in product(odd,repeat=2):
                if (u,v)==(x,y):continue
                if x[0]+v[0]==y[0]+u[0] and x[1]+v[1]==y[1]+u[1]:
                    yield f,(b+(u,),b+(v,))
        for a,b in product(combinations(e,2),combinations(e,3)):
            yield (a+(x,),a+(y,)),(b,b)

def test(batch):
    bx,by,L,rows=batch;stats=Counter();winners=[]
    for f,g in rows:
        x,z=periodic(f,g,L,bx,by);n=2*L*L
        k=n-fast.rank(x)-fast.rank(z);stats['ranked']+=1
        if k>(8 if by==3 else mixed(f[0],g[0])) or k<6:continue
        stats['kept']+=1
        ub=min(fast.isd(b,a,trials=10,goal=7,deep=False)[0] for a,b in ((x,z),(z,x)))
        if k*ub**2/n<3.7:continue
        stats['refined']+=1
        ub=min(ub,*(fast.isd(b,a,trials=150,deep=False,goal=9)[0] for a,b in ((x,z),(z,x))))
        if k*ub**2/n<3.4:continue
        assert not np.any(x@z.T%2)
        winners.append(dict(lx=L,ly=L,bx=bx,by=by,k=k,n=n,upper=ub,f=f,g=g,Q_upper=k*ub**2/n))
    return stats,winners

if __name__=='__main__':
    with get_context('fork').Pool(8) as pool:
        for bx,by in [(3,4),(4,4),(3,3)]:
            start=time.monotonic();stats=Counter();wins=[]
            pairs=list(alternate() if by==3 else enumerate_pairs(bx,by))
            ls=[12,14,16] if by==3 else [12,14,15,16,17,18]
            batch=[(bx,by,L,pairs[j:j+16]) for L in ls for j in range(0,len(pairs),16)]
            for stat,out in pool.imap_unordered(test,batch):
                stats.update(stat);wins.extend(out)
            wins.sort(key=lambda a:-a['Q_upper'])
            print(bx,by,len(pairs),stats,len(wins),wins[:1],time.monotonic()-start,flush=True)
            with open(f'results/runs/w6-{bx}{by}.json','w') as fp:json.dump(wins,fp)
