"""Planar tiles and rank-preserving CSS shortening/puncturing."""
import numpy as np
import fast
from css_verify import build_tile_code
from itertools import combinations,product
from functools import lru_cache

BASES={
    'B3':(3,3,[(0,0),(2,0),(0,1),(0,2)],[(0,0),(0,2),(1,1),(2,2)]),
    'B4':(4,4,[(0,0),(0,3),(2,2),(3,0)],[(0,1),(1,0),(1,1),(3,3)]),
}
def area2(points):
    p=sorted(set(map(tuple,points)))
    def chain(seq):
        h=[]
        for x,y in seq:
            while len(h)>1:
                a,b=h[-2];c,d=h[-1]
                if (c-a)*(y-b)>(d-b)*(x-a):break
                h.pop()
            h.append((x,y))
        return h[:-1]
    h=chain(p)+chain(p[::-1])
    return sum(a*d-b*c for (a,b),(c,d) in zip(h,h[1:]+h[:1]))

def mixed(f,g):
    return (area2((a+c,b+d) for a,b in f for c,d in g)-area2(f)-area2(g))//2

def coords(lx,ly):
    return np.array(list(product(range(2),range(lx),range(ly))))

def shorten(x,z,pos,j,side,bx,by,w):
    a,b=(x,z) if side=='X' else (z,x)
    rows=np.flatnonzero(a[:,j])
    if len(rows) not in (1,2):return
    i=rows[0];a=a.copy()
    if len(rows)==2:
        k=rows[1];a[k]^=a[i]
        pts=pos[a[k].astype(bool),1:]
        if len(pts)>w or (len(pts) and np.any(np.ptp(pts,axis=0)>=[bx,by])):return
    a=np.delete(np.delete(a,i,axis=0),j,axis=1)
    b=np.delete(b,j,axis=1)
    a=a[a.any(axis=1)];b=b[b.any(axis=1)]
    if (a.sum(0)+b.sum(0)).max()>w:return
    return (a,b) if side=='X' else (b,a)

def build(spec):
    lx,ly,bx,by=[spec[i] for i in ['lx','ly','bx','by']]
    x,z=build_tile_code(lx,ly,bx,by,spec['f'],spec['g'])
    pos=coords(lx,ly);labels=list(range(len(pos)))
    for axis,label in spec.get('cuts',[]):
        j=labels.index(label)
        x,z=shorten(x,z,pos,j,axis,bx,by,len(spec['f'])+len(spec['g']))
        pos=np.delete(pos,j,axis=0);labels.pop(j)
    return x,z,pos

def base(name,lx=12,ly=12):
    bx,by,f,g=BASES[name]
    return dict(lx=lx,ly=ly,bx=bx,by=by,f=f,g=g,cuts=[])

if __name__=='__main__':
    import json,time
    for name in BASES:
        spec=base(name)
        x,z,pos=build(spec);n=len(pos);t=time.monotonic()
        print(name,n,n-fast.rank(x)-fast.rank(z),np.any(x@z.T%2),mixed(spec['f'],spec['g']))
        witnesses={}
        for a,b,side in [(x,z,'X'),(z,x,'Z')]:
            print(side,[(int(i),int(v)) for i,v in enumerate(np.bincount(a.sum(0).astype(int)))])
            d,v=fast.isd(b,a,trials=2400,threads=10)
            print('isd',d,v.nonzero()[0]);witnesses[side]=[v.nonzero()[0].tolist()]
        print('seconds',time.monotonic()-t,flush=True)
        obj=dict(schema='cssdist.code.v1',name=name,n=n,hx=[r.nonzero()[0].tolist() for r in x],hz=[r.nonzero()[0].tolist() for r in z],witnesses=witnesses)
        json.dump(obj,open('results/runs/'+name+'.json','w'))
