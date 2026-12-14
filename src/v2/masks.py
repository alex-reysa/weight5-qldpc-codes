"""Masked pair-partition CPMs. Binary supports, edge pairings and voltage equations."""
import itertools as it,random,sys,math,collections,json
from pathlib import Path
from functools import lru_cache
from collections import Counter,defaultdict
def mask(row):return sum(1<<i for i in row)
def elems(m):return [i for i in range(m.bit_length()) if (m>>i)&1]
@lru_cache(None)
def words(n):return tuple(map(mask,it.combinations(range(n),5)))
def cover(caps,candidates,rng,limit=2,budget=250):
    n=len(caps);r=sum(caps)//5
    by=[[] for _ in range(n)]
    for row in candidates:
        for j in elems(row):by[j].append(row)
    if any(c and not a for c,a in zip(caps,by)):return
    for a in by:rng.shuffle(a)
    caps=list(caps);rows=[];found=set()
    def rec(t):
        nonlocal budget
        if len(found)>=limit or budget<=0:return
        budget-=1
        if t==0:
            v=tuple(sorted(rows))
            if v not in found:found.add(v);yield v
            return
        need=mask(i for i,c in enumerate(caps) if c==t)
        forbid=mask(i for i,c in enumerate(caps) if not c)
        active=[i for i,c in enumerate(caps) if c]
        k=min(active,key=lambda i:(len(by[i])/caps[i],-caps[i]))
        for row in by[k]:
            if row&forbid or row&need!=need:continue
            cols=elems(row)
            for j in cols:caps[j]-=1
            rows.append(row)
            yield from rec(t-1)
            rows.pop()
            for j in cols:caps[j]+=1
            if len(found)>=limit or budget<=0:return
    yield from rec(r)
def gen(s,extra,rng,rare=0,ny=None):
    if ny is None:ny=s
    n=s+ny+extra
    a=[2]*n
    for i in range(5*s-2*n):a[i]+=1
    if sum(a)!=5*s:return
    for _ in range(rare):
        p=[i for i in range(n) if a[i]==3];q=[i for i in range(n) if a[i]==2]
        if not p or not q:return
        a[rng.choice(p)]+=1;a[rng.choice(q)]-=1
    for _ in range(15):
        b=[5-v for v in a]
        for j in range(5*extra):
            pos=[i for i in range(n) if b[i]>1]
            if pos:b[rng.choice(pos)]-=1
        if sum(b)==5*ny and sum(i*j for i,j in zip(a,b))%2==0:break
    else:return
    odd=mask(i for i,d in enumerate(b) if d%2)
    pool=[w for w in words(n) if not (w&odd).bit_count()%2]
    for x in cover(a,pool,rng,limit=1,budget=80):
        zrows=[w for w in words(n) if all(not (w&v).bit_count()%2 for v in x)]
        for z in cover(b,zrows,rng,limit=4,budget=60):yield x,z
def pairings(x,z,rng,limit=16):
    ov=[(i,j,elems(a&b)) for i,a in enumerate(x) for j,b in enumerate(z) if a&b]
    ov.sort(key=lambda a:len(a[2]));used=set();rows=[];budget=300;left=limit
    def rec(k):
        nonlocal left,budget
        if budget<=0 or left<=0:return
        budget-=1
        if k==len(ov):
            left-=1;yield tuple(rows);return
        i,j,v=ov[k];assert len(v) in (2,4)
        choices=[[(v[0],v[1])]] if len(v)==2 else [[(v[0],w),tuple(q for q in v[1:] if q!=w)] for w in v[1:]]
        rng.shuffle(choices)
        for pairs in choices:
            keys={(a,b,f) for a,b in pairs for f in (i,~j)}
            if used&keys:continue
            used.update(keys);rows.extend((i,j,a,b) for a,b in pairs)
            yield from rec(k+1)
            used.difference_update(keys);del rows[-len(pairs):]
    yield from rec(0)
def equations(x,z,pairs):
    n=max(x+z).bit_length();r=len(x)+len(z)
    e=[(i,c) for i,w in enumerate(x+z) for c in elems(w)]
    # Gauge on a spanning tree of the FULL Tanner graph, across both check types.
    tags=list(range(n+r));free={}
    for i,c in e:
        a,b=tags[i],tags[c+r]
        if a==b:free[i,c]=len(free)
        else:tags=[a if t==b else t for t in tags]
    if len(set(tags))!=1:return
    def diff(i,j,a,b):return [(free[h,u],s) for h,u,s in ((i,a,1),(j,b,1),(j,a,-1),(i,b,-1)) if (h,u) in free]
    rows=[diff(i,j+len(x),a,b) for i,j,a,b in pairs]
    bad=[diff(i,j,a,b) for idx in (range(len(x)),range(len(x),r)) for i,j in it.combinations(idx,2) for a,b in it.combinations(elems((x+z)[i]&(x+z)[j]),2)]
    return dict(n=n,e=e,free=free,rows=rows,bad=bad,nx=len(x),nz=len(z),pairs=pairs)
def basis(sys,p):
    """Nullspace over F_p with pivot checks. Work over the actual modulus."""
    v=len(sys['free']);piv={}
    for row in sys['rows']:
        d=dict(row)
        while d:
            j=min(d)
            if j in piv:
                c=d[j]
                for i,t in piv[j].items():
                    a=(d.get(i,0)-t*c)%p
                    if a:d[i]=a
                    else:d.pop(i,None)
            else:
                c=pow(d[j],-1,p)
                piv[j]={i:t*c%p for i,t in d.items()};break
    order=[i for i in range(v) if i not in piv];k=len(order)
    if not k:return
    B=[[int(i==t) for t in order] for i in range(v)]
    for j in sorted(piv,reverse=True):
        for i,t in piv[j].items():
            if i!=j:B[j]=[(a-t*b)%p for a,b in zip(B[j],B[i])]
    def form(row):return tuple(sum(s*B[i][t] for i,s in row)%p for t in range(k))
    assert all(not any(form(r)) for r in sys['rows'])
    forbidden=set()
    for r in sys['bad']:
        f=form(r)
        if not any(f):return
        unit=pow(next(t for t in f if t),-1,p)
        forbidden.add(tuple(t*unit%p for t in f))
    return dict(L=p,cols=sys['n'],mx=sys['nx'],mz=sys['nz'],pairs=list(sys['pairs']),nv=k,
                edges=[[i,c]+(B[sys['free'][i,c]] if (i,c) in sys['free'] else [0]*k) for i,c in sys['e']],bad=sorted(forbidden))
def sample(s,extra,rare,ny,seed,steps,p=17,verbose=True):
    rng=random.Random(seed);stats=Counter();out=[]
    for t in range(steps):
        stats['masks']+=1
        for x,z in gen(s,extra,rng,rare,ny):
            stats['covers']+=1
            for pairs in pairings(x,z,rng):
                stats['pairs']+=1;m=equations(x,z,pairs)
                if not m:continue
                v=basis(m,p)
                if not v:continue
                stats[v['nv']]+=1;out.append(v)
    if verbose:print(s,extra,rare,ny,steps,stats,flush=True)
    return stats,out
if __name__=='__main__':
 for s in range(3,9):
    for extra in [0,1]:
        for rare in ([0,1] if s>=4 else [0]):
            stats,out=sample(s,extra,rare,s,325+13*s,int(sys.argv[1]))
