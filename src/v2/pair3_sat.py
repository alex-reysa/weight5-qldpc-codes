"""Small weighted pair logicals for matching constraints, both sectors."""
from shear3 import *
from cubic_upper import support
from collections import defaultdict
@lru_cache(8)
def hwords(L,w):
    # Representatives for translations of weight w in two fibres.
    assert L<=63
    pairs=[]
    for a,b in [(0,0),(1,0)]:
        ix=(1 if a==0 else L+1)
        for rest in it.combinations(range(ix,2*L),w-1):
            if a==1 and rest[-1]<L:continue
            q=[a*L]+list(rest)
            if any(sorted(i//L*L+(i-t)%L for i in q)<q for t in q if t//L==a):continue
            pairs.append(q)
    Q=np.array(pairs,int)
    h=(np.uint64(1)<<(Q%L).astype(np.uint64))
    d=np.where(Q<L,h,np.uint64(0)).sum(1)
    e=np.where(Q>=L,h,np.uint64(0)).sum(1)
    return Q,d,e
def prefix(x,L):
    d=1
    while d<L:
        x=x^(x<<d);d*=2
    return x&np.uint64((1<<L)-1)
def shift(x,a,L):return ((x<<a)|(x>>(L-a)))&np.uint64((1<<L)-1)
@lru_cache(8000)
def library(L,a,b,g,w=4):
    Q,h,k=hwords(L,w)
    A=prefix(h,L);B=prefix(k,L)
    U=np.stack([A^shift(B,s,L)for s in (0,a,b)])
    # For odd projections B*prefix(h) differs from h at coordinate 0.
    odd=np.bitwise_count(h)%2
    for i,s in enumerate((0,a,b)):U[i]^=odd.astype(np.uint64)*((1<<int(s))-1)
    W=np.bitwise_count(U).astype(np.int16)
    out=[]
    for mask in it.product(range(2),repeat=3):
        if not any(mask)or all(mask):allowed=odd
        else:allowed=1
        cost=np.where(np.array(mask)[:,None],L-W,W).sum(0)
        for idx in np.flatnonzero((cost<g)&allowed):
            f=int(cost[idx]);rhs=(2*w+f-g)//2
            if rhs>=w:continue
            q=Q[idx].tolist();m=[]
            for i,y in enumerate(U[:,idx]):
                v=int(y)^(((1<<L)-1)*mask[i]);m+=[i*L+j for j in range(L)if v>>j&1]
            assert f==len(m)
            out.append((rhs,q,m))
    return sorted(out)
@lru_cache(8000)
def identities(L,r,h):
    a,b=pairs.canonical(L,r,h);actual=(0,r,h)
    for perm in it.permutations(range(3)):
        for sign in [1,-1]:
            bias=actual[perm[0]]
            if all((actual[t]-sign*y-bias)%L==0 for t,y in zip(perm,(0,a,b))):
                return a,b,perm,sign,bias
    raise AssertionError()
def cost_gate(L,m,a,b,g,w=4):
    d=m[:,b]-m[:,a]
    r,h=map(int,(d[1:]-d[0])%L)
    x,y,p,sgn,c=identities(L,r,h)
    for cap,H,W in library(L,x,y,g,w):
        h1=[a*L+(sgn*t)%L if t<L else b*L+(sgn*t-c-d[0])%L for t in H]
        w1=[p[t//L]*L+(sgn*t+m[p[t//L],a]+(sgn-1)//2)%L for t in W]
        yield cap,list(map(int,h1)),list(map(int,w1))
def layer(sat,E,m,h,w,cap,L,T):
    # Given one chosen edge per position, count its intersections with w.
    if cap<0:sat.add_clause([]);return False
    expr=[]
    for t in h:
        j,u=divmod(int(t),L)
        which=[i for i in range(3)if i*L+(u+m[i,j])%L in w]
        if len(which)==3:cap-=1
        elif len(which):
            i=which[0]if len(which)==1 else 3-sum(which)
            expr.append(((1 if len(which)==1 else -1),i,j,u))
    if cap<0:sat.add_clause([]);return False
    if cap>=len(expr):return True
    for items in it.combinations(expr,cap+1):
        first=items[0];z=first[3]
        V=np.array([-p*np.roll(E[i,j,:T],z-t)for p,i,j,t in items])
        for row in V.T.tolist():sat.add_clause(row)
    return True
def early(L,v,g,T=None,check=False):
    if T is None:T=L
    sat,I,J=pre(L,v,g,T)
    if not sat.solve():sat.delete();return
    M=uvolts(v)
    for m,e in [(M,I),(M.T,J[:,:,(-np.arange(L))%L])]:
        if check:
            spec=complete3.spec3(L,m[1:,1:].ravel().tolist())
            x,z,_=construct(spec)
        for a,b in it.combinations(range(3),2):
            for cap,H,W in cost_gate(L,m,a,b,g):
                if check:support(x,z,H+[3*L+i for i in W])
                if not layer(sat,e,m,H,W,cap,L,T):
                    sat.delete();return
    sat.conf_budget(4000)
    if sat.solve_limited()==False:sat.delete();return
    return sat,I,J
def quick(L,g):
    a=time.monotonic();ok=[]
    for j,v in enumerate(read(BASE/f'pool{L}_{g}.json')):
        item=early(L,v,g,check=j<2)
        if item:item[0].delete();ok.append(v)
    print('filtered',L,g,j+1,len(ok),round(time.monotonic()-a,3),ok[:2],flush=True)
    put(BASE/f'near{L}_{g}.json',ok)
    hwords.cache_clear();library.cache_clear()
if __name__=='__main__':
    for s in sys.argv[1:]:quick(*map(int,s.split(',')))
