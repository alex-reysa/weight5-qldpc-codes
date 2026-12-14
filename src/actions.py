"""Faithful transitive actions. H = stabilizer of 0. Centralizer = N_G(H)/H."""
import itertools as it
import math,random,json,time
import numpy as np
from collections import Counter
from multiprocessing import get_context
from lifts import matrix,pair
import fast

def closure(gens):
    identity=np.arange(len(gens[0]),dtype=np.int32)
    seen={identity.tobytes()}
    elts=[identity]
    for p in elts:
        for g in gens:
            t=g[p];b=t.tobytes()
            if b not in seen:
                seen.add(b);elts.append(t)
                if len(elts)>1500:return []
    return elts

def central(gens):
    # A commuting map is fixed once the image of the base point is given.
    n=len(gens[0]); imgs=np.full((n,n),-1,np.int32);imgs[0]=np.arange(n)
    live=np.ones(n,bool);order=[0]
    for i in order:
        for g in gens:
            j=g[i];v=g[imgs[i]]
            if imgs[j,0]<0:imgs[j]=v;order.append(j)
            else: live&=imgs[j]==v
    assert len(order)==n
    return list(imgs[:,live].T.copy())

def product(a,b):
    m=len(a[0]);n=len(b[0])
    return [(g[:,None]*n+np.arange(n,dtype=np.int32)).ravel() for g in a]+[(np.arange(m,dtype=np.int32)[:,None]*n+g).ravel() for g in b]

def cyclic(n):
    return [(np.arange(n,dtype=np.int32)+1)%n]

def dic(t):
    # y^2=x^t, y x=x^-1 y. Normal form x^i y^j.
    i,j=np.divmod(np.arange(4*t,dtype=np.int32),2)
    return [((i+1)%(2*t))*2+j,((-i+t*j)%(2*t))*2+1-j]

def base_groups():
    for name,p in [('A4',[1,2,0,3]),('S4',[1,2,3,0])]:
        E=list(it.combinations(range(4),2))
        gens=[p,[1,0,3,2] if name=='A4' else [1,0,2,3]]
        yield name,[np.array([E.index(tuple(sorted((g[i],g[j])))) for i,j in E],np.int32) for g in gens]
    for m in range(3,19):
        a=np.arange(m,dtype=np.int32)
        yield f'D{2*m}',cyclic(m)+[-a%m]
    for p,c in [(5,2),(7,2),(11,3),(13,2),(17,3),(19,7)]:
        yield f'Frob{p}.{c}',cyclic(p)+[np.arange(p,dtype=np.int32)*c%p]
    for a,b in [(2,3),(2,4),(3,3),(3,4),(4,4),(3,5)]:
        i,j=np.divmod(np.arange(a*b,dtype=np.int32),b)
        yield f'C{a}xC{b}.inv',[((i+1)%a)*b+j,i*b+(j+1)%b,(-i%a)*b+(-j%b)]
        if a==b:yield f'C{a}wrC2',[((i+1)%a)*a+j,j*a+i]

def psl(q):
    # G/U represented by nonzero first columns mod sign.
    def canon(x,y):
        return min((x%q,y%q),(-x%q,-y%q))
    e=sorted({canon(x,y) for x in range(q) for y in range(q)}-{(0,0)})
    return [np.asarray([e.index(canon(*g(x,y))) for x,y in e],dtype=np.int32)
            for g in (lambda x,y:(x+y,y),lambda x,y:(-y,x))]

def families(maxm=100):
    for label,G in base_groups():
        m=len(G[0])
        for r in range(5,min(maxm//m,16)+1):
            if r*m>=20:yield f'C{r}x{label}',product(cyclic(r),G)
        for t in [3,4,5]:
            if 4*t*m<=maxm:yield f'Dic{t}x{label}',product(dic(t),G)
    for q in (11,13,17,19):
        if (q*q-1)//2<=maxm:yield f'PSL2.{q}/U',psl(q)

def order(p):
    u=np.arange(len(p));a=p.copy()
    for k in range(1,151):
        if np.array_equal(u,a):return k
        a=p[a]
    return 999

def run(arg):
    (label,G),seed,draws=arg
    t=time.monotonic();rng=random.Random(seed)
    left=closure(G);right=central(G);m=len(G[0])
    if len(left)<=m or len(right)<2:return None
    stats=Counter();wins={}
    for rev,(P,Q) in enumerate(((left,right),(right,left))):
        U=[(p,r) for p in Q if 5<=(r:=order(p))<=(150 if rev else 16)]
        if len(P)<3 or not U:continue
        for j in range(draws):
            w=6 if j%5==0 else 5
            if w==6 and 4*m>240:continue
            stats[f'w{w}_rev{rev}']+=1
            a,b=rng.sample(P[1:],2);u,r=rng.choice(U)
            v=[P[0],a,b]
            if w==6:v.append(rng.choice(P[1:]))
            if fast.gram(np.stack(v,axis=1))<0:
                stats['gram']+=1;continue
            A=np.bitwise_xor.reduce([matrix(p) for p in v])
            x,z=pair(A,u,rev)
            k=4*m-fast.rank(x)-fast.rank(z)
            if k<6:continue
            stats['rank_pass']+=1
            key=f'{rev}/{w}/{k}'
            best=wins.get(key,{}).get('upper',0);d=4*m
            for trials,deep in [(4,False),(80,True)]:
                for h,s in [(z,x),(x,z)]:
                    d=min(d,fast.isd(h,s,trials=trials,deep=deep,goal=best,seed=j+100)[0])
                    if d<=best:break
                if d<=best:break
            if d<=best:continue
            wins[key]=dict(group=label,reverse=rev,n=4*m,k=k,w=w,r=r,upper=d,Q_upper=k*d*d/(4*m),
                           triple=[p.tolist() for p in v[1:]],u=u.tolist())
    return dict(group=label,m=m,G=len(left),H=len(left)//m,central=len(right),seed=seed,
                stats=dict(stats),wins=wins,seconds=time.monotonic()-t)

if __name__=='__main__':
    import sys
    draws=int(sys.argv[1]);start=time.monotonic()
    jobs=[(pair,314159+i,draws) for i,pair in enumerate(families())]
    with open('results/runs/groups.jsonl','w') as out,get_context('fork').Pool(11) as pool:
        for res in pool.imap_unordered(run,jobs):
            if res:
                print(json.dumps(res),file=out,flush=True)
                best=max(res['wins'].values(),key=lambda x:x['Q_upper'],default={})
                print(res['group'],res['stats'],best.get('Q_upper'),flush=True)
    print('seconds',time.monotonic()-start)
