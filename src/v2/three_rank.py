"""Classify primitive cyclic covers by CRT and reduce ranks to three trinomials.
A lifted row relation is constant, up to known translations, on each
component of the degree-two graph. Polynomial gcd keeps repeated roots.
"""
from three_arrays import *
from functools import lru_cache
from collections import Counter,defaultdict
from sympy import factorint
from codes import gf2_rank
from pathlib import Path
import csv
@lru_cache(None)
def family():
    return read(D/'families.json')
@lru_cache(60)
def projective(L,rad):
    # A primitive vector has a unit entry in every prime-power component.
    # Fix the first one to 1. Earlier entries are divisible by that prime.
    slate=np.zeros((1,len(rad)),dtype=np.int64)
    for p,n in factorint(L).items():
        q=p**n;groups=[]
        for i in range(len(rad)):
            if rad[i]%q:continue
            vals=[range(0,q,q//gcd(v,q)) if j>i else [1]if j==i else range(0,q,max(p,q//gcd(v,q)))for j,v in enumerate(rad)]
            groups.extend(it.product(*vals))
        if not groups:return np.empty((0,len(rad)),np.int64)
        f=(L//q)*pow(L//q,-1,q)
        slate=(slate[:,None]+np.array(groups)*f).reshape(-1,len(rad))%L
    assert np.all(np.gcd(np.gcd.reduce(slate,axis=1),L)==1)
    assert not (slate*np.array(rad)%L).any()
    return slate
def companion(e,V,side):
    groups=[]
    for i in range(6):
        groups.append([(j-3*side,V[k])for k,(j,c)in enumerate(e)if c==i and j//3==side])
    assert sorted(map(len,groups))==[2,2,2,3,3,3]
    offs={0:np.zeros(V.shape[1],int)}
    for q in groups:
        if len(q)!=2:continue
        (i,a),(j,b)=q
        if i==0:offs[j]=a-b
    assert len(offs)==3
    T=[]
    for q in groups:
        if len(q)==2:
            (i,a),(j,b)=q
            if i and j:cycle=offs[i]+a-offs[j]-b
        else:
            u=np.array([offs[i]+a for i,a in q])
            T.extend(u[1:]-u[0])
    return cycle,np.asarray(T)
def remainder(a,b):
    while a.bit_length()>=b.bit_length():a^=b<<(a.bit_length()-b.bit_length())
    return a
def div(a,b):
    while b:a,b=b,remainder(a,b)
    return a
@lru_cache(None)
def kernel(L,i,j):
    return div((1<<L)^1,1^(1<<i)^(1<<j))
def rank(V,e,L,fields):
    n=len(fields)
    result=[]
    for side in (0,1):
        c,T=companion(e,V,side)
        r=np.gcd(L,fields@c)
        k=np.zeros(n,np.int32)
        # Any trinomials restrict this dimension to zero if r is a power of two.
        live=np.flatnonzero((r&(r-1))!=0)
        rel=(fields[live]@T.T%r[live,None]).tolist()
        for idx,(a,b,c,d,f,g)in zip(live.tolist(),rel):
            u=int(r[idx]);b0=kernel(u,a,b)
            if b0==1:continue
            b1=div(b0,kernel(u,c,d))
            if b1==1:continue
            k[idx]=div(b1,kernel(u,f,g)).bit_length()-1
        result.extend([k,r])
    return np.array(result).T
def example(t,L,z):
    F=family()[t];e=template(F['i']);V=np.array(F['basis'])
    j=(V@np.array(z)%L).tolist()
    return dict(family='masked',L=L,mx=3,mz=3,cols=6,
                ex=[[e[i][0],e[i][1],j[i]]for i in range(15)],
                ez=[[e[i][0]-3,e[i][1],j[i]]for i in range(15,30)])
@lru_cache(None)
def goals():
    by=np.full((421,421),11,int)
    # Freeze the original comparison even if subsequent discoveries
    # remove a point from the frontier. Check all incumbents afresh.
    incumbents=read(D/'baseline.json')
    current=[[int(v[a]) for a in ('n','k','d')]for f in (OUT/'frontier.csv',OUT.parent/'public_census.csv')
             for v in csv.DictReader(f.open())if int(v.get('max_check',5))<=5]
    for n,k,d in incumbents:
        assert any(a<=n and b>=k and c>=d for a,b,c in current)
    for v in csv.DictReader((OUT.parent/'public_census.csv').open()):
        if int(v.get('max_check',5))<=5:incumbents.append([int(v[a])for a in ('n','k','d')])
    for n,k,d in incumbents:by[n:,:k+1]=np.maximum(by[n:,:k+1],d)
    return by+1
def candidates(t,L,check=True):
    F=family()[t];e=template(F['i']);V=np.asarray(F['basis'])
    rad=tuple(gcd(L,w)for w in F['diag'])
    v=projective(L,rad)
    counts=Counter(primitive=len(v))
    if not v.size:return counts,[]
    b=np.asarray(list(bad(e)))@V
    U=v[(v@b.T%L!=0).all(axis=1)]
    counts['simple']=len(U)
    if not len(U):return counts,[]
    R=rank(V,e,L,U);k=R[:,0]+R[:,2]
    if check:
        for j in (0,len(R)//2,len(R)-1):
            x,z,_=construct(example(t,L,U[j]))
            assert not (x@z.T%2).any()
            assert [len(u)-gf2_rank(u)for u in (x,z)]==R[j,[0,2]].tolist()
    counts['positive']=int((k>0).sum())
    # The cycle-indicator subspaces give d <= 3L / max(g_X,g_Z)
    # for k>0. A one-dimensional row relation space would consist
    # of constants on each row orbit, impossible at odd column degree.
    assert not (k==1).any()
    goal=goals()[6*L,k]
    a=np.flatnonzero((k>=2)&(np.maximum(R[:,1],R[:,3])*goal<=3*L))
    rows=[[t,L,b,int(k[j]),int(goal[j]),r]for j,b,r in zip(a,U[a].tolist(),R[a].tolist())]
    counts['consider']=len(rows)
    return counts,rows
def batch(save=False,check=False):
    start=time.monotonic();data=[];stat=[]
    for t,F in enumerate(family()):
        tot=Counter();prev=len(data)
        for L in range(17,71):
            st,rows=candidates(t,L,check)
            tot+=st;data.extend(rows)
        stat.append(dict(t=t,i=F['i'],j=F['j'],**tot))
        print('three',t,F['i'],F['j'],dict(tot),Counter(x[3]for x in data[prev:]),round(time.monotonic()-start,1),flush=True)
    print('total',len(data),Counter(x[3]for x in data),flush=True)
    f=D/'budget.json'
    if save:put(f,stat)
    else:assert read(f)==stat
    return data
if __name__=='__main__':batch('save'in sys.argv,'check'in sys.argv)
