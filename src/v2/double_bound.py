"""Upper screens for repeated incidences in a cubic cyclic product."""
from irreg_lift import cases
from bases import *
from math import isqrt
from functools import cache
from collections import defaultdict
from fractions import Fraction
def gate(s,k,L):
    return max(12,1+isqrt((12*s*L//k) if 2*s*L<=300 else (44*s*L//(3*k))))
def mode(p,q):
    if p==q:return 3 if p else 0
    if p and q:return 4
    return 1 if p else 2
@cache
def table(L,m):
    t=np.arange(L//2+1)
    ans=np.full((len(t),len(t)),L,int)
    if m in (1,3,4):np.minimum(ans,2+L-t[:,None],out=ans)
    if m in (2,3,4):np.minimum(ans,2+L-t,out=ans)
    p,q=[(0,0),(1,0),(0,1),(1,1),(1,2)][m]
    for j in range(1,L//2+1):
        u=(j*t)%(2*L);d=np.minimum(u,2*L-u)
        for x,y in product(range(2),repeat=2):
            if j%2 or (p*x)^(q*y):
                np.minimum(ans,2*j+(L-d if x else d)[:,None]+(L-d if y else d),out=ans)
    return ans[1:,1:]
def pairdata(m):
    out=[];I,J=np.where(m==2);h=len(I)
    for X,D in [(m,list(J)),(m.T,list(I))]:
        W=kernel(X.T%2)
        M=[int((X[:,c]==2).argmax()) for c in D]
        R=[int((X[:,c]==1).argmax()) for c in D]
        u=[sum(1<<j for j,x in enumerate(W) if (x>>r)&1)for r in M]
        for i,j in combinations(range(h),2):
            if R[i]==R[j]:out.append((i,j,mode(u[i],u[j])))
    return out
def triple(m):
    for X in [m,m.T]:
        for i,j in combinations(range(len(m)),2):
            if int(X[i].max())==1 and int(X[i].sum())==3 and np.array_equal(X[i],X[j]):return True
    return False
def possible(p,L,g):
    masks={}
    for i,j,k in p:
        if (i,j) not in masks:masks[i,j]=table(L,k)>=g
        else:masks[i,j]&=table(L,k)>=g
        if not masks[i,j].any():return False
    H=sorted({q for r in masks for q in r},key=lambda t:-sum(t in e for e in masks))
    def dfs(row):
        if len(row)==len(H):return True
        i=H[len(row)]
        opts=np.ones(L//2,bool)
        for j,d in row.items():
            if (i,j) in masks:opts&=masks[i,j][:,d]
            elif (j,i) in masks:opts&=masks[j,i][d]
        return any(dfs({**row,i:x}) for x in np.flatnonzero(opts))
    return dfs({})
def analyze():
    num=Counter();surv=Counter();details={}
    for i,m,k,multi in cases():
        s=len(m)
        if not multi:continue
        assert k<=s
        P=pairdata(m);T=triple(m);h=np.count_nonzero(m==2)
        for L in range(12,211//s+1):
            if s*L>210:continue
            g=gate(s,k,L)
            if g>L or (T and g>2+2*L//3):continue
            num[s,k]+=1
            if not possible(P,L,g):continue
            details.setdefault(i,[s,k,len(P),T,h,P,m.tolist(),[]])[-1].append(L)
            surv[s,k]+=1
    print(num,surv,len(details))
    for i,(s,k,q,t,h,P,m,o) in list(details.items())[:23]:
        print(i,s,k,h,'pairs',P,'twin',t,'L',min(o),max(o),len(o))
    Path('results/v2/search/double-filters.json').write_text(json.dumps(details,default=int))
if __name__=='__main__':analyze()
