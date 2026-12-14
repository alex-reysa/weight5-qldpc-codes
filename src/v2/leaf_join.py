"""Restore the matching of double incidences to an unordered parity support."""
from leaf_filter import *
from scipy.linalg import block_diag
from dataclasses import dataclass
from collections import Counter
from math import comb,factorial
@dataclass
class Piece:
    rank:int
    mat:object
    active:set
    def __post_init__(self):
        self.p=sum(self.mat.shape)
        self.L=np.flatnonzero(self.mat.sum(1)==1).tolist()
        self.R=np.flatnonzero(self.mat.sum(0)==1).tolist()

def loadparts(v=None):
    if v is None:v=read(D/'trial2.json')
    return sorted([Piece(r,np.array(m,np.uint8),set(map(tuple,o)))for r,g,m,o in v],key=lambda t:(-t.rank,-t.p))
def packing(parts):
    sizes=list(totals(False));goals={u:set(gates(*u)) for u in sizes}
    # Further components have at most 4 vertices per rank and at least 2.
    def descend(start,r,p,items,a):
        if (r,p)in goals:
            pairs=a&goals[r,p]
            if pairs:yield tuple(items),tuple(sorted(pairs))
        if r>=7:return
        todo=[(R-r,P-p)for R,P in sizes if R>r and 2*(R-r)<=P-p<=4*(R-r)]
        if not todo:return
        for j in range(start,len(parts)):
            b=parts[j];t=b.rank
            if not any(t<=R and 2*(R-t)<=P-b.p<=4*(R-t)for R,P in todo):continue
            q=a&b.active if items else b.active
            if q:yield from descend(j,r+t,p+b.p,items+[j],q)
    yield from descend(0,0,0,[],set())
def oriented(parts,items):
    for z in itertools.product([0,1],repeat=len(items)-1):
        v=(0,)+z
        if any(items[i]==items[i-1]and v[i]<v[i-1]for i in range(1,len(v))):continue
        if any(v[i]and np.array_equal(parts[j].mat,parts[j].mat.T)for i,j in enumerate(items)):continue
        blocks=[parts[j].mat.T if t else parts[j].mat for j,t in zip(items,v)]
        a,b=[sum(len(getattr(parts[j],i if not t else 'R' if i=='L'else'L'))for j,t in zip(items,v))for i in ('L','R')]
        if min(a,b)<max(1,len(items)-1):continue
        yield blocks,a,b
def trial():
    v=loadparts();n=Counter();o=Counter();q=Counter();z=0;top=Counter()
    for idx,ls in packing(v):
        k=len(idx);n[k]+=1
        for blocks,a,b in oriented(v,idx):
            o[k]+=1
            c=sum(comb(a,j)*comb(b,j)*factorial(j)for j in range(max(1,k-1),min(a,b)+1))
            q[k]+=c
            top[(a,b)]+=c
    print('packings',n,'orientations',o,'matches',q,'top',top.most_common(6))
if __name__=='__main__':trial()
