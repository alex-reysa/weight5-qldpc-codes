"""Regression tests independent of candidate data, including exhaustive small codes."""
from exact import parallel,tests,exclude
from css_verify import gf2_rank,gf2_nullspace,build_bb_code
from tile_search import mixed_fast
from tiles import mixed
from fast import rank,kernel,isd,gram
import numpy as np
from itertools import combinations
import time

def main():
    rng=np.random.default_rng(52617)
    for n in [1,3,63,64,65,97,128,192,360,384,396,512,648,768]:
        A=rng.integers(0,2,(min(n//2+1,90),n),dtype=np.uint8)
        B=kernel(A)
        assert n-len(B)==rank(A)==gf2_rank(A)
        assert not (A@B.T%2).any() and rank(B)==len(B)
    for n in [5,63,64,65,96,124,170,200,384]:
        a=rng.integers(0,2,(n-3,n),dtype=np.uint8)
        s=np.hstack((a,np.zeros_like(a)));c=np.roll(s,n,axis=1)
        d,v=isd(c,s,trials=5,sym=True,threads=2)
        assert d==np.count_nonzero(v[:n]|v[n:]) and not (c@v%2).any()
        assert rank(np.vstack([s,v]))==rank(s)+1
    for t in range(60):
        n=6+t%8
        c=rng.integers(0,2,(n//2,n),dtype=np.uint8)
        b=gf2_nullspace(c)
        s=(rng.integers(0,2,(len(b)-1,len(b)),dtype=np.uint8)@b)%2
        T=tests(c,s)
        for w in range(1,n+1):
            if any(not (c[:,r].sum(1)%2).any() and (T[:,r].sum(1)%2).any()
                   for r in combinations(range(n),w)):break
        if w>1:assert not parallel(c,s,w-1,workers=2)[0]
        assert len(parallel(c,s,w,workers=2)[0])==w
        assert len(exclude(c,s,w)[0])==w
    x,z=build_bb_code(6,6,[(3,0),(0,1),(0,2)],[(0,3),(1,0),(2,0)])
    for c,s in ((x,z),(z,x)):
        assert not parallel(c,s,5)[0] and len(parallel(c,s,6)[0])==6
        d,v=isd(c,s,trials=600,threads=12);assert d==6 and not (c@v%2).any()
    for _ in range(500):
        p=[tuple(map(int,row)) for row in rng.integers(0,4,(6,2))]
        assert mixed_fast(p[:3],p[3:])==mixed(p[:3],p[3:])
    print('GF(2), small exhaustive and symplectic tests, IBM72 and mixed volume passed')
if __name__=='__main__':main()
