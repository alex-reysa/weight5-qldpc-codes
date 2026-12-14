"""Vertical cycles of two sizes. A wrap between an L-cycle and a 2L-cycle
uses an entire congruence class. Matrix entries commute with simultaneous
shifts even when the two vertical permutation orbits have different size."""
import numpy as np
def unequal(spec):
    lens=spec['lengths'];ptr=np.cumsum([0,*lens]);m=sum(lens)
    A=np.zeros((m,m),np.uint8);B=np.eye(m,dtype=np.uint8)
    for i,j,u in spec['arcs']:
        L=np.gcd(lens[i],lens[j])
        A[ptr[i]:ptr[i+1],ptr[j]:ptr[j+1]]^=((np.arange(lens[i])[:,None]-np.arange(lens[j])[None,:])%L==u).astype(np.uint8)
    for i,L in enumerate(lens):
        t=np.arange(L)
        B[ptr[i]+(t+1)%L,ptr[i]+t]=1
    assert np.array_equal(A@B%2,B@A%2)
    return np.column_stack([A,B]),np.column_stack([B.T,A.T]),None
def make(L,t):
    r=len(t)//3
    return dict(family='unequal',lengths=[2*L]*r+[L]*(3*r),arcs=[[r+i,r+i,0] for i in range(3*r)]+[[i//3,r+i,a] for i,(a,j) in enumerate(t)]+[[r+i,j,0]for i,(a,j)in enumerate(t)])
if __name__=='__main__':
    from codes import graph,solve
    for l in [9,12,15,16,18,21,25,30,35,40,42]:
        for a,b in [(l//3,2*l//3),(5%l,8%l),(1,2)]:
            spec=make(l,[(j,0)for j in (0,a,b)])
            x,z,_=unequal(spec);st=graph(x,z)
            d=solve(x,z,'X')['exact_distance']
            print(l,a,b,st['k'],d,d*d*st['k']/st['n'],flush=True)
