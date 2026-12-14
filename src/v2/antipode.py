"""Coupled quartet bounds on nonzero and zero horizontal projections."""
from quartet_forms import *
def verify(s):
    p,q=get(s);m=np.eye(s,dtype=np.uint8);m[p,np.arange(s)]=1;m[q,np.arange(s)]=1
    for a in [m,m.T]:
        D=np.array([[w>>i&1 for i in range(s)] for w in kernel(a.T)])
        for w in kernel(a):
            if w.bit_count()!=4:continue
            f=[i for i in range(s) if w>>i&1]
            hh=[np.flatnonzero(a[:,i]*a[:,j])[0] for i,j in combinations(f,2)]
            assert len(set(hh))==6
            # No chord-supported nonzero mask belongs to im(A0).
            assert all(np.any((D[:,hh[3:]]@v)%2) for v in itertools.product(range(2),repeat=3) if any(v))
def metric(L):
    t=np.full((L,L,L),255,np.uint8);t[0,0,0]=0
    wave=np.zeros_like(t,bool);wave[0,0,0]=True;k=0
    while np.any(wave):
        k+=1;live=np.zeros_like(wave)
        for v in [(1,0,0),(0,1,0),(0,0,1),(1,1,0),(-1,0,1),(0,-1,-1)]:
            for u in (1,-1):live|=np.roll(wave,tuple(u*t for t in v),axis=(0,1,2))
        wave=live&(t==255);t[wave]=k
    assert t.max()==L-(L%2)
    return t
def table(L):
    f=1 if L%2 else 2
    c=metric(L)
    step=2//f;P=step*L
    T=metric(P) if P!=L else c
    bound=4+c
    for v in itertools.product(range(2),repeat=3):
        if any(v):
            bound=np.minimum(bound,8+f*np.roll(T,tuple(i*(P//2) for i in v),axis=(0,1,2))[::step,::step,::step])
    return bound
def check_walk(L):
    s=np.arange(L)[None,:];m=2*L
    a=np.arange(m)[::1 if L%2 else 2]
    v=(2*s-a[:,None])%m<L
    assert np.array_equal(np.roll(v,1,axis=1),np.roll(v,-(2 if L%2 else 1),axis=0))
    assert np.array_equal(~v,np.roll(v,len(a)//2,axis=0))
    u=np.abs(a[:,None]-a)
    assert np.array_equal(np.sum(v[:,None,:]!=v[None,:,:],axis=-1),np.minimum(u,m-u))
    assert np.all(np.sum(v!=np.roll(v,1,axis=1),axis=1)==2)
if __name__=='__main__':
 for s in [7,10]:verify(s)
 for L in range(12,31):
    check_walk(L);t=table(L);print(L,int(t.max()),int((t>=L).sum()),int((t>=L-1).sum()),int((t>=L-2).sum()))
