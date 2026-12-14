"""Replay the finite score theorem with reflection permitted at every simple incidence."""
from dihedral_six import collect,prune
from dihedral_solve import *
from codes import read,put,gf2_rank
DATA=OUT/'search/dihedral.json'
def brute(name,v,L,shifts):
    # Cross-check both sector conventions against explicit vertices and edges,
    # without relying on any tree integrations, or on the interval algebra.
    m,E,V,A=di.profile(name);s=len(m)
    y=A@shifts;neg=A@v%2
    x,z=di.matrices(s,L,[(i,j,y[i,j],neg[i,j])for i,j in E])
    assert not (x@z.T%2).any()
    assert 2*s*L-gf2_rank(x)-gf2_rank(z)==2*(s-gf2_rank(m))
    J=(-np.arange(L))%L
    def rev(t):return t.reshape(s,L,s,L)[:,J,:,:][:,:,:,J].reshape(t.shape)
    sites=np.arange(L);f=math.gcd(2,L)
    intervals=(2*sites-np.arange(0,2*L,f)[:,None])%(2*L)<L
    count=0
    for ref,(key,R) in zip(di.cards(name),di.linear(name,v),strict=True):
        tr,q,t,h,masks,C=ref
        U,V=(x[:,:s*L],z[:,s*L:].T) if not tr else (rev(z[:,s*L:]),rev(x[:,:s*L].T))
        def plate(M,i,j):return M[L*i:L*(i+1),L*j:L*(j+1)]
        w=len(q)
        T=np.indices((L,)*w).reshape(w,-1)
        I=np.indices((len(intervals),)*w).reshape(w,-1)
        dist,costs=0,[]
        for a,b,i in t+h:
            r1,r2=[plate(U,i,q[j]).argmax(0)[T[j]] for j in (a,b)]
            d=np.abs(r1-r2);dist=dist+np.minimum(d,L-d)
            p1,p2=[(intervals@plate(V,i,q[j]).T)[I[j]] for j in (a,b)]
            costs.append(np.count_nonzero(p1!=p2,axis=1))
        r=min(int(sum(L-row if bit else row for bit,row in zip([0]*len(t)+list(mask),costs)).min())for mask in masks)
        direct=min(w+int(dist.min()),2*w+r)
        expected=int(di.bound(key,L)[tuple((R@np.r_[shifts,1])%L)])
        assert direct==expected,(name,v,L,direct,expected)
        count+=1
    return count

def verify(save=False):
    counts={};rng=np.random.default_rng(38127);ntest=0
    for name in NAMES:
        m,E,V,A=di.profile(name)
        signs=di.signreps(name)
        assert sum(n for v,n in signs)==2**len(V)-1
        assert len(V)==len(m)+1
        counts[name]=len(signs)
        for L in (5,6,7):
            v=signs[int(rng.integers(len(signs)))][0]
            ntest+=brute(name,v,L,rng.integers(L,size=len(V)))
    print('signed lift checks',ntest,counts,flush=True)
    # On the six-row twin support an orientable pair is covered directly
    # by cubic_upper.triple and class_bound.consistency.
    assert sum(counts.values())==237
    total=0;report=[]
    for name,v,L,g,h in collect():
        if h:
            assert name=='a6_5'
            assert not prune(name,tuple(v),L,g,h)
        report.append([name,v,L,g,len(h)])
        total+=len(h)
    x=dict(orbits=counts,direct_checks=ntest,remaining=report,six_tests=total)
    assert len(report)==49 and total==172160,(len(report),total)
    if save:put(DATA,x)
    assert x==read(DATA)
    print('PASS signed cycle score bound',len(report),'cases',total,'final classes',flush=True)
if __name__=='__main__':verify('save'in sys.argv)
