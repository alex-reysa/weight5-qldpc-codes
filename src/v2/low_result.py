"""All simple irregular scalar products at the two strict score thresholds."""
from winding_extra import *
import low_replay,cubic_upper
from concurrent.futures import ThreadPoolExecutor
D=OUT/'search/lowdegree'
def instance(m,L,v):
    E,V=edge_ids(m);off=np.zeros(len(E),int);off[V]=v
    return dict(family='cycle',a=len(m),b=len(m.T),L=L,
        edges=[[i,j,int(w)]for (i,j),w in zip(E,off)])
def test_floors(lengths):
    tests=0
    for L in sorted(lengths):
        t=np.arange(-1,L)
        for j in range(1,L//2+1):
            f=math.gcd(j,L);a=np.arange(0,2*L,f)
            z=((j*t-a[:,None])//L)%2
            assert np.all(np.count_nonzero(np.diff(z,axis=1),axis=1)==j)
            assert np.array_equal((j*(t+L)-a[:,None])//L%2,z^(j%2))
            u=np.count_nonzero(z[:,1:]!=z[0,1:],axis=1)
            assert np.array_equal(u,np.minimum(a,2*L-a))
            tests+=1
    return tests
def verify(save=False,trial=False):
    col=preview() if trial else low_replay.verify()
    floor=test_floors(set(j for graph,m,ls in col for j,g in ls))
    counts=[];tasks=[]
    assert len(col)==300 and sum(len(a)for g,m,a in col)==1424
    for graph,m,L,g,d,x in summary(col):
        counts.append([graph,L,g,*d,len(x)])
        for h in x:tasks.append(([graph,L,*h.tolist()],instance(m,L,h),g))
    print('remaining',len(tasks),'floor identities',floor,flush=True)
    assert len(counts)==38 and len(tasks)==25
    stats=dict(floors=floor,counts=counts,totals=[sum(r[j]for r in counts)for j in (3,4,5,6)])
    if save:
        with ThreadPoolExecutor(3)as po:
            out=list(po.map(cubic_upper.short_cert,tasks))
        put(D/'witnesses.json',out);put(D/'counts.json',stats)
    assert stats==read(D/'counts.json')
    for task,r in zip(tasks,read(D/'witnesses.json'),strict=True):cubic_upper.check_cert(task,r)
    print('PASS simple irregular shifts',stats['totals'],flush=True)
if __name__=='__main__':verify('save'in sys.argv,'trial'in sys.argv)
