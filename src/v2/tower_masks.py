"""Small exact audit of nontrivial prime order covers of the two released masks."""
from tower import *
from frontier import census,frontier
import release
from cubic_upper import support
from concurrent.futures import ThreadPoolExecutor

def projective(p,k):
    for t in range(k):
        for v in itertools.product(range(p),repeat=k-1-t):
            yield (0,)*t+(1,)+v
def code(b,v):
    p=b['L'];mx=b['mx']
    e=np.array(b['edges'],int)
    sh=e[:,2:]@v%p
    a=np.column_stack([e[:,:2],sh])
    lo=a[:,0]<mx
    return dict(family='masked',L=p,cols=b['cols'],mx=mx,mz=b['mz'],
              ex=a[lo].tolist(),ez=(a[~lo]-[mx,0,0]).tolist())
def maskcases():
    for q in seeds():
        if q[0] not in ['mask_126_4_12','mask_144_4_13']:continue
        for row,b in spaces(*q):
            assert b['nv']==5
            for v in projective(b['L'],b['nv']):
                yield [q[0],b['L'],*v],code(b,v)
def solve_one(args):
    label,spec=args
    x,z,_=construct(spec);a=[]
    for key,c,s in sectors(x,z):
        w=solve(x,z,key)
        a.append(sorted(w['witness']))
        if w['exact_distance']<12:break
    return [label,w['k'],a]
def audit(save=False):
    f=D/'covers.json'
    tasks=list(maskcases());assert len(tasks)==183
    if save:
        with ThreadPoolExecutor(3)as p:put(f,list(p.map(solve_one,tasks)))
    stats=Counter();zbest=Counter()
    records=[]
    for (label,spec),(t,k,a) in zip(tasks,read(f),strict=True):
        x,z,_=construct(spec);q=graph(x,z)
        assert label==t and k==q['k']
        for (b,c,s),w in zip(sectors(x,z),a):support(c,s,w)
        d=min(map(len,a));stats[tuple(t[:2]),k]+=1
        zbest[tuple(t[:2]),k]=max(zbest[tuple(t[:2]),k],d)
        records.append((q['n'],k,d))
    old=set(census())|set(map(release.codekey,release.products()))
    new=[p for p in frontier(set(records)|old)if p not in old and p[2]>=12]
    print(stats,zbest,'new',new,flush=True)
    assert not new
if __name__=='__main__':audit('save'in sys.argv)
