"""Gauge-fixed 3x3 voltage classes surviving six pair subcomplex tests."""
from pairs import *
import csv,collections
@lru_cache(None)
def actions():
    p=np.zeros((3,3,4),dtype=int);p[1:,1:]=np.eye(4,dtype=int).reshape(2,2,4)
    vs=[]
    for a in [p,p.swapaxes(0,1)]:
        for s in permutations(range(3)):
            for t in permutations(range(3)):
                d=a[list(s)][:,list(t)]
                eig=(d[1:,1:]+d[0,0]-d[1:,:1]-d[:1,1:]).reshape(4,4)
                vs.extend([eig,-eig])
    return np.asarray(vs)
def spec3(L,v):
    e=[0,0,0,0,v[0],v[1],0,v[2],v[3]]
    return dict(family='cycle',a=3,b=3,L=L,edges=[[i//3,i%3,t] for i,t in enumerate(e)])
def predicted(L,db):
    return max([12]+[q[2]+1 for q in db if q[0]<=6*L and q[1]>=4])
def design(L,bounds,g):
    rep=representatives(L)
    assert set(rep)==set(bounds)
    T=np.array([[bounds[canonical(L,i,j)] for j in range(L)] for i in range(L)],dtype=np.int32)
    i,j=np.indices((L,L));ret={}
    for a,b in rep:
        k=bounds[a,b]
        if k<g:continue
        # WLOG the first nonzero row of offsets is the least scoring pair.
        m=(T>=k)&(T[a,i]>=k)&(T[b,j]>=k)&(T[(a-i)%L,(b-j)%L]>=k)&(T[(a-b)%L,(i-j)%L]>=k)
        if not m.any():continue
        pairs=np.argwhere(m)
        v=np.column_stack([np.full(len(pairs),a),np.full(len(pairs),b),pairs])
        for q in range(0,len(v),512):
            imgs=actions()@v[q:q+512].T%L
            sig=np.min(np.array([L**3,L**2,L,1])[None,None,:]@imgs,axis=0)[0]
            for w in set(sig.tolist()):
                vals=(w//L**3,w//L**2%L,w//L%L,w%L)
                if vals in ret:assert ret[vals]==k
                ret[vals]=k
    return ret
def allrows(limit=71):
    groups=collections.defaultdict(dict)
    for r in map(json.loads,open(OUT/'search/pair-bounds.jsonl')):groups[r['L']][r['a'],r['b']]=r['d']
    from frontier import known
    db=known()|{(354,4,21),(392,4,22),(270,6,15)}
    for L in range(17,limit):
        g=predicted(L,db);v=design(L,groups[L],g)
        print(L,g,len(v),max(v.values(),default=0),collections.Counter(v.values()),flush=True)
        for t,bound in sorted(v.items()):
            yield dict(spec=spec3(L,t),label='complete3',bound=bound,goal=g,n=L*6,k=4,origin=[L,*t])
if __name__=='__main__':
    folder=OUT/'search/complete3';folder.mkdir(exist_ok=True)
    with open(folder/'hits.jsonl','w') as out:
        for r in allrows(int(sys.argv[1]) if len(sys.argv)>1 else 71):print(json.dumps(r),file=out)
