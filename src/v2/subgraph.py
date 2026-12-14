"""Restriction to one projected circuit. Lifted witnesses give upper bounds
even after embedding when we quotient by the extra vertical image cycles.
"""
import double as db
from codes import *
from completions import gauge
from functools import lru_cache
from itertools import product,permutations
from concurrent.futures import ThreadPoolExecutor,as_completed
import math,time,collections
D=OUT/'search/subgraph'
ED=((0,1),(0,1),(0,2),(1,3),(2,3),(2,3))
CH=(1,4,5)
G=gauge(ED,4)
assert G[:,CH].tolist()==np.eye(3,dtype=int).tolist()
GB=tuple(map(tuple,G.tolist()))
def masklist(ex):
    return tuple(v for v in product(range(2),repeat=3) if any(v) and ''.join(map(str,v))!=ex)
@lru_cache(None)
def actions(ex):
    maps=[]
    for p in permutations(range(4)):
        for a in permutations(range(6)):
            if any(set(ED[a[i]])!={p[u],p[v]} for i,(u,v) in enumerate(ED)):continue
            R=np.zeros((6,6),int)
            for i,(u,v) in enumerate(ED):
                R[a[i],i]=1 if ED[a[i]][0]==p[u] else -1
            mat=G@R[:,CH]
            assert abs(round(np.linalg.det(mat)))==1
            if ex!='000':
                b=np.array(list(map(int,ex)))
                if not np.array_equal(mat@b%2,b):continue
            maps.extend([mat,-mat])
    return np.unique(maps,axis=0)
def mat(L,x,y,z,ex):
    shifts=[0,x,0,0,y,z]
    spec=dict(family='cycle',a=6,b=4,L=L,edges=[[i,j,d] for i,(u,v) in enumerate(ED) for j,d in [(u,0),(v,shifts[i])]])
    a,b,_=construct(spec)
    if ex!='000':
        h=np.zeros(10*L,np.uint8)
        for row,bit in zip(CH,ex):
            if int(bit):h[(row+4)*L:(row+5)*L]=1
        assert not (a@h%2).any()
        b=np.vstack([b,h])
    return a,b
def reps(L,g,ex):
    T=db.lookup(4,GB,masklist(ex),L)
    v=np.argwhere(T>=g)
    if not len(v):return np.zeros((0,3),int)
    images=(actions(ex)@v.T%L).transpose(0,2,1)
    assert (T[tuple(images.transpose(2,0,1))]==T[tuple(v.T)]).all()
    scores=images@np.array([L*L,L,1])
    return v[(v@np.array([L*L,L,1]))==scores.min(0)]
def target(s,L,k,num=722,den=100):
    return math.isqrt((num*s*2*L)//(den*k))+1
def select(name):
    for s,k,ex in [(9,6,'000'),(6,4,'110')]:
        for L in reversed(range(12,420//(2*s)+1)):
            g=target(s,L,k)
            if name=='near' and s==9:g=max(17,L-1)
            elif name=='inside':
                if 2*s*L>300:continue
                g=target(s,L,k,600)
            elif name=='near':continue
            if g>L:continue
            for w in reps(L,g,ex).tolist():yield L,*w,ex,g
def solve_one(v):
    L,x,y,z,ex,g=v;h,f=mat(L,x,y,z,ex)
    now=time.monotonic();r=solve(h,f,'Z',timeout=3600)
    d=r['exact_distance']
    assert d<=db.lookup(4,GB,masklist(ex),L)[x,y,z]
    return dict(input=v,d=d,support=sorted(r['witness']),seconds=time.monotonic()-now)
def work(name,workers=3):
    D.mkdir(exist_ok=True)
    tasks=list(select(name))
    count=collections.Counter((r[0],r[-1]) for r in tasks)
    print(name,len(tasks),sorted(count.items()),flush=True)
    start=time.monotonic();path=D/(name+'.jsonl')
    done={tuple(r['input']) for r in map(json.loads,open(path))} if path.exists() else set()
    mx={}
    with ThreadPoolExecutor(workers) as pool,open(path,'a') as f:
        for j,a in enumerate(as_completed(pool.submit(solve_one,v) for v in tasks if v not in done)):
            r=a.result();print(json.dumps(r),file=f,flush=True)
            u=r['input'][0]
            if r['d']>mx.get(u,0):
                mx[u]=r['d']
                print(j,r['input'],r['d'],round(r['seconds'],4),flush=True)
            if j%250==249:print(j+1,round(time.monotonic()-start,2),flush=True)
    print('done',time.monotonic()-start)
if __name__=='__main__':work(sys.argv[1],int(sys.argv[2]))
