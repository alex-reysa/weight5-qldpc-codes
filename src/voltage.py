"""Check high-cost four-fibre solutions by full-matrix ISD and a decision search."""
from lifts import *
from refine import sparse
from exact import orbit_reps,tests,exclude
from multiprocessing import get_context
from pathlib import Path
import time,json,sys

out=Path('results/runs')
p=[1,2,3,4,0,6,7,8,9,5]
q=[3,5,6,8,9,0,4,2,1,7]

def goal(r):return 2*r-2 if 'max' in sys.argv else 16

def construct(v):
    r=v['r'];a,b=v['shifts']
    u=lift(range(10),[1]*10,r)
    x,z=pair(np.eye(len(u),dtype=np.uint8)^matrix(lift(p,a,r))^matrix(lift(q,b,r)),u)
    return x,z,u
def screen(job):
    r,i,line=job
    t,*a=map(int,line.split())
    v=dict(r=r,i=i,shifts=[a[:10],a[10:]],k=8,n=40*r,w=5,quartet_cost=t)
    x,z,u=construct(v)
    d=min(4+2*t,2*r)
    for trials,deep in [(10,False),(45,False),(100,True)]:
        for h,s in [(x,z),(z,x)]:
            d=min(d,fast.isd(h,s,trials=trials,goal=goal(r),seed=i+101+trials,deep=deep)[0])
            if d<=goal(r):return d,None
    n=40*r
    assert n-fast.rank(x)-fast.rank(z)==8 and not np.any(x@z.T%2)
    perm=[j*len(u)+int(y) for j in range(4) for y in u]
    roots=orbit_reps(n,[perm],x,z)
    for h,s in [(z,x),(x,z)]:
        low,nodes=exclude(h,s,goal(r)+1,roots)
        if low:return len(low),None
    return d,v
if __name__=='__main__':
    ts=time.monotonic()
    jobs=[]
    tag='max' if 'max' in sys.argv else 'voltage'
    for r in map(int,sys.argv[2:] if tag=='max' else sys.argv[1:]):
        lines=(out/f'{tag}{r}.txt').read_text().splitlines()
        jobs+=[(r,i,line) for i,line in enumerate(lines)]
    cnt=Counter()
    with get_context('fork').Pool(4) as pool,open(out/(tag+'.jsonl'),'w') as fp:
        for d,v in pool.imap_unordered(screen,jobs,chunksize=3):
            cnt[d]+=1
            if v:
                print(json.dumps(v),file=fp,flush=True)
                print(v,d,flush=True)
            if sum(cnt.values())%300==0:print(cnt,time.monotonic()-ts,flush=True)
    print('FINAL',cnt,time.monotonic()-ts)
