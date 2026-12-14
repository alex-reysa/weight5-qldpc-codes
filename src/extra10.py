"""Two transitive five-point blocks with independent cyclic shifts and a block swap."""
from lifts import *
from itertools import product
from actions import closure
from multiprocessing import get_context
from exact import exclude,orbit_reps
from pathlib import Path
import json,sys,time,math
out=Path('results/runs')
cycle=[0,1,5,6,9,8,7,2,3,4]
base=list(range(10))
def perm(cycles):
    p=list(range(10))
    for t in cycles:
        for i,j in zip(t,t[1:]+[t[0]]):p[i]=j
    return p
P=perm([cycle])
Q=perm([[0,3,7,9,5],[1,2,6,4,8]])
def construct(r,a,b,c):
    x=lift(P,[a*(cycle.index(i)%2) for i in base],r)
    y=lift(Q,[[b,c][cycle.index(i)%2] for i in base],r)
    u=lift(base,[1]*10,r)
    return x,y,u
def trial(job):
    r,a,b,c=job
    i,j,u=construct(*job)
    target=19 if r==10 else 2*r
    x,z=pair(np.eye(10*r,dtype=np.uint8)^matrix(i)^matrix(j),u)
    assert 40*r-fast.rank(x)-fast.rank(z)==8
    d=2*r
    for h,s in [(z,x),(x,z)]:
        d=min(d,fast.isd(h,s,trials=22,deep=False,goal=target-1)[0])
        if d<target:return d,None
    perms=[[v*len(u)+int(y) for v in range(4) for y in u]]
    roots=orbit_reps(40*r,perms,x,z)
    for h,s in [(z,x),(x,z)]:
        low,nodes=exclude(h,s,target-1,roots)
        if low:return len(low),None
    G=closure([t.astype(np.int32) for t in [i,j]])
    return d,dict(r=r,shifts=[a,b,c],order=len(G) or '>1500',n=40*r,k=8,w=5)
if __name__=='__main__':
    start=time.monotonic();jobs=[];cnt=Counter()
    for r in (10,):
        for v in product(range(r),repeat=3):
            if math.gcd(*v,r)!=1:continue
            if min(tuple(t*i%r for i in v) for t in range(r) if math.gcd(t,r)==1)!=v:continue
            jobs.append((r,*v))
    with get_context('fork').Pool(3) as pool,open(out/'extra10.jsonl','w') as fp:
        for job,(d,v) in zip(jobs,pool.imap(trial,jobs)):
            cnt[job[0],d]+=1
            if v:
                print(json.dumps(v),file=fp,flush=True)
                print(v,flush=True)
    print(cnt,'jobs',len(jobs),time.monotonic()-start)
