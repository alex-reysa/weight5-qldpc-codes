import json,time,random,math,sys
from multiprocessing import get_context
from pathlib import Path
from lifts import *

def sample(arg):
    s,r,k,choices,draws,seed=arg
    t=time.monotonic();rng=random.Random(seed);best=0;winner=None;hist=Counter();m=s*r
    u=lift(range(s),[1]*s,r);i=np.arange(m)
    for trial in range(draws):
        p,q=rng.choice(choices)
        shifts=[rng.choices(range(r),k=s) for _ in range(2)]
        a,b=lift(p,shifts[0],r),lift(q,shifts[1],r)
        if fast.gram(np.stack([i,a,b],axis=1))<0:
            hist['gram']+=1;continue
        A=matrix(i)^matrix(a)^matrix(b)
        x,z=pair(A,u)
        d=2*r
        for H,S in [(z,x),(x,z)]:
            d=min(d,fast.isd(H,S,trials=6,deep=False,goal=best,seed=trial+1)[0])
            if d<=best:break
        if d>best:
            for H,S in [(x,z),(z,x)]:
                d=min(d,fast.isd(H,S,trials=120,goal=best,seed=trial+71)[0])
                if d<=best:break
        hist[str(d)]+=1
        if d>best:
            best=d
            winner=dict(n=4*m,k=k,r=r,p=p,q=q,shifts=shifts,upper=d,Q_upper=k*d*d/(4*m))
    return dict(s=s,r=r,k=k,best=winner,seed=seed,attempts=draws,stages=dict(hist),elapsed=time.monotonic()-t)

if __name__=='__main__':
    start=time.monotonic()
    jobs=[]
    for s in (6,7,8):
        by={}
        for k,p,q in project(s):
            by.setdefault(k,[]).append((p,q))
        for k,choices in by.items():
            for r in range(5,min(16,96//s)+1):
                if k*r/s>=5.55 or k>=8:
                    jobs.append((s,r,k,choices,int(sys.argv[1]),10000*s+100*r+k))
    with get_context('fork').Pool(11) as pool,open('results/runs/cyclic.jsonl','w') as f:
        for row in pool.imap_unordered(sample,jobs):
            print(json.dumps(row),file=f,flush=True)
            print(row['s'],row['r'],row['k'],row['best'],flush=True)
    print('seconds',time.monotonic()-start)
