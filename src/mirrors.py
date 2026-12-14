"""Coset mirrors on C_r wr S_s acting on s fibres of r points."""
import json,random,time,sys
from collections import Counter
from multiprocessing import get_context
import numpy as np
from lifts import matrix,lift
import fast

def construct(spec):
    r,s=spec['r'],spec['s']
    j=(np.arange(s)[:,None]*r+(-np.arange(r))%r).ravel()
    A=np.bitwise_xor.reduce([matrix(lift(p,t,r)) for p,t in spec['A']])
    B=np.bitwise_xor.reduce([matrix(lift(range(s),[i]*s,r)) for i in spec['B']])
    # A J and B J are symmetric, A B = B A, so A (B J)^T = A B J = (B J) A^T.
    return np.column_stack((A,B[:,j]))

def sample(arg):
    r,s,w,b,draws,seed=arg
    start=time.monotonic();rng=random.Random(seed);n=r*s;stats=Counter();wins={}
    for i in range(draws):
        A=[]
        for _ in range(w-len(b)):
            p=list(range(s));t=[0]*s;rem=list(range(s));rng.shuffle(rem)
            while rem:
                u=rem.pop();v=rem.pop() if rem and rng.random()<0.77 else u
                p[u]=v;p[v]=u;t[u]=t[v]=rng.randrange(r)
            A.append((p,t))
        spec=dict(r=r,s=s,A=A,B=b);H=construct(spec);k=n-fast.rank(H)
        if k<3:continue
        stats['rank']+=1
        if fast.rank(H[:,:n])+fast.rank(H[:,n:])==n-k:continue
        if (H[:,:n]|H[:,n:]).sum(1).max()!=w:continue
        stats['mixed']+=1
        C=np.roll(H,n,axis=1);best=wins.get(k,{}).get('upper',0)
        d,_=fast.isd(C,H,trials=5,deep=False,goal=best,sym=True,seed=i+2)
        if d<=best:continue
        d=min(d,fast.isd(C,H,trials=120,deep=True,goal=best,sym=True,seed=i+101)[0])
        if d<=best:continue
        assert not np.any(H@C.T%2)
        wins[k]=dict(spec=spec,n=n,k=k,w=w,upper=d,Q_upper=k*d*d/n)
    return dict(r=r,s=s,w=w,b=b,draws=draws,stats=dict(stats),seed=seed,wins=wins,seconds=time.monotonic()-start)

if __name__=='__main__':
    start=time.monotonic();jobs=[]
    for w in (5,6):
        for r,b in ([(r,[0,1]) for r in [6,8,10,12,14,16,18]] if w==5 else
                    [(7,[0,1,3]),(9,[0,3,6]),(14,[0,1,3]),(14,[0,2,6]),(15,[0,1,4]),(21,[0,1,5]),(21,[0,3,9]),(24,[0,4,8]),(31,[0,2,5])]):
            for s in range(max(3,(59+r)//r),min(200//r,16)+1):
                jobs.append((r,s,w,b,int(sys.argv[1]),81713+len(jobs)))
    with open('results/runs/mirrors.jsonl','w') as out,get_context('fork').Pool(10) as pool:
        for res in pool.imap_unordered(sample,jobs):
            print(json.dumps(res),file=out,flush=True)
            print(res['r'],res['s'],res['w'],res['stats'],max((v['Q_upper'] for v in res['wins'].values()),default=0),flush=True)
    print('seconds',time.monotonic()-start)
