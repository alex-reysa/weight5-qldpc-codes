"""Upper witnesses for the 3 x 3 complete binary projection.
Delete one horizontal fibre and the corresponding Z checks. Any Z logical
of the resulting 3 x 2 lift is also logical in the larger lift, since all
columns project onto the same vector 111 and the omitted coefficient must
be constant around the cycle to leave its horizontal support empty.
"""
from codes import *
from concurrent.futures import ThreadPoolExecutor,as_completed
import time
from functools import lru_cache
from itertools import permutations
def pair(L,a,b):
    return dict(family='cycle',a=3,b=2,L=L,edges=[[i,0,0] for i in range(3)]+[[i,1,j] for i,j in enumerate([0,a,b])])
def representatives(L):
    return [(a,a+b) for a in range(L//3+1) for b in range(a,(L-a)//2+1) if a+b<L]
def canonical(L,a,b):
    u,v=sorted([a%L,b%L]);s,t,_=sorted((u,v-u,L-v))
    return s,s+t
def calc(v):
    L,a,b=v;i=pair(L,a,b);x,z,_=construct(i);r=solve(x,z,'Z',timeout=800)
    return dict(L=L,a=a,b=b,d=r['exact_distance'],w=sorted(r['witness']))
def run():
    tasks=[(L,a,b) for L in range(17,71) for a,b in representatives(L)]
    dest=OUT/'search'/'pair-bounds.jsonl';todo=set(tasks)
    print('classes',len(tasks),flush=True)
    if dest.exists():todo-={(r['L'],r['a'],r['b']) for r in map(json.loads,open(dest))}
    start=time.monotonic()
    with ThreadPoolExecutor(3) as pool,open(dest,'a') as fp:
        for i,f in enumerate(as_completed(pool.submit(calc,v) for v in sorted(todo))):
            r=f.result();print(json.dumps(r),file=fp,flush=True)
            if i%500==499:print(i+1,r['L'],time.monotonic()-start,flush=True)
    print('finished',time.monotonic()-start)
if __name__=='__main__':run()
