"""Boundary cuts. A candidate dropping check type X risks the Z distance, and conversely."""
import json,time,sys,random
from collections import Counter
from multiprocessing import get_context
from pathlib import Path
from tiles import *
from refine import css

def explore(job):
    spec,d,w,seed,trials=job
    t=time.monotonic();rng=random.Random(seed)
    x,z,pos=build(spec)
    labels=list(range(len(pos)));k=len(pos)-fast.rank(x)-fast.rank(z)
    bx,by=spec['bx'],spec['by'];cuts=[];stats=Counter()
    seen=set()
    while True:
        options=[]
        for axis,H in [('X',x),('Z',z)]:
            for j in np.flatnonzero((H.sum(0)==1)|(H.sum(0)==2)):
                q=labels[j]
                if (axis,q) in seen:continue
                _,a,b=pos[j]
                if min(a,spec['lx']-1-a,b,spec['ly']-1-b)>=max(bx,by)-1:continue
                options.append((int(H[:,j].sum()),axis,q,j))
        if not options:break
        rng.shuffle(options)
        if seed%2:options.sort(key=lambda o:o[0])
        done=False
        for deg,axis,q,j in options:
            result=shorten(x,z,pos,j,axis,bx,by,w)
            if result is None:continue
            u,v=result
            if len(pos)-1-fast.rank(u)-fast.rank(v)!=k:continue
            check,stab=(u,v) if axis=='X' else (v,u)
            ub=fast.isd(check,stab,trials=trials,goal=d-1,deep=False,seed=seed+q+1)[0]
            if ub<d:
                stats['lost']+=1;seen.add((axis,q));continue
            x,z=u,v;labels.pop(j);pos=np.delete(pos,j,axis=0)
            cuts.append((axis,q));stats['r'+str(deg)]+=1
            done=True;break
        if not done:break
    spec={**spec,'cuts':cuts}
    return dict(spec=spec,k=k,n=len(pos),stats=dict(stats),target=d,seed=seed,seconds=time.monotonic()-t)

if __name__=='__main__':
    start=time.monotonic();jobs=[]
    for name,d in [('B4',13),('B3',14)]:
        for i in range(int(sys.argv[1])):
            jobs.append((base(name),d,8,99174+i,int(sys.argv[2])))
    with get_context('fork').Pool(9) as pool,open('results/runs/grafts.jsonl','w') as f:
        for a in pool.imap_unordered(explore,jobs):
            print(json.dumps(a),file=f,flush=True)
            print(a['k'],a['n'],a['seed'],a['stats'],a['seconds'],flush=True)
    print('seconds',time.monotonic()-start)
