"""Exact greedy deletion pass using the dropped parity constraint as a hitting set."""
import json,sys,time,random
from pathlib import Path
from multiprocessing import get_context
from tiles import *
from exact import exclude
from refine import css

def prune(job):
    spec,d,seed,w=job
    t=time.monotonic();rng=random.Random(seed);hints=spec.get('cuts',[])
    spec={**spec,'cuts':[]}
    x,z,pos=build(spec);labels=list(range(len(pos)));k=len(pos)-fast.rank(x)-fast.rank(z)
    bx,by=spec['bx'],spec['by'];seen=set();nodes=0;deg2=0;attempts=0
    while True:
        options=[]
        for axis,H in [('X',x),('Z',z)]:
            for j in np.flatnonzero((H.sum(0)==1)|(H.sum(0)==2)):
                q=labels[j]
                if (axis,q) in seen:continue
                _,a,b=pos[j]
                if min(a,spec['lx']-1-a,b,spec['ly']-1-b)>=max(bx,by)-1:continue
                options.append((axis,q,j))
        rng.shuffle(options)
        options.sort(key=lambda t:hints.index(list(t[:2])) if list(t[:2]) in hints else len(hints))
        for axis,q,j in options:
            result=shorten(x,z,pos,j,axis,bx,by,w)
            if result is None:continue
            u,v=result
            if len(pos)-1-fast.rank(u)-fast.rank(v)!=k:continue
            C=x if axis=='X' else z
            check,stab=(u,v) if axis=='X' else (v,u)
            pivot=C[np.flatnonzero(C[:,j])[0]]
            roots=np.flatnonzero(np.delete(pivot,j))
            attempts+=1
            # An error of weight <d in this sector must anticommute with
            # the deleted check when extended by zero, hence hit its support.
            if len(roots):
                bad,count=exclude(check,stab,d-1,roots)
                nodes+=count
                if bad:
                    seen.add((axis,q));continue
            deg2+=int(C[:,j].sum()==2)
            x,z=u,v;labels.pop(j);pos=np.delete(pos,j,axis=0)
            spec['cuts'].append([axis,q]);break
        else:break
    return dict(spec=spec,k=k,n=len(pos),r2=deg2,target=d,seed=seed,attempts=attempts,nodes=nodes,seconds=time.monotonic()-t)

if __name__=='__main__':
    start=time.monotonic()
    jobs=[(a['spec'],a['target'],a['seed'],8) for a in map(json.loads,open('results/runs/grafts.jsonl'))]
    with open('results/runs/polished.jsonl','w') as out,get_context('fork').Pool(9) as pool:
        for a in pool.imap_unordered(prune,sorted(jobs,key=lambda v:v[1])):
            print(json.dumps(a),file=out,flush=True)
            print(a['n'],a['k'],a['r2'],a['seed'],a['seconds'],flush=True)
    print('seconds',time.monotonic()-start)
