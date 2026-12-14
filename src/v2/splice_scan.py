"""Try the residual partial Fano assignments above the k=10 incumbent."""
from fano_piece import *
from splice import join
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
import random
def small(s,transpose):
    edges=[]
    for i,j,t in s['edges']:
        if transpose:i,j=j,i
        if j:edges.append([i,j-1,t])
    return dict(family='cycle',a=7,b=6,L=s['L'],edges=edges)
def restricted(job):
    L,g,h=job;sp=instance(L,h);ws=[]
    for flip in (False,True):
        a,b,_=construct(small(sp,flip));v=solve(a,b,'Z')
        ws.append(sorted(v['witness']))
        if len(ws[-1])<g:break
    return dict(h=h,w=ws,d=min(map(len,ws)))
def trial(job):
    j,v=job;x,z,_=construct(v['spec']);ds=[]
    for k in 'XZ':
        a=solve(x,z,k);assert a['k']==10;ds.append(a['exact_distance'])
        if ds[-1]<v['goal']:break
    return dict(input=v,n=x.shape[1],k=10,index=j,ds=ds,Qcap=10*min(ds)**2/x.shape[1])
def scan(L,g,pool):
    src=OUT/'search';piece=read(src/f'fano_parts_{L}_{g}.json')
    short=src/f'partial_{L}_{g}.jsonl';path=src/f'pairF{L}g{g}-exact.jsonl'
    rows=list(map(json.loads,open(short))) if short.exists() else []
    rng=random.Random(701+L*100+g);rng.shuffle(piece)
    n=len(piece) if (L,g)!=(15,13) else min(len(piece),260)
    with short.open('a') as fp:
        for r in pool.map(restricted,[(L,g,h) for h in piece[len(rows):n]]):
            print(json.dumps(r),file=fp,flush=True);rows.append(r)
    valid=[instance(L,w['h']) for w in rows if w['d']>=g]
    print(L,g,len(rows),Counter(v['d'] for v in rows),'eligible',len(valid),flush=True)
    if not valid:return False
    ids=[(i,i,rng.randrange(L)) for i in range(len(valid))]
    ids+=[(rng.randrange(len(valid)),rng.randrange(len(valid)),rng.randrange(L)) for i in range(100)]
    if len(valid)<10:ids+=list(product(range(len(valid)),range(len(valid)),range(L)))
    jobs=[]
    for i,j,t in dict.fromkeys(ids):
        sp=join(valid[i],valid[j],0,0,t)
        jobs.append(dict(label='pairF',goal=g,spec=sp,n=28*L,k=10,bound=L,origin=[L,g,i,j,t]))
    if path.exists():
        r=list(map(json.loads,open(path)))
        if any(min(v['ds'])>=g for v in r):return True
        first=len(r)
    else:first=0
    with open(path,'a') as fp:
        for pos in range(first,len(jobs),20):
            m=[]
            for r in pool.map(trial,list(enumerate(jobs))[pos:pos+20]):
                print(json.dumps(r),file=fp,flush=True);m.append(min(r['ds']))
            print('full',L,g,pos,len(m),max(m),flush=True)
            if max(m)>=g:return True
    return False
if __name__=='__main__':
    with ThreadPoolExecutor(2) as pool:
        a=scan(14,13,pool);b=scan(15,14,pool)
        if not (a or b):scan(15,13,pool)
