"""Use complete local QEDist solves on a fixed stratum of the doubled-leaf probe.
One short X logical eliminates an input. Both sectors are solved on survivors.
The independent exclusion for each promoted code is recorded separately.
"""
from leaf_pair import *
from frontier import frontier
from concurrent.futures import ThreadPoolExecutor
import time,random,collections,hashlib,sys,json
XDIR=ROOT/'results/xiper_downloads'/tag
CS=[120,144,162,180,192,216,240,264,288,336,360,378,420]
def cutoff(L):return 12+sum(6*L>=n for n in CS)
def input_rows(sample):
    rows=collections.defaultdict(list)
    if sample:
        ids=list(range(815,819))
        if sample==2:ids+=list(range(823,827))
        for i in ids:
            f=XDIR/'points-audit'/str(i)
            assert read(f/'manifest.json')['result']=='passed'
            for a in (f/'out/hits.txt').read_text().splitlines():
                s,L,g,*r=map(int,a.split())
                assert cutoff(L)==g
                rows[L].append((L,g,*r))
    else:
        for r in parse():
            assert r[1]==cutoff(r[0])
            rows[r[0]].append(r)
    return rows
def select(tag0,count,lo,hi):
    data=input_rows(1 if tag0.startswith('preview')else 2 if tag0.startswith('half')else 0)
    rng=random.Random(21 if tag0=='preview' else 918342)
    v=[]
    for L in range(lo,hi+1):
        a=data.get(L,[])
        v+=rng.sample(a,min(count,len(a)))
    return v
def point(row):
    L,g,*args=row;x,z,_=construct(spec(L,*args))
    u=solve(x,z,'X')
    assert u['k']==2
    ds=[u['exact_distance']]
    w=[u['witness']]
    if ds[0]>=g:
        b=solve(x,z,'Z');ds.append(b['exact_distance']);w.append(b['witness'])
    return dict(row=row,ds=ds,ws=w)
def prior():
    return {tuple(r['row']):r for f in sorted(D.glob('stratum-*.jsonl'))for r in map(json.loads,f.open())}
def launch(t,count,lo,hi,workers=2):
    a=select(t,count,lo,hi)
    seen=prior()
    queue=[r for r in a if r not in seen]
    f=D/f'stratum-{t}.jsonl'
    meta=dict(tag=t,count=count,lo=lo,hi=hi)
    if f.exists():assert read(f.with_suffix('.json'))==meta
    else:put(f.with_suffix('.json'),meta)
    start=time.monotonic()
    print('retained',len(a),'to check',len(queue),'first sector',flush=True)
    with f.open('a')as t0,ThreadPoolExecutor(workers)as e:
        for i,r in enumerate(e.map(point,queue),1):
            print(json.dumps(r,separators=(',',':')),file=t0,flush=True)
            if i%200==0 or i==len(queue):print('checked',i,round(time.monotonic()-start,2),flush=True)
            if len(r['ds'])==2:print('tested',r['row'],r['ds'],flush=True)
    keep()
def keep():
    a=prior();good=collections.defaultdict(list)
    for q,v in sorted(a.items()):
        if len(v['ds'])==2 and min(v['ds'])>=q[1]:good[6*q[0],2,min(v['ds'])].append(q)
    print('audit',len(a),'two sectors',sum(len(v['ds'])==2 for v in a.values()),'kept',sum(map(len,good.values())),flush=True)
    for t in frontier(set(good)):
        print(t,len(good[t]),min(good[t]),flush=True)
    return good
if __name__=='__main__':
    if len(sys.argv)==1:keep()
    else:launch(sys.argv[1],*map(int,sys.argv[2:]))
