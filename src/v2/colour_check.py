"""Require explicit logical witnesses in the full, unprojected binary array."""
import json
from colour_search import *
from cubic_upper import support
from concurrent.futures import ThreadPoolExecutor
def test(q):
    s,L,g,i,r=q
    X,Z=parameters(s,L,r)
    a=[]
    for key in 'XZ':
        v=solve(X,Z,key,timeout=2400)
        a.append(sorted(v['witness']))
        if len(a[-1])<g:break
    return [i,r,a]
def run(key,save=False,limit=None,workers=4):
    d=read(B/(key+'.json'));hit=d['hits'][:limit];s,L,g=[d[k]for k in ('s','L','g')]
    target=B/(key+'.jsonl')
    tasks=[(s,L,g,j,v)for j,v in enumerate(hit)]
    t=time.monotonic();cnt=Counter()
    if save:
        start=sum(1 for a in open(target))if target.exists()else 0
        with ThreadPoolExecutor(workers)as po,open(target,'a')as fp:
            for i,r,w in po.map(test,tasks[start:]):
                print(json.dumps([i,r,w]),file=fp,flush=True)
                x=min(map(len,w));cnt[x]+=1
                if x>=g:print('HIT',key,i,r,x,flush=True)
                if i%25==24:print(key,i+1,cnt,round(time.monotonic()-t,2),flush=True)
    cnt.clear()
    for (_,_,_,j,v),(i,r,w) in zip(tasks,map(json.loads,open(target)),strict=True):
        assert j==i and r==v
        X,Z=parameters(s,L,r)
        for a,(C,S)in zip(w,[(Z,X),(X,Z)]):support(C,S,a)
        cnt[min(map(len,w))]+=1
    print(key,'total',len(hit),cnt,round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':
    for key in sys.argv[1:]:run(key,True)
