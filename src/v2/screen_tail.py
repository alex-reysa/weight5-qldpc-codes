"""Last-pass upper witnesses for masks where an exact solve is unnecessary."""
from codes import *
from frontier import census
import fast
from collections import Counter
BASE=OUT/'search'
def oldtag(t):return {k['i']for k in map(json.loads,open(BASE/t/'short.jsonl')) if 'error' not in k}|{k['index'] for k in map(json.loads,open(BASE/(t+'-exact.jsonl')))}
def panels():
    return set(census())|{(v['n'],v['k'],v['d']) for v in map(read,(OUT/'codes').glob('*.json'))if all('nodes' in r for r in v['certification'].values())}
def tail(t='ringB'):
    seen=oldtag(t);base=panels()
    print(len(seen),'already screened',flush=True)
    path=BASE/t/'late.jsonl';done={r['i']for r in map(json.loads,open(path))} if path.exists()else set()
    stats=Counter()
    with open(path,'a')as f:
        for i,q in enumerate(map(json.loads,open(BASE/t/'hits.jsonl'))):
            if i in seen or i in done:continue
            x,z,_=construct(q['spec']);n,k=q['n'],q['k']
            bound=max([11]+[d for a,b,d in base if a<=n and b>=k])
            found=False
            for trials in (4,24,128):
                for j,c,s in sectors(x,z):
                    d,w=fast.isd(c,s,trials,goal=bound,seed=314159+i+trials)
                    if d<=bound:
                        hits=w.nonzero()[0].tolist();witness(c,s,hits,d)
                        stats[trials]+=1;print(json.dumps(dict(i=i,sector=j,w=hits,cutoff=bound)),file=f,flush=True)
                        found=True;break
                if found:break
            if not found:
                stats['open']+=1;print('open',i,n,k,bound,d,flush=True)
    print(stats,flush=True)
if __name__=='__main__':tail()
