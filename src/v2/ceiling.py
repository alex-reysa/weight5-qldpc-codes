"""Small closed list of possible improvements in the two K4 product families.
Every exclusion uses an explicit logical support, never just a solver status.
"""
from bound_classes import audit
from codes import *
from concurrent.futures import ThreadPoolExecutor,as_completed
from collections import Counter
import time
def test(arg):
    i,v=arg;x,z,_=construct(quartet(v))
    proofs=[]
    for key in 'XZ':
        r=solve(x,z,key,timeout=3600)
        proofs.append(dict(sector=key,d=r['exact_distance'],support=sorted(r['witness'])))
        if proofs[-1]['d']<v['goal']:break
    return dict(index=i,input=v,n=x.shape[1],k=r['k'],ds=[t['d'] for t in proofs],witnesses=proofs)
def run():
    inputs=[json.loads(t) for t in open(OUT/'search/ceiling.jsonl')];start=time.monotonic()
    dest=OUT/'search/ceiling-exact.jsonl';buckets=Counter()
    with ThreadPoolExecutor(7) as pool,open(dest,'w') as fp:
        for i,g in enumerate(as_completed(pool.submit(test,t) for t in enumerate(inputs))):
            r=g.result();print(json.dumps(r),file=fp,flush=True)
            buckets[(r['n'],min(r['ds']))]+=1
            if min(r['ds'])>=r['input']['goal']:print('GATE',r['n'],r['k'],r['ds'],r['index'],flush=True)
            if i%150==149:print(i+1,round(time.monotonic()-start,2),flush=True)
    print('done',time.monotonic()-start,sorted(buckets.items()))
if __name__=='__main__':run()
