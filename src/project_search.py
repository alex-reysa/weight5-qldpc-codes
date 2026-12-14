from cyclic_search import sample
from multiprocessing import get_context
import time,json,sys

if __name__=='__main__':
    start=time.monotonic();jobs=[]
    for s in [9,10,11,12]:
        by={}
        for line in open(f'results/runs/proj{s}.txt'):
            k,p,q=line.split();k=int(k)
            by.setdefault(k,[]).append(tuple(tuple(int(i,16) for i in perm) for perm in [p,q]))
        for k,choices in by.items():
            for r in range(5,100//s+1):
                if k*r/s>5.55:jobs.append((s,r,k,choices,int(sys.argv[1]),1000*s+20*r+k))
    with get_context('fork').Pool(5) as pool,open('results/runs/highk.jsonl','w') as fp:
        for row in pool.imap_unordered(sample,jobs):
            print(json.dumps(row),file=fp,flush=True)
            print(row['s'],row['r'],row['best'],flush=True)
    print('seconds',time.monotonic()-start)
