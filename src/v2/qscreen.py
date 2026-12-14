import sys,json,time,collections
from concurrent.futures import ThreadPoolExecutor
from codes import *
def screen(v):
    sp=quartet(v) if 's' in v else v['spec']
    x,z,_=construct(sp)
    target=v.get('goal',v.get('bound',12))
    ds=[]
    for key in 'XZ':
        result=solve(x,z,key,timeout=150);ds.append(result['exact_distance'])
        if ds[-1]<target and 'both' not in sys.argv:break
    return dict(input=v,ds=ds,n=x.shape[1],k=result['k'],Qcap=result['k']*min(ds)**2/x.shape[1])
if __name__=='__main__':
    source=sys.argv[1];data=list(map(json.loads,open(source)))
    start=time.monotonic();hist=collections.Counter();best={}
    file=OUT/'search'/(sys.argv[2]+'.jsonl')
    with open(file,'w') as fp,ThreadPoolExecutor(6) as pool:
        for i,r in enumerate(pool.map(screen,data)):
            print(json.dumps(r),file=fp,flush=True)
            key=r['n'],r['k'];v=min(r['ds']);hist[key,v]+=1
            if len(r['ds'])==2 and best.get(key,0)<v:
                print(i,r,flush=True);best[key]=v
    print(len(data),hist,time.monotonic()-start)
