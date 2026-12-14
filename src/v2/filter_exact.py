"""Run unhinted QEDist on samples that could still change the frontier.
Order by score but never restrict the candidate pool by a heuristic lower bound.
A projection establishes an upper bound. One exact sector can also rule a point out.
"""
from frontier import *
from concurrent.futures import ThreadPoolExecutor,as_completed
import time
def candidates(tag):
    d=OUT/'search'/tag
    known_set=set(known())
    for path in (OUT/'codes').glob('*.json'):
        r=read(path);known_set.add((r['n'],r['k'],r['d']))
    params=read(d/'tasks.json') if (d/'tasks.json').exists() else []
    histogram=collections.Counter();work=[]
    for i,line in enumerate(open(d/'hits.jsonl')):
        v=json.loads(line)
        if 's' in v:
            n=v['s']*2*v['L'];k=8 if v['s']==10 else 6
        else:
            n=v['n'] if 'n' in v else (v['spec']['a']+v['spec']['b'])*v['spec']['L']
            k=v['k'] if 'k' in v else params[v['origin'][0]]['k']
        goal=max([12]+[r+1 for a,b,r in known_set if a<=n and b>=k])
        if v.get('bound',1000)<goal:histogram['capped']+=1;continue
        work.append((i,v,n,k,goal));histogram['attempt']+=1
    work.sort(key=lambda a:a[2]/(a[3]*a[1].get('bound',1)**2))
    print(histogram,flush=True)
    return work,histogram
def run(arg):
    i,v,n,k,goal=arg
    x,z,_=construct(quartet(v) if 's' in v else v['spec'])
    ds=[]
    for key in 'XZ':
        result=solve(x,z,key,timeout=2400);ds.append(result['exact_distance'])
        assert k==result['k'] and n==result['n']
        if ds[-1]<goal:break
    return dict(index=i,input=v,ds=ds,n=n,k=k,goal=goal,Qcap=k*min(ds)**2/n)
def exact(tag,workers):
    data=OUT/'search'/(tag+'-exact.jsonl')
    todo,h=candidates(tag);prior=set()
    if data.exists():
        for line in open(data):prior.add(json.loads(line)['index'])
    todo=[r for r in todo if r[0] not in prior]
    start=time.monotonic();best={}
    with open(data,'a') as fp,ThreadPoolExecutor(workers) as pool:
        for i,f in enumerate(as_completed([pool.submit(run,v) for v in todo])):
            r=f.result();print(json.dumps(r),file=fp,flush=True)
            key=(r['n'],r['k']);d=min(r['ds'])
            if d>=r['goal'] and best.get(key,0)<d:
                print(i,key,r['ds'],r['Qcap'],r['index'],flush=True);best[key]=d
            if i%2000==1999:print(i+1,round(time.monotonic()-start,2),flush=True)
    print(tag,len(todo),time.monotonic()-start)
if __name__=='__main__':exact(sys.argv[1],int(sys.argv[2]))
