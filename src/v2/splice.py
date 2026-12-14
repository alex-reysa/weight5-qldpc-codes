"""One edge switch between two cubic factors, preserving total weights."""
from codes import *
from filter_exact import exact
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
import random
def join(a,b,i,j,t):
    L=a['L'];s=a['a'];r=b['a']
    assert L==b['L'] and a['b']==s and b['b']==r
    ea=[list(e) for e in a['edges']];eb=[[u+s,v+s,w] for u,v,w in b['edges']]
    u,v,x=ea[i];p,q,y=eb[j]
    ea[i]=[u,q,0];eb[j]=[p,v,t]
    return dict(family='cycle',a=s+r,b=s+r,L=L,edges=ea+eb)
def study():
    aa=read(OUT/'codes/qc_168_6_12.json')['spec'];bb=read(OUT/'codes/qc_240_8_12.json')['spec']
    todo=[(i,j,t) for i in range(21) for j in range(30) for t in range(12)]
    random.Random(3211).shuffle(todo)
    d=OUT/'search/splice';d.mkdir(exist_ok=True)
    path=OUT/'search/splice-exact.jsonl'
    def trial(job):
        idx,(i,j,t)=job
        sp=join(aa,bb,i,j,t)
        x,z,_=construct(sp)
        key='X';a=solve(x,z,key);ds=[a['exact_distance']]
        assert a['k']==12
        if ds[-1]>=12:ds.append(solve(x,z,'Z')['exact_distance'])
        v=dict(label='splice',spec=sp,n=408,k=12,bound=12,origin=[i,j,t])
        return dict(input=v,index=idx,n=408,k=12,ds=ds,Qcap=12*min(ds)**2/408)
    done=len(path.read_text().splitlines()) if path.exists() else 0
    hist=Counter();hit=0
    with ThreadPoolExecutor(2) as pool,path.open('a') as fp:
        for a in range(done,len(todo),100):
            for r in pool.map(trial,enumerate(todo[a:a+100],a)):
                print(json.dumps(r),file=fp,flush=True);hist[tuple(r['ds'])]+=1
                if min(r['ds'])==12:hit+=1
            print(a,hist,flush=True)
            if hit:break
if __name__=='__main__':study()
