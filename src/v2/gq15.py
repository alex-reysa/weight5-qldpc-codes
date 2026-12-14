"""Exact local checks of the high-nullity supports returned by scope 36."""
from codes import *
from bases import edge_ids
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import random
BASE=OUT/'search'
def matrices():
    for t,v in read(BASE/'shape/shapes.json').items():
        if not t.startswith('H15_10_'):continue
        m=np.zeros(v['shape'],np.uint8)
        for i,j in v['edges']:m[i,j]=1
        yield t,m
def trial(t,m,L,g,rng):
    E,free=edge_ids(m)
    assert len(free)==16
    edges=[[i,j,rng.randrange(L) if v in free else 0]for v,(i,j) in enumerate(E)]
    yield dict(spec=dict(family='cycle',a=15,b=15,L=L,edges=edges),label=t,n=30*L,k=10,goal=g,bound=L)
def test(arg):
    i,v=arg;x,z,_=construct(v['spec']);ds=[]
    for b in 'XZ':
        r=solve(x,z,b);assert r['k']==10
        ds.append(r['exact_distance'])
        if ds[-1]<v['goal']:break
    return dict(input=v,index=i,ds=ds,n=v['n'],k=10,goal=v['goal'],Qcap=10*min(ds)**2/v['n'])
def pilot(N):
    g=random.Random(120713)
    jobs=[]
    for t,m in matrices():
        for L in (13,14):
            for _ in range(N if t.endswith('_1')else N//4):
                jobs+=list(trial(t,m,L,L,g))
    path=BASE/'gq15-exact.jsonl'
    with ThreadPoolExecutor(3)as pool,path.open('w')as fp:
        H=Counter()
        for r in pool.map(test,enumerate(jobs)):
            print(json.dumps(r),file=fp,flush=True)
            H[r['input']['label'],r['n'],min(r['ds'])]+=1
            if min(r['ds'])>=r['goal']:print(r['index'],r['n'],r['ds'],flush=True)
    print(H)
if __name__=='__main__':pilot(int(sys.argv[1]))
