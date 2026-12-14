"""Fixed-k=4 controls and complete simple three-row projection check."""
from four_lower import shelf,need
from codes import *
import mask_structure,complete3,cubic_upper
from zipfile import ZipFile
from collections import defaultdict,Counter
from concurrent.futures import ThreadPoolExecutor
import time
BASE=OUT/'search/four'
SMALL=(132,150,168,228)
def controls(save=False):
    for d,n in enumerate(shelf[:9],12):
        tag='prior'+str(n);path=OUT/'controls'/(tag+'.json')
        key=f'{n}-4-{d}';file='codes/'+key+'.json'
        with ZipFile(ROOT/'benchmarks/challenge-codes.zip')as a:
            spec=dict(family='census',id=key,hash=hashlib.sha256(a.read(file)).hexdigest())
        x,z,_=construct(spec)
        r=mask_structure.forms(x,z)
        assert r['reason']=='product'
        p=r['spec'];assert len(set((i,j)for i,j,t in p['edges']))==len(p['edges'])==3*p['a']
        if n in SMALL and save and not path.exists():
            doc=certify(p,tag,workers=5);doc['census_equivalent']=spec;put(path,doc)
        doc=read(path)
        if n in SMALL:assert doc['spec']==p and doc['census_equivalent']==spec
        else:assert doc['spec']==spec
        assert doc['distances']==dict(X=d,Z=d) and doc['k']==4 and doc['n']==n
        print(tag,p['a'],p['L'],d,flush=True)
    for d,n in enumerate(shelf[9:],21):
        v=read(OUT/'codes'/f'qc_{n}_4_{d}.json')
        assert v['n']==n and v['k']==4 and v['distances']==dict(X=d,Z=d)
        p=v['spec'];assert len(set((i,j)for i,j,t in p['edges']))==len(p['edges'])==3*p['a']
def three():
    db=defaultdict(dict)
    for r in map(json.loads,open(OUT/'search/pair-bounds.jsonl')):
        db[r['L']][r['a'],r['b']]=r['d']
    tasks=[]
    for L in range(17,71):
        g=need(6*L)
        for v in sorted(complete3.design(L,db[L],g)):
            tasks.append(([L,*v],complete3.spec3(L,v),g))
    return tasks
def proof3(save=False):
    start=time.monotonic();tasks=three()
    out=BASE/'simple3.jsonl'
    if save:
        BASE.mkdir(exist_ok=True)
        done=sum(1 for line in out.open()) if out.exists() else 0
        print('needed',len(tasks),'done',done,flush=True)
        with ThreadPoolExecutor(4)as po, out.open('a')as f:
            for i,x in enumerate(po.map(cubic_upper.short_cert,tasks[done:]),1+done):
                print(json.dumps(x,separators=(',',':')),file=f,flush=True)
                if i%200==0:print('3x3',i,x[0][0],round(time.monotonic()-start,1),flush=True)
    for task,row in zip(tasks,map(json.loads,out.open()),strict=True):
        cubic_upper.check_cert(task,row)
    print('three-row short logicals',len(tasks),flush=True)
def verify(save=False):
    controls(save);proof3(save)
if __name__=='__main__':verify('save'in sys.argv)
