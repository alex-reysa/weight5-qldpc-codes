"""QEDist candidate evaluation and transport self-checks."""
from stagger_solve import *
from concurrent.futures import ThreadPoolExecutor
from cubic_upper import support
from codes import sectors
from pathlib import Path
import json
BASE=OUT/'search/staggered'
def tasks(f):
    s,L,g=map(int,f.stem.split('_'))
    for j,(F,n,h,v) in enumerate(read(f)):
        A=np.array(F)
        for w in h:yield [j,w],s,L,g,A
def make(job):
    label,s,L,g,F=job
    u,B=materialize(s,L,F,label[1])
    v,C=dual(u,B,L)
    y,w=array(v,C,L)
    x,z=array(u,B,L)
    h=len(x)
    r=np.arange(h)
    shift=lambda t:r//L*L+(r+t)%L
    assert np.array_equal(y,np.roll(z[shift(-1)],h,axis=1))and np.array_equal(w,np.roll(x[shift(1)],h,axis=1))
    return x,z
def tryone(job):
    x,z=make(job);g=job[3]
    out=[]
    for name in ('X','Z'):
        cert=solve(x,z,name)
        out.append(sorted(cert['witness']))
        if len(out[-1])<g:break
    return [job[0],out]
def check(path,save=False):
    f=BASE/(path+'.json');p=BASE/(path+'.jsonl')
    items=list(tasks(f))
    if save:
        with ThreadPoolExecutor(4)as pool,p.open('w')as fp:
            for q in pool.map(tryone,items):
                print(json.dumps(q),file=fp,flush=True)
                if min(map(len,q[1]))>=items[0][3]:print('HIT',q[0],flush=True)
    tally=Counter()
    for j,row in zip(items,map(json.loads,p.open()),strict=True):
        x,z=make(j);label,ww=row
        assert label==j[0]
        for w,(_,c,stab)in zip(ww,sectors(x,z)):support(c,stab,w)
        tally[min(map(len,ww))]+=1
    print('period two',path,len(items),tally,flush=True)
if __name__=='__main__':
    for path in sys.argv[1:]:check(path,True)
