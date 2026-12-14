"""Test surviving full-period endpoint matchings by learning from logicals."""
import time,sys,json
from endpoint_cuts import mapper,direct,qr
from pysat.solvers import Solver
from pysat.card import CardEnc,EncType
from codes import *
from shear import update,translate
from cubic_upper import support
from collections import Counter
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor
D=OUT/'search/endpoints'
def signs(i,sign):
    if isinstance(i,str):
        from bound_classes import instance
        l,d,q=map(int,i.split('_'));v=read(D/f'Fano{l}_{d}.json')[q]
        item=instance(7,l,v)
    else:item=json.loads((OUT/'search/ceiling.jsonl').read_text().splitlines()[i])
    L,s=item['L'],item['s'];t=[(v*sign)%L for v in item['shifts']]
    return s,L,t
def labels(s,L,shifts):
    D,v,desc=qr(s,L,shifts)
    A=np.zeros((s*L,s*L),int);u=np.arange(L)
    for (i,j),e in np.ndenumerate(D):
        if e>=0:A[i*L+(u+v[e])%L,j*L+u]=1+e*L+u
    return A
def make(s,L,t):return construct(quartet(dict(s=s,L=L,shifts=t)))[:2]
def trial(job,verbose=False):
    i,sign,g,attempts,limit=job
    s,L,t=signs(i,sign);n=s*L
    x,z=make(s,L,t);ids=labels(s,L,t);top=3*n
    assert np.array_equal(ids>0,x[:,:n])
    solver=Solver(name='cadical195',bootstrap_with=mapper(s,L,t,g))
    learned=[];status='cap';best=0;tc=time.monotonic()
    model=None
    for step in range(attempts):
        solver.conf_budget(limit)
        yes=solver.solve_limited()
        if not yes:
            status='unsat'if yes is False else 'budget';break
        selected=[v for v in solver.get_model()if 0<v<=3*n]
        bits=np.zeros(1+3*n,np.uint8);bits[selected]=1
        M=bits[ids]
        assert (M.sum(1)==1).all() and (M.sum(0)==1).all()
        if verbose and step==0:assert direct(s,L,t,bits[1:])>=g
        X,Z=update(x,z,M)
        for key in ('XZ' if step%2==0 else 'ZX'):
            proof=solve(X,Z,key);d=proof['exact_distance']
            if d>=g:continue
            w=np.zeros(2*n,np.uint8);w[proof['witness']]=1
            if key=='X':
                h,v=w[n:],w[:n]^(M.T@w[n:]%2);c,b=z,x
            else:
                h,v=w[:n],w[n:]^(M@w[:n]%2);c,b=x,z
            u=np.flatnonzero(h).tolist();a=np.flatnonzero(v).tolist()
            support(c,b,a+[n+j for j in u]if key=='X'else u+[n+j for j in a])
            cap=(2*len(u)+len(a)-g)//2
            Q=ids.T if key=='X' else ids
            for sh in range(L):
                e=Q[np.ix_(translate(a,L,sh),translate(u,L,sh))]
                lits=e[e!=0].tolist()
                if sh==0:assert bits[lits].sum()>cap
                if cap>=len(lits):continue
                if cap<0:solver.add_clause([]);break
                if len(lits)<=9:
                    for group in combinations(lits,cap+1):solver.add_clause([-v for v in group])
                else:
                    add=CardEnc.atmost(lits,bound=cap,top_id=top,encoding=EncType.seqcounter)
                    solver.append_formula(add.clauses);top=max(add.nv,top)
            best=max(d,best)
            learned.append([key,d,u,a])
            if verbose:print(i,sign,g,step,d,cap,top,round(time.monotonic()-tc,1),flush=True)
            break
        else:
            status='candidate';model=selected;best=g;print('HIT',i,sign,g,flush=True);break
    solver.delete()
    return dict(job=job,status=status,maximum_screen=best,cuts=learned,model=model)
def run(tasks,tag,workers=3,verbose=False):
    D.mkdir(exist_ok=True);path=D/(tag+'.jsonl')
    done=[v['job'] for v in map(json.loads,path.open())]if path.exists()else []
    assert done==[list(j)for j in tasks[:len(done)]]
    now=time.monotonic();hist=Counter()
    with open(path,'a')as fp,ThreadPoolExecutor(workers)as po:
        for i,v in enumerate(po.map(lambda j:trial(j,verbose),tasks[len(done):]),len(done)):
            print(json.dumps(v,separators=(',',':')),file=fp,flush=True)
            hist[v['status']]+=1
            if i%10==9 or len(tasks)<10 or i==len(tasks)-1:print(i+1,hist,round(time.monotonic()-now,2),flush=True)
if __name__=='__main__':
    run([(i,s,20,80,50000)for i in (1009,358,118) for s in (1,-1)],'early',3,True)
