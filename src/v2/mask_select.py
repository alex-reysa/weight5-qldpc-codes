"""Optimize selective flags for the period-three mask by reusing short words."""
from mask_orbits import *
from hook_general import layout
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
from ortools.sat.python import cp_model
from collections import defaultdict
from pathlib import Path
from functools import lru_cache

def value(task):
    name,key,opt=task
    doc,C,S,L,m,sets,Ms=case(name,key)
    p=DIR/name/'flex'/key;p.mkdir(exist_ok=True,parents=True)
    code=hashlib.sha256(json.dumps(opt).encode()).hexdigest()[:21];file=p/(code+'.json')
    if file.exists():
        rec=read(file);assert rec['choice']==opt
        return rec
    pairs,modes,inv,table,slots=layout(name,key)
    h=[table[i,j]for i in range(m)for j in opt[i//L]]
    H=np.zeros((len(h),2*m),np.uint8);H[np.arange(len(h))[:,None],np.array(h)]=1
    A,B=build_ext(C,S,H)
    proof=solve(*((B,A)if key=='X'else(A,B)),key,timeout=3600)
    w=proof['witness'];support(A,B,w)
    sites=[j for j in w if j<2*m];links=[list(h[j-2*m]) for j in w if j>=2*m]
    rec=dict(name=name,key=key,choice=opt,support=sites,hooks=links,proof=proof,d=len(w))
    put(file,rec);return rec

def tiny(job):
    name,key,j=job
    opt=[[j]]+[[]for i in range(20)]
    t=value((name,key,opt))
    print(key,j,t['d'],t['hooks'],flush=True)
def probe():
    with ThreadPoolExecutor(4)as po:list(po.map(tiny,[(N,k,j)for j in range(10)for k in 'XZ']))
if __name__=='__main__' and 'probe'in sys.argv:probe()

@lru_cache(None)
def lifts(key):
    d,C,S,L,m,sets,M=case(N,key);P,modes,inv,table,slots=layout(N,key)
    opt=[]
    for flip,g in orbits(N):
        if flip:continue
        a=[]
        for i in range(m//L):
            for j in range(10):
                u=table[i*L,j]
                v=tuple(sorted([g[u[0]],g[u[1]]]))
                r=inv[v]
                assert all(inv[tuple(sorted([g[z]for z in table[i*L+b,j]]))]==r for b in range(1,L))
                a.append(r)
        opt.append(a)
    print(key,'orbit of first group',len({v[0][0]for v in opt}),flush=True)
    return opt

@lru_cache(4)
def initial(key):
    d,C,S,L,m,sets,Ms=case(N,key)
    t=SCAN/N
    words=[]
    for path in sorted((t/'match').glob(key+'_*.json'))+sorted(t.glob('lr_*_'+key+'.json')):
        r=read(path)
        if r['mode']=='match':
            x,z,s=bare_lr(d)
            choose_cubic_matching(x,z,s,key,r['choice'])
        else:x,z,s=bare_lr(d,r['choice'])
        ce,se,h=bare.extension(s,C,S,key)
        w=r['proof']['witness'];support(ce,se,w)
        words.append((tuple(j for j in w if j<2*m),tuple(tuple(np.flatnonzero(h[j-2*m]).tolist())for j in w if j>=2*m)))
    return words

def accumulate(key):
    d,C,S,L,m,sets,Ms=case(N,key)
    P,modes,inv,table,slots=layout(N,key);transform=lifts(key)
    bank={}
    def one(s,h):
        w=set(s)
        for p in h:w.symmetric_difference_update(p)
        if len(w)>0:assert len(w)>=16
        ids=[inv[tuple(p)]for p in h]
        b=len(s)+2*len(h)-16
        if b>=len(h):return
        assert b>=0
        for g in transform:
            ii=tuple(sorted(g[t*10+j]for t,j in ids))
            bank[ii]=min(b,bank.get(ii,50))
    for x,y in initial(key):one(x,y)
    for path in sorted((DIR/N/'flex'/key).glob('*.json'))+sorted((DIR/N/key).glob('*.json')):
        r=read(path);one(r['support'],r['hooks'])
    return bank

def pick(key,lr=True,matching=False):
    terms=accumulate(key);P,modes,inv,table,slots=layout(N,key)
    d,C,S,L,m,sets,Ms=case(N,key)
    model=cp_model.CpModel()
    pairs={};flags=[];options=[];excluded=[[]for i in range(21)]
    for u in range(21):
        active=[];sel=model.new_bool_var('F');flags.append(sel)
        fixed={inv[v][1]:k for k,v in sets[u*6].items()}
        for e in range(10):
            pairs[u,e]=model.new_bool_var('p')
            if lr and e not in fixed:model.add(pairs[u,e]==0)
            if lr and e in fixed:
                if fixed[e]==-1:model.add(pairs[u,e]+sel==1)
                else:excluded[fixed[e]].append(pairs[u,e])
        for v in range(5):
            model.add(sum(pairs[u,j]for j in range(10)if v in P[j])<=1)
        model.add(sum(pairs[u,j]for j in range(10))+2*sel==2)
    if matching:
        for q in excluded:model.add(sum(q)<=1)
    for a,b in terms.items():model.add(sum(pairs[j] for j in a)<=b)
    model.minimize(sum(flags))
    s=cp_model.CpSolver();s.parameters.num_search_workers=1;s.parameters.max_time_in_seconds=4
    r=s.solve(model)
    assert r in [cp_model.OPTIMAL,cp_model.FEASIBLE]
    opt=[[j for j in range(10)if s.value(pairs[i,j])]for i in range(21)]
    return opt,(len(terms),s.best_objective_bound)

def optimize(job):
    key,lr,matching=job
    for i in range(160):
        opt,meta=pick(key,lr,matching)
        r=value((N,key,opt))
        print(key,'LR' if lr else 'arbitrary',i,meta,opt.count([]),r['d'],len(r['hooks']),flush=True)
        if r['d']==16:
            print('success',key,opt,flush=True);break
if __name__=='__main__'and 'run'in sys.argv:
    orbits(N)
    with ThreadPoolExecutor(2)as p:list(p.map(optimize,[(k,'free' not in sys.argv,'matching'in sys.argv)for k in 'XZ']))
