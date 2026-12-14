"""Separate candidate periodic bare-hook orders by physical counterexamples.
Candidate choice is heuristic. Every new clause is an explicit logical upper bound.
"""
from pair_period import *
from hybrid_orbit import permute
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic as clock
from collections import deque
from hashlib import sha256
import json

def locations(n,k,p,opt):
    d,C,S,L,m,sets,Ms=case(n,k)
    pairs,modes,terms,ins,slots=layout(n,k)
    h=[ins[i,j]for i in range(m)for j in opt[i//L*p+i%p]]
    assert len(h)==len(set(h))
    H=np.zeros((len(h),2*m),np.uint8)
    if h:H[np.arange(len(h))[:,None],np.array(h)]=1
    ce,se=build_ext(C,S,H)
    return ce,se,h

def candidate(n,k,p,opt,maxsec):
    d,C,S,L,m,sets,Ms=case(n,k)
    ce,se,h=locations(n,k,p,opt)
    x,z=(se,ce)if k=='X'else(ce,se)
    inp=dict(schema='cssdist.code.v1',name='input',n=x.shape[1],hx=sparse(x),hz=sparse(z))
    path=DIR/n/'refine'/str(p)/k
    path.mkdir(exist_ok=True,parents=True)
    f=path/(sha256(json.dumps(opt).encode()).hexdigest()[:20]+'.json')
    if f.exists():
        r=read(f)
        assert r['choice']==opt
        if r['d'] or (r['proof'].get('distance_lower_bound') or 0)>=d['d']:return r
    with tempfile.TemporaryDirectory()as tmp:
        (Path(tmp)/'matrix.json').write_text(json.dumps(inp))
        args=[str(QEDIST),'certify','matrix.json','--sector',k.lower(),'--cutoff',str(d['d']-1),'--threads','1','--protocol','w30-auto','--timeout',str(maxsec),'--json']
        q=subprocess.run(args,capture_output=True,cwd=tmp,text=True)
    if q.returncode not in [0,10,75]:raise RuntimeError((q.returncode,q.stderr[:200]))
    obj=json.loads(q.stdout);w=obj.get('witness')or []
    if w:support(ce,se,w)
    r=dict(code=n,key=k,L=L,period=p,choice=opt,proof=obj,d=len(w),support=[t for t in w if t<2*m],hooks=[h[t-2*m]for t in w if t>=2*m])
    put(f,r);return r

def decompose(w,terms,d):
    r=len(w)-d+1
    assert r>0
    edges=[e for e in combinations(sorted(w),2)if e in terms]
    if not 1<=r<=min(4,len(edges)):return
    for links in combinations(edges,r):
        sites=set().union(*links)
        if len(sites)==2*r:yield sorted(set(w)-sites),links

def separation(n,k,a,h,depth=1):
    d,C,S,L,m,sets,Ms=case(n,k)
    terms=layout(n,k)[2]
    data=set(a)
    for t in h:data.symmetric_difference_update(t)
    support(C,S,sorted(data))
    words=[(a,h)]+list(decompose(data,terms,d['d']))
    if depth and len(data)<=d['d']+4:
        occ=S[:,list(data)].sum(1).astype(int)
        for i in np.flatnonzero(5-2*occ+len(data)<=d['d']+2):
            w=data^set(map(int,np.flatnonzero(S[i])))
            words.extend(decompose(w,terms,d['d']))
    for flip,g in permute(n):
        if flip:continue
        for aa,hh in words:
            yield [sorted(int(g[t])for t in aa),[sorted((int(g[i]),int(g[j])))for i,j in hh]]

def previous(n,k):
    d=load_doc(n)['d']
    for path in sorted((DIR/n/'refine').glob('*/'+k+'/*.json')):
        r=read(path)
        if 0<r['d']<d:
            yield r['support'],r['hooks']

def train(task):
    n,k,p,cap,limit,maxsec=task
    t=clock();doc=load_doc(n);d=doc['d']
    initial=inequalities(n,k,1)
    clauses,_,_=formula(n,k,p,initial,cap)
    def additions(a,h):
        more=list(separation(n,k,a,h))
        if not more:return []
        return formula(n,k,p,more,cap)[0][offset:]
    offset=len(formula(n,k,p,[],cap)[0])
    for a,h in list(previous(n,k)):clauses.extend(additions(a,h))
    with Solver(name='cadical195',bootstrap_with=clauses)as s:
        for j in range(limit):
            if not s.solve():
                print('unsat',n,k,p,cap,j,round(clock()-t,2),flush=True);return
            v=set(s.get_model());opt=[[q for q in range(10)if 11*i+1+q in v] for i in range(p*9)]
            assert sum(not q for q in opt)<=cap
            r=candidate(n,k,p,opt,maxsec)
            print(n,k,p,cap,j,r['d'],r['proof'].get('distance_lower_bound'),len(r['hooks']),round(clock()-t,2),flush=True)
            if not r['d'] or r['d']>=d:
                print('candidate',n,k,p,opt,flush=True)
                return
            add=additions(r['support'],r['hooks'])
            assert any(all(-t in v for t in q)for q in add)
            s.append_formula(add)

if __name__=='__main__':
    cap,limit,maxsec=map(int,sys.argv[1:4])
    with ThreadPoolExecutor(4) as work:
        list(work.map(train,[(n,k,2 if n==PEAK else 3,cap,limit,maxsec)for n in (PEAK,NEXT)for k in 'XZ']))
