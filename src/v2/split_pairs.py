"""Omitted perfect matchings invariant under translation by two or three.
Enumerate the matchings permitted by transported physical witness bounds.
"""
from refine_flags import *
from itertools import combinations

def match_constraints(n,k,p):
    d,C,S,L,m,sets,Ms=case(n,k)
    pairs,modes,terms,ins,slots=layout(n,k)
    cubic=range(3) if k=='X'else range(2,5)
    cycle=(3,4)if k=='X'else(0,1)
    g=defaultdict(list);out=[]
    for i in range(m//L):
        for z in range(p):
            u=i*L+z
            off=11*(i*p+z)+1
            out.append([off+pairs.index(cycle)])
            for j in cubic:
                v=slots[u][j]%m
                rem=pairs.index(tuple(q for q in cubic if q!=j))
                g[v//L*p+v%p].append(off+rem)
    for row in g.values():
        assert len(row)==3
        out.append(row)
        for i,j in combinations(row,2):out.append([-i,-j])
    return out
def data(n,k,p,match=True,goal=None):
    rows=inequalities(n,k,1)
    for a,h in previous(n,k):rows.extend(separation(n,k,a,h,0))
    cl,_,_=formula(n,k,p,rows,0,goal=goal)
    if match:cl+=match_constraints(n,k,p)
    return cl
def enum(n,k,p,goal,limit=10000):
    A=data(n,k,p,True,goal)
    hits=[]
    with Solver(name='cadical195',bootstrap_with=A)as h:
        while h.solve():
            v=set(h.get_model())
            vec=[[j for j in range(10)if i*11+j+1 in v]for i in range(9*p)]
            hits.append(vec)
            h.add_clause([-i for i in v if 0<i<=99*p])
            if len(hits)>=limit:break
    return hits
def hitcounts():
    for k in 'XZ':
        for n,p in [(PEAK,2),(NEXT,3)]:
            d=load_doc(n)['d']
            for goal in range(d,20,-1):
                opts=enum(n,k,p,goal,6000)
                print(n,k,goal,len(opts),flush=True)
                path=DIR/n/'refine'/(k+str(goal)+'.json')
                put(path,opts)
def solve_opt(job):
    n,k,p,opt=job
    ce,se,h=locations(n,k,p,opt);m=load_doc(n)['n']
    path=DIR/n/'refine'/'exact'
    path.mkdir(exist_ok=True)
    qid=k+sha256(json.dumps(opt).encode()).hexdigest()[:18];f=path/(qid+'.json')
    if f.exists():print('old',qid,read(f)['d'],flush=True);return
    x,z=(se,ce)if k=='X'else(ce,se);t=clock()
    proof=solve(x,z,k,timeout=5400 if p<=3 else 16200)
    w=proof['witness']
    res=dict(code=n,key=k,period=p,choice=opt,d=len(w),support=[j for j in w if j<m],hooks=[h[i-m]for i in w if i>=m],proof=proof)
    put(f,res);print(n,k,qid,len(w),round(clock()-t,2),flush=True)
def first():
    tasks=[]
    for k in 'XZ':
        n=PEAK;p=2
        path=DIR/n/'refine'/str(p)/k
        items=sorted([read(f) for f in path.glob('*.json')],key=lambda r:(r['d'],-r['proof']['nodes']))
        tasks.extend((n,k,p,q['choice'])for q in items[:2])
    with ThreadPoolExecutor(4)as h:list(h.map(solve_opt,tasks))
if __name__=='__main__':
    if 'counts'in sys.argv:hitcounts()
    if 'first'in sys.argv:first()
