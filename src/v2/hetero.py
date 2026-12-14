"""Two disjoint hooks per unflagged check without assuming a cycle hook.
A learned clause expresses a short physical logical, decomposed into
singles and hooks. Each upper bound is independent of its origin.
"""
from refine_flags import *
from all_match import seed
from orbit_pairs import images,solve_opt
from functools import lru_cache
from collections import Counter

def move(k,n,a,h,g):
    return sorted(int(g[i])for i in a),[sorted([int(g[t])for t in e])for e in h]
def allwords(n,k):
    for key in 'XZ':
        samples=list(seed(n,key))
        for flip,g in permute(n):
            if flip!=(key!=k):continue
            for a,h in samples:
                yield move(k,n,a,h,g)
    yield from read(DIR/n/f'project_{load_doc(n)["d"]}_{k}_7.json')
def simplify(n,k,rows):
    d,C,S,L,m,sets,Ms=case(n,k)
    dest=layout(n,k)[3]
    lookup={q:(i,j)for (i,j),q in dest.items()}
    hist={};dd=d['d']
    for a,h in rows:
        if len(a)+len(h)>=dd:continue
        w=len(a)+2*len(h)-dd
        assert w>=0
        terms=sorted(lookup[tuple(v)]for v in h)
        j=terms[0][0]%L
        key=tuple((i//L,(i-j)%L,v)for i,v in terms)
        if key not in hist or hist[key][0]>w:hist[key]=(w,a,h)
    return [[a,h]for w,a,h in hist.values()]
def system(n,p,rows,force=False):
    cnf=formula(n,'X',p,rows,0)[0]
    if force:cnf+=[[11*i+10]for i in range(9*p)]
    return cnf
def candidates(n,p,force=False,cap=5000):
    k='X';t=clock()
    A=simplify(n,k,allwords(n,k))
    b=system(n,p,A,force)
    print('input',n,p,force,len(A),len(b),round(clock()-t,2),flush=True)
    reps=[]
    with Solver(name='cadical195',bootstrap_with=b)as s:
        while len(reps)<cap and s.solve():
            v=set(s.get_model())
            opt=tuple(tuple(q for q in range(10)if 11*i+1+q in v)for i in range(9*p))
            assert all(len(row)==2 for row in opt)
            for key,image in images(n,k,p,opt):
                if key==k:s.add_clause([-11*i-1-j for i,h in enumerate(image)for j in h])
            reps.append(opt)
    print('representatives',n,p,force,len(reps),Counter(sum(9 not in u for u in z)for z in reps),round(clock()-t,2),flush=True)
    return [(n,k,p,[list(u)for u in v])for v in reps]

def learn(n,p,retries=40,workers=3,sc=50):
    for r in range(retries):
        pool=candidates(n,p,cap=1600)
        chosen=[]
        for q in sorted(pool,key=lambda t:sum(9 not in u for u in t[-1])):
            if all(9 in u for u in q[-1]):continue
            vv=q[-1];f=sha256(json.dumps(vv).encode()).hexdigest()[:20]+'.json'
            if (DIR/n/'refine'/str(p)/'X'/f).exists():continue
            chosen.append(q)
            if len(chosen)==workers:break
        if not chosen:break
        with ThreadPoolExecutor(workers)as po:
            records=list(po.map(lambda v:candidate(*v,sc),chosen))
        print('iter',n,p,r,[(v['d'],v['proof'].get('distance_lower_bound'))for v in records],flush=True)
        uncertain=[z for z in records if not z['d'] or z['d']>=load_doc(n)['d']]
        if len(uncertain)==len(records):
            print('residual',len(pool),'inconclusive',len(uncertain),flush=True)
            break
def exact(n,p,limit=2):
    pool=candidates(n,p,cap=3500)
    dst=DIR/n/'refine'/str(p)/'X'
    jobs=[]
    for q in pool:
        if all(9 in u for u in q[-1]):continue
        h=sha256(json.dumps(q[-1]).encode()).hexdigest()
        if (DIR/n/'refine/exact'/('X'+h[:18]+'.json')).exists():continue
        if (dst/(h[:20]+'.json')).exists():score=read(dst/(h[:20]+'.json'))['proof'].get('distance_lower_bound')or 0
        else:score=-1
        jobs.append((-score,sum(9 not in u for u in q[-1]),q))
    jobs.sort()
    print('available',len(jobs),[(s,b)for s,b,q in jobs[:limit]],flush=True)
    if limit:
        with ThreadPoolExecutor(3)as ex:list(ex.map(solve_opt,[t[-1]for t in jobs[:limit]]))
if __name__=='__main__':
    n=PEAK if sys.argv[1]=='396'else NEXT;p=int(sys.argv[2])
    if 'learn'in sys.argv:learn(n,p,*map(int,sys.argv[4:]))
    elif 'exact'in sys.argv:exact(n,p,int(sys.argv[4]))
    else:candidates(n,p,'force'in sys.argv)
