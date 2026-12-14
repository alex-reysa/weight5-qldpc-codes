"""Four-period, single-matching obstruction on a projected K4 at L=20.
Every row shared by two columns also has a third, exterior incidence. The
two here must be disjoint even before considering that third incidence.
"""
from endpoint_interval import *
from codes import OUT,read,put
from antipode import verify as admissible
import hashlib
STORE=OUT/'search/endpoints/period4.json'
def lit(a,t):return int(4*a+t%4+1)
def build(h):
    c=set()
    def add(v):
        row=tuple(sorted(set(v)))
        if not any(-x in row for x in row):c.add(row)
    for t in range(4):
        for v in range(4):
            a=[lit(2*j+q.index(v),t) for j,q in enumerate(P)if v in q]
            add(a)
            for x,y in combinations(a,2):add([-x,-y])
        for j,r in enumerate([0,0,0,*h]):
            add([-lit(2*j,t+r),-lit(2*j+1,t)])
    for q in clauses(20,tuple(h),20):
        for t in range(4):
            add([-lit(a,t+u)for a,u in q])
    for q,k in interval(20,tuple(h),20):
        for t in range(2):
            groups={}
            for a,u in q:
                for w in (0,10):
                    v=P[a//2][a%2]
                    groups.setdefault((v,(t+u+w)%4),set()).add(lit(a,t+u+w))
            for r in combinations(groups.values(),k+1):
                for z in product(*r):add([-x for x in z])
    return sorted(c,key=lambda r:(len(r),r))
def project(h,kind='cadical195',limit=1000):
    cnf=build(h);sol=[]
    with Solver(name=kind,bootstrap_with=cnf)as s:
        while s.solve():
            positive=[int(a)for a in s.get_model() if a>0]
            assert len(positive)==16 and max(positive)<=48
            sol.append(positive)
            s.add_clause([-x for x in positive])
            if limit and len(sol)==limit:break
    return sorted(sol)
def period(row):
    for p in [1,2,4]:
        if all(lit((q-1)//4,q-1+p)in row for q in row):return p
if __name__=='__main__':
    start=time.monotonic();counts=Counter()
    for v in catalogue(20,20):
        k=project(v,limit=2000)
        if k:
            c=Counter(map(period,k));print(v,len(k),dict(c),flush=True)
            counts.update(c)
    print(counts,time.monotonic()-start)
