"""A direct physical-qubit obstruction to bare depth-five data matchings.
No translation invariance is imposed on the matchings. Each indicated
omission is a physical check -> cubic site incidence, not an orbit.
"""
from hybrid import case,PEAK,NEXT,read,put,DIR,support
from itertools import combinations
from collections import defaultdict
from pysat.solvers import Solver
import sys,time

def variables(n,k):
    doc,C,S,L,m,links,_=case(n,k)
    # In each check one cubic interaction must be left out of the cubic hook.
    terms={};rows=[];cols=defaultdict(list);serial=0
    for z in links:
        terms[z[-1]]=0
        cells=sorted(set().union(*(set(t)for j,t in z.items()if j!=-1)))
        assert len(cells)==3
        row=[]
        for i in cells:
            serial+=1;row.append(serial);cols[i].append(serial)
            terms[tuple(v for v in cells if v!=i)]=serial
        rows.append(row)
    assert len(cols)==m and serial==3*m and len(terms)==4*m
    formula=[]
    for lits in rows+list(cols.values()):
        assert len(lits)==3
        formula.append(lits)
        for x,y in combinations(lits,2):formula.append([-x,-y])
    return terms,formula
def seed(n,k):
    from refine_flags import inequalities,previous,separation
    doc,C,S,L,m,links,_=case(n,k)
    rows=inequalities(n,k,1)
    for a,h in previous(n,k):rows.extend(separation(n,k,a,h,0))
    root=DIR/n/'refine'/'exact'
    for path in sorted(root.glob(k+'*.json')):
        q=read(path)
        if q['d']<doc['d']:rows.extend(separation(n,k,q['support'],q['hooks'],0))
    return rows
def isolate(n,k,rows,target):
    terms,_=variables(n,k)
    pool={}
    for singles,links in rows:
        a=list(singles);h=[]
        for u in links:
            t=tuple(u)
            if terms.get(t,0):h.append(t)
            else:a.extend(t)
        if len(a)+len(h)>=target:continue
        assert h
        w=set()
        for q in a:w.symmetric_difference_update((q,))
        ids=tuple(sorted(terms[v]for v in h))
        entry=(sorted(w),sorted(h))
        if ids not in pool or len(pool[ids][0])>len(w):pool[ids]=entry
    return list(pool.values())
def check(n,k,rows,target,solver='cadical195',minimize=False):
    doc,C,S,L,m,links,_=case(n,k)
    terms,cnf=variables(n,k)
    tags=[];top=3*m;rules=set()
    for a,h in rows:
        word=set(a)
        assert len(word)==len(a)
        for q in h:word.symmetric_difference_update(q)
        support(C,S,sorted(word))
        cap=len(a)+2*len(h)-target
        assert 0<=cap<len(h)
        tag=[]
        if minimize:tags.append(top+len(tags)+1);tag=[-tags[-1]]
        ids=[terms[tuple(q)]for q in h]
        assert all(ids)
        for t in range(L):
            ids0=[]
            for q in ids:
                row,b=divmod(q-1,3)
                ids0.append(3*(row//L*L+(row+t)%L)+b+1)
            for subset in combinations(ids0,cap+1):
                r=tuple(sorted(set(subset)))
                if r in rules:continue
                rules.add(r)
                cnf.append([-w for w in r]+tag)
    with Solver(name=solver,bootstrap_with=cnf)as so:
        result=so.solve(assumptions=tags)
        print('matching',n,k,target,solver,len(rows),len(cnf),result,flush=True)
        assert result is False
        if minimize:
            core=set(so.get_core())
            return [row for row,t in zip(rows,tags)if t in core]
    return len(cnf)

def verify(n=PEAK,save=False):
    target=case(n,'X')[0]['d']
    path=DIR/n/'arbitrary-matching.json'
    if save:
        d={}
        for k in 'XZ':
            rows=isolate(n,k,seed(n,k),target)
            for solver in ('cadical195','g4','cadical195','g4'):
                rows=check(n,k,rows,target,solver,True)
            d[k]=rows
        put(path,d)
    d=read(path)
    for k in 'XZ':
        a=check(n,k,d[k],target)
        b=check(n,k,d[k],target,'g4')
        assert a==b
    print('PASS physical perfect matchings',n,flush=True)
if __name__=='__main__':verify(NEXT if 'next'in sys.argv else PEAK,'save'in sys.argv)
