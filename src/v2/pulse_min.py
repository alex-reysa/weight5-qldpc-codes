"""Finite lower bounds for retaining cycle pairs on the period-three mask.
An absent pair can be replaced by its two data sites. We retain only
inconsistent sets of cardinality bounds with direct physical witnesses.
"""
from mask_select import *
from pysat.solvers import Solver
from pysat.card import CardEnc,EncType
from itertools import combinations
FP=DIR/N/'cycle11'
def setup(k):
    d,C,S,L,m,sets,M=case(N,k)
    terms={}
    for u,q in enumerate(sets):
        j=1+4*(u//L)
        terms[q[-1]]=-j
        for i,v in enumerate(sorted(set(q)-{-1})):terms[q[v]]=j+i+1
    assert len(terms)==4*m
    return C,S,L,terms

def evidence(key):
    entries=list(initial(key))
    for path in sorted((DIR/N/'flex'/key).glob('*.json'))+sorted((DIR/N/key).glob('*.json')):
        r=read(path)
        # Search heuristics are immaterial here. Keep only short logical words.
        if r['d']<16:entries.append((r['support'],r['hooks']))
    C,S,L,terms=setup(key)
    out={}
    for sites,hooks in entries:
        assert len(hooks)+len(sites)<16
        for flip,g in orbits(N):
            if flip:continue
            a=[int(g[v])for v in sites];h=[]
            for i,j in hooks:
                t=tuple(sorted([int(g[i]),int(g[j])]))
                if t not in terms:a.extend(t)
                else:h.append(t)
            if len(a)+len(h)>=16:continue
            bound=len(a)+2*len(h)-16
            v=tuple(sorted(terms[p]for p in h))
            assert bound>=0
            if v not in out or bound<out[v][0]:out[v]=(bound,sorted(a),h)
    return [[q[1],q[2]]for _,q in sorted(out.items())]
def domain(n):
    items=1+np.arange(21)*4
    c=CardEnc.atmost(lits=items.tolist(),bound=n-1,top_id=84,encoding=EncType.seqcounter)
    for start in items.tolist():
        x=list(range(start,start+4));c.append(x)
        for a,b in combinations(x,2):c.append([-a,-b])
    return c
def prove(key,n,words,core=False,solver='cadical195'):
    C,S,L,terms=setup(key)
    formula=domain(n);top=formula.nv;tag=[]
    for a,h in words:
        w=set()
        for i in a:w.symmetric_difference_update([i])
        for p in h:w.symmetric_difference_update(p)
        support(C,S,sorted(w))
        rhs=len(a)+2*len(h)-16
        assert 0<=rhs<len(h)
        lits=sorted(terms[tuple(t)]for t in h)
        opts=[]
        if core:
            tag.append(top+len(tag)+1);opts=[-tag[-1]]
        for sub in set(combinations(lits,rhs+1)):
            formula.append([-j for j in sub]+opts)
    with Solver(name=solver,bootstrap_with=formula.clauses)as s:
        assert s.solve(assumptions=tag)is False
        if core:
            idx={j-top-1 for j in s.get_core()}
            return [v for i,v in enumerate(words)if i in idx]
    return len(formula.clauses)
def verify(save=False):
    d=read(FP/'design.json');f=FP/'lower.json'
    if save:
        obj={}
        for k in 'XZ':
            n=d['choice'][k].count([])
            words=evidence(k)
            print('input',k,n,len(words),flush=True)
            for solver in ('cadical195','g4','cadical195'):words=prove(k,n,words,True,solver)
            obj[k]=words
        put(f,obj)
    obj=read(f)
    for k in 'XZ':
        n=d['choice'][k].count([])
        c=prove(k,n,obj[k])
        assert prove(k,n,obj[k],solver='g4')==c
        print('PASS period three',k,n,len(obj[k]),c,flush=True)
    assert d['period']==11 and d['capacity']==42 and 10*42<42*7+9*sum(q.count([]) for q in d['choice'].values())<=11*42
if __name__=='__main__':verify('save'in sys.argv)
