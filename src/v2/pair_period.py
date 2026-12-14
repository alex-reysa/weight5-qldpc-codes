"""Independent row orders on any periodic refinement of the check fibres.
The SAT variables include one literal per pair, plus a flag for each row.
An inequality follows from each physical logical, at every translate.
"""
from hook_general import *
from general_proof import read
from pysat.card import CardEnc,EncType
from pysat.solvers import Solver
from itertools import combinations
from time import monotonic

def inequalities(n,k,full=0):
    rows=read(DIR/n/f'general_{k}.json')['words']
    if full:rows+=[[a,h]for t,b,a,h in record(n,k)]
    return rows

def formula(n,k,p,rows,cap,core=False,local=False,subset=None,goal=None):
    doc,C,S,L,m,sets,Ms=case(n,k)
    pairs,modes,_,ins,slots=layout(n,k)
    assert L%p==0
    terms={v:j*10+u for (j,u),v in ins.items()}
    A=m//L
    groups=A*p
    flags=[11*i+11 for i in range(groups)]
    # In each group a flag disables all pairs. Otherwise exactly two
    # non-overlapping edges on the five vertices must be chosen.
    f=CardEnc.atmost(lits=flags,bound=cap,top_id=11*groups,encoding=EncType.seqcounter)
    for i,b in enumerate(flags):
        for a,h in combinations(range(10),2):
            if set(pairs[a])&set(pairs[h]):f.append([-(b-10+a),-(b-10+h)])
        for a in range(10):
            f.append([-b,-(b-10+a)])
            f.append([b]+[b-10+h for h in range(10)if h!=a])
    top=f.nv;tags=[];indices=[];cached=set()
    for ri,(a,h)in enumerate(rows):
        w=set(a)
        for u in h:w.symmetric_difference_update(u)
        oc=[terms[tuple(t)]for t in h]
        r=len(a)+2*len(h)-(goal if goal is not None else doc['d'])
        if r>=len(oc):continue
        assert 0<=r<len(oc)
        if subset is not None and ri not in subset:continue
        if local and r:continue
        if core:
            tags.append(top+len(tags)+1)
            indices.append(ri)
        for z in range(p):
            edge=[11*((q//10//L)*p+(q//10+z)%p)+1+q%10 for q in oc]
            for g in set(combinations(edge,r+1)):
                v=tuple(sorted(set(g)))
                if v in cached:continue
                cached.add(v)
                f.append([-j for j in v]+([-tags[-1]]if core else []))
    return f.clauses,tags,indices

def test(n,k,p,rows,cap=0,core=False,solver='cadical195',limited=False):
    t=monotonic()
    clauses,tags,indices=formula(n,k,p,rows,cap,core)
    with Solver(name=solver,bootstrap_with=clauses)as s:
        if limited:s.conf_budget(80000)
        q=s.solve_limited(assumptions=tags)if limited else s.solve(assumptions=tags)
        print(n,k,p,cap,len(rows),len(clauses),q,round(monotonic()-t,2),flush=True)
        if not q and q is not None and core:
            ids=set(s.get_core())
            return [rows[i]for i,j in zip(indices,tags) if j in ids]
        if q:
            v=set(s.get_model())
            return [[j for j in range(10)if 11*i+1+j in v]for i in range(9*p)]
    return q

if __name__=='__main__':
    for n in PEAK,NEXT:
        for k in 'XZ':
            rows=inequalities(n,k,'full'in sys.argv)
            L=case(n,k)[3]
            for p in [p for p in range(1,L+1)if L%p==0]:
                for cap in sorted({0,p-1,2*p-1,3*p-1}):
                    r=test(n,k,p,rows,cap,limited=True)
                    if r is not False:break
