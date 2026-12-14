"""Full physical (one choice per check) search with the cycle pair always available."""
from all_match import *
from itertools import chain
def usable(n,k,rows,goal):
    terms,_=variables(n,k)
    heads={}
    for sites,pairs in rows:
        sites=list(sites); h=[]
        for pair in pairs:
            if tuple(pair) in terms:h.append(tuple(pair))
            else:sites.extend(pair)
        a=set()
        for i in sites:a.symmetric_difference_update([i])
        if len(a)+len(h)>=goal:continue
        q=tuple(sorted(terms[e]for e in h))
        if q not in heads or len(heads[q][0])>len(a):heads[q]=(sorted(a),sorted(h))
    return list(heads.values())
def check_full(n,k,rows,target,perfect=True,solver='cadical195',minimize=False):
    doc,C,S,L,m,links,_=case(n,k)
    terms,cnf=variables(n,k)
    if not perfect:cnf=cnf[:m*4]
    tags=[];top=3*m;rules=set()
    for a,h in rows:
        word=set(a)
        assert len(word)==len(a)
        for q in h:word.symmetric_difference_update(q)
        support(C,S,sorted(word))
        cap=len(a)+2*len(h)-target
        ids=[terms[tuple(q)]for q in h]
        assert 0<=cap<len(h)
        tag=[]
        if minimize:tags.append(top+len(tags)+1);tag=[-tags[-1]]
        for t in range(L):
            ids0=[]
            for q in h:
                p=tuple(sorted(v//L*L+(v+t)%L for v in q))
                if terms[p]:ids0.append(terms[p])
            need=cap+1-(len(h)-len(ids0))
            for subset in combinations(ids0,max(0,need)):
                r=tuple(sorted(set(subset)))
                if r in rules:continue
                rules.add(r)
                cnf.append([-w for w in r]+tag)
    with Solver(name=solver,bootstrap_with=cnf)as so:
        result=so.solve(assumptions=tags)
        print('physical',n,k,target,perfect,solver,len(rows),len(cnf),result,flush=True)
        if result:return None
        assert result is False
        if minimize:
            core=set(so.get_core())
            return [row for row,t in zip(rows,tags)if t in core]
    return len(cnf)
def collect(n,k,goal):
    from pulse_min import evidence,N
    rows=evidence(k)if n==N else seed(n,k)
    return usable(n,k,rows,goal)
def minimal(n,k,g):
    rows=collect(n,k,g)
    for perfect in (False,True):
        r=check_full(n,k,rows,g,perfect,minimize=True)
        if r is None:continue
        for s in ('g4','cadical195','g4'):
            r=check_full(n,k,r,g,perfect,s,True)
        return dict(n=n,k=k,g=g,perfect=perfect,words=r)
def run(args):
    from pulse_min import N
    for n,g in ((N,16),(NEXT,21),(NEXT,20),(PEAK,21),(PEAK,22)):
        if n not in args and 'all'not in args:continue
        for k in 'XZ':
            f=DIR/n/f'physical_{g}_{k}.json'
            if 'save'in args:
                r=minimal(n,k,g)
                if r:put(f,r)
            if f.exists():replay(n,k,g)
def replay(n,k,g):
    q=read(DIR/n/f'physical_{g}_{k}.json')
    assert (q['n'],q['k'],q['g'])==(n,k,g)
    a,b=[check_full(n,k,q['words'],g,q['perfect'],s)for s in ('cadical195','g4')]
    assert a and a==b
if __name__=='__main__':run(sys.argv[1:])
