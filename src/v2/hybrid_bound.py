"""A fractional certificate for arbitrary site-dependent LR omissions.
Sum translated copies of each lifted inequality before solving the small LP.
Only nonnegative integer combinations are needed in the verifier.
"""
from hybrid_min import *
from fractions import Fraction
from math import lcm,gcd
from functools import reduce

def encode(name,key,cuts,validate=False):
    doc,C,S,L,m,sets,Ms=case(name,key);d=doc['d']
    opts=[[(i,j)for j in sorted(sets[i*L])if j!=-1]for i in range(9)]
    terms={t:(i//L,j)for i,o in enumerate(sets)for j,t in o.items()}
    index={p:3*i+b for i,row in enumerate(opts)for b,p in enumerate(row)}
    if validate:
        # Each one-step translation maps both checks and their available
        # pair labels as claimed. Every constraint therefore has L translates.
        def shift(j):return (j//L)*L+(j+1)%L
        for r in [C,S]:
            assert np.array_equal(r[np.ix_([shift(v)for v in range(len(r))],[shift(j)for j in range(2*m)])],r)
        for i,pairs in enumerate(sets):
            for v,p in pairs.items():assert sorted(map(shift,p))==list(sets[shift(i)][v])
    A=np.zeros((len(cuts),27),int);b=np.zeros(len(cuts),int)
    for r,(a,h) in enumerate(cuts):
        w=set(a)
        assert len(a)==len(w)
        for pair in h:
            w.symmetric_difference_update(pair)
            i,j=terms[tuple(pair)]
            if j==-1:A[r,3*i:3*i+3]+=1
            else:A[r,index[i,j]]+=1
        if validate:support(C,S,sorted(w))
        # At most |a|+2|h|-d hooks may stay available in this decomposition.
        b[r]=len(a)+2*len(h)-d
        assert b[r]>=0
    return A,b
def solve_lp(name,key,save=False):
    from scipy.optimize import linprog
    cuts=list(violations(name,key).values())
    A,b=encode(name,key,cuts)
    G=np.kron(np.eye(9,dtype=int),np.ones(3,dtype=int))
    # Maximize total unflagged proportion. Each fibre has mass <=1.
    r=linprog(-np.ones(27),A_ub=np.vstack([A,G]),b_ub=np.r_[b,np.ones(9)])
    assert r.success
    rats=[Fraction(float(-x)).limit_denominator(100000)for x in r.ineqlin.marginals]
    k=lcm(*(q.denominator for q in rats));z=[int(q*k)for q in rats]
    selected=[[v,*cuts[i]]for i,v in enumerate(z[:-9])if v]
    proof=dict(name=name,sector=key,scale=k,caps=z[-9:],rows=selected)
    print(name,key,9+r.fun,k,len(selected),flush=True)
    if save:put(DIR/name/f'fraction_{key}.json',proof)
    return proof
def audit(proof):
    name,key=proof['name'],proof['sector']
    A,b=encode(name,key,[row[1:]for row in proof['rows']],True)
    w=np.array([row[0]for row in proof['rows']],object);y=np.array(proof['caps'],object)
    k=proof['scale']
    assert k>0 and all(type(x)==int and x>=0 for x in [*w,*y,k])
    assert np.all(w@A+np.repeat(y,3)>=k)
    total=w@b+sum(y)
    return Fraction(9*k-total,k)
if __name__=='__main__':
    for name in (PEAK,NEXT):
        for key in 'XZ':
            print(audit(solve_lp(name,key,'save'in sys.argv)))
