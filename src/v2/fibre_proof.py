"""An order-independent check of one-step endpoint obstructions.
Rebuild constraints straight from the two parent matrices. Do not rely
on a seed list, candidate placements, or symmetry of the tested move.
"""
import time,itertools,sys
import numpy as np
from pysat.solvers import Solver
from fibre_sat import source,path,PEAK,read,replay
from cubic_upper import support
def audit(name=PEAK,g=20,engine='gc4'):
    x,z,L=source(name);n=len(x)
    item=read(path(name,g,L,'all'))
    assert item['status']=='unsat' and item['mode']=='all' and item['period']==L
    assert (x[:,:n]==z[:,n:].T).all()
    A=x[:,:n];nx,nz=len(x),len(z)
    c=np.arange(n);shift=lambda a,h: a//L*L+(a+h)%L
    for s in [x,z]:
        assert np.array_equal(s,s[shift(c,1)][:,shift(np.arange(2*n),1)])
    # The two local weight conditions are exactly equality of successive
    # marking counts. No parallel edge can cancel after moving by a step.
    m=np.arange(n)//L
    for y in (A,A.T):
        assert (y.sum(1)==3).all()
        assert all(len(set(m[v>0]))==3 for v in y)
    assert np.array_equal(x[:,n:],z[:,:n].T)
    P=x[:,n:].copy()
    assert (P[c,shift(c,-1)]==1).all() and (P[c,c]==1).all() and (P.sum(1)==2).all()
    start=time.monotonic()
    # A dense edge index using the opposite enumeration from the search.
    var=0;bits=np.zeros((n,n),int)
    for i,j in zip(*np.nonzero(A)):
        var+=1;bits[i,j]=var
    assert var==3*n
    # A relation between degree thresholds is convenient in the main
    # proof. Here truth tables enforce the counts without threshold bits.
    gates={}
    with Solver(name=engine)as solver:
        for X in (bits,bits.T):
            links=[[int(t)for t in r if t] for r in X]
            for i in range(0,n,L):
                for j in range(i+1,i+L):
                    for u,v in itertools.product(range(8),repeat=2):
                        if u.bit_count()==v.bit_count():continue
                        solver.add_clause([(-b if h>>t&1 else b)for B,h in ((links[i],u),(links[j],v))for t,b in enumerate(B)])
        seen=set()
        for k,h,w in item['pre']+item['learn']:
            assert k in ['X','Z']
            assert max(h+w)<n and min(h+w)>=0
            vec=[n+i for i in h]
            if k=='X':support(z,x,w+vec)
            else:support(x,z,h+[n+i for i in w])
            Z=bits.T if k=='X'else bits
            for r in range(L):
                mark=shift(np.array(h,int),r)
                mask=np.zeros(n,bool);mask[shift(np.array(w,int),r)]=1
                Q=Z[:,mark];touched=Q.any(axis=1)
                u=g-len(h)-int(mask[~touched].sum())
                if u<=0:continue
                terms=[]
                for row in np.flatnonzero(touched):
                    a=tuple(sorted(int(v) for v in Q[row] if v))
                    if len(a)>1 and a not in gates:
                        var+=1;gates[a]=var
                        for p in itertools.product((0,1),repeat=len(a)):
                            # One forced XOR value for this assignment.
                            solver.add_clause([(-v if b else v)for v,b in zip(a,p)]+[var if sum(p)%2 else -var])
                    q=a[0]if len(a)==1 else gates[a]
                    terms.append(q if mask[row] else -q)
                assert len({abs(t)for t in terms})==len(terms)
                q=tuple(sorted(terms)),u
                if q in seen:continue
                seen.add(q)
                if len(terms)<u:solver.add_clause([])
                else:solver.add_atmost(terms,len(terms)-u)
        print('independent truth-table encoding',name,var,len(seen),engine,round(time.monotonic()-start,2),flush=True)
        assert solver.solve() is False
        print('PASS unrestricted endpoint moves',name,g,len(item['pre'])+len(item['learn']),len(seen),engine,round(time.monotonic()-start,2),flush=True)
def verify():
    f=path(PEAK,20,20,'all')
    item=read(f)
    assert item['status']=='unsat'and len(item['pre'])+len(item['learn'])==961
    replay(f,'gc4')
    for j in range(6):
        for sign in (1,-1):
            for L,g in ((18,17),(15,15)):
                name=f'f{L}_{g-1}_{j}:{sign}';f=path(name,g,L,'all')
                assert read(f)['status']=='unsat'
                replay(f,'gc4')
    print('PASS twenty-four Fano and one Desargues unrestricted sets of endpoint moves',flush=True)
if __name__=='__main__':
    if 'truth'in sys.argv:audit()
    else:verify()
