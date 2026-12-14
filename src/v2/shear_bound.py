"""Upper obstruction using only logical operators and perfect matchings."""
from shear import *
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
NAME='qc_400_8_19'
D=OUT/'search/shear'
def problem(name=NAME,d=20):
    doc,x,z,L=source(name)
    n=len(x);A=x[:,:n]
    I,J=np.nonzero(A)
    assert len(I)==3*n
    masks=[];rhs=[];wits=[];seen=set()
    for p in sorted(D.glob(f'{name}_*_{d}.jsonl')):
        for rec in map(json.loads,open(p)):
            if 'chosen'not in rec:continue
            for key,h,w in rec['cuts']:
                supp=h+[j+n for j in w]if key=='Z'else [j+n for j in h]+w
                witness(z if key=='X'else x,x if key=='X'else z,supp,len(supp))
                r=(2*len(h)+len(w)-d)//2
                for a in range(L):
                    u,v=translate(h,L,a),translate(w,L,a)
                    if key=='X':u,v=v,u
                    ids=tuple(np.flatnonzero(np.isin(I,v)&np.isin(J,u)).tolist())
                    if len(ids)<=r or (ids,r)in seen:continue
                    seen.add((ids,r));masks.append(ids);rhs.append(r);wits.append([key,h,w,a])
    return n,I,J,masks,rhs,wits
def fractional():
    n,I,J,masks,rhs,w=problem()
    E=np.zeros((2*n,len(I)),int);E[I,np.arange(len(I))]=1;E[n+J,np.arange(len(I))]=1
    C=np.zeros((len(rhs),len(I)),int)
    for i,m in enumerate(masks):C[i,list(m)]=1
    A=np.vstack([C,E,-E]);B=np.r_[rhs,np.ones(2*n,dtype=int),-np.ones(2*n,dtype=int)]
    print(n,len(rhs),flush=True)
    # Symmetrize the dual over all cyclic translates. There are only 30 edge classes.
    ans=linprog(B,A_ub=-csr_matrix(A.T),b_ub=np.zeros(len(I)),A_eq=np.ones((1,len(B))),b_eq=[1.],method='highs')
    print(ans.success,ans.fun,np.count_nonzero(ans.x),flush=True)
    return ans
if __name__=='__main__':fractional()
def verify():
    n,I,J,masks,rhs,w=problem()
    assert len(rhs)==670 and len(I)==600
    clauses=[]
    for ind in [I,J]:
        for k in range(n):
            v=(1+np.flatnonzero(ind==k)).tolist()
            assert len(v)==3
            clauses.append(v)
            for a,b in combinations(v,2):clauses.append([-a,-b])
    # Direct enumeration (no solver-specific cardinality encoding).
    for row,cap in zip(masks,rhs):
        assert 0<=cap<len(row)
        for m in combinations(row,cap+1):clauses.append([-i-1 for i in m])
    print('matching obstruction',len(clauses),'clauses',len(rhs),'logical inequalities',flush=True)
    for solver in ['cadical195','glucose42']:
        start=time.monotonic()
        with Solver(name=solver,bootstrap_with=clauses)as s:
            ans=s.solve()
            print(solver,ans,s.accum_stats(),round(time.monotonic()-start,2),flush=True)
            assert ans is False
