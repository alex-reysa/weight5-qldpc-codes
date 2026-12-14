"""Lower bounds without fixing an order within each group.
Average the physical-word inequalities over simultaneous translations.
The variables count how often each of the 15 possible pairs of hooks
is installed on a group. The last component counts protected checks.
"""
from general_proof import *
from scipy.optimize import linprog,milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix,vstack
from general_witness import record,restrict
def pool(code,key,full):
    rows=read(DIR/code/f'general_{key}.json')['words']
    if full:
        words=record(code,key)
        rows=rows+[[a,h]for t,b,a,h in words]
    return rows
def bound(n,k,full):
    doc,C,S,L,m,sets,Ms=case(n,k)
    rows=pool(n,k,full)
    costs,limit=weights(n,k,rows)
    allowed=np.all(costs[limit==0]==0,axis=0)
    A=csc_matrix(costs[:,allowed],dtype=float)
    gr,c=np.where(allowed)
    T=csc_matrix(np.eye(9)[gr].T);r=np.ones(9)*L
    obj=1.*(c==15)
    q=linprog(obj,A,L*limit,T,r,method='highs')
    print('relaxation',n,k,len(rows),allowed.sum(1).tolist(),q.fun,'per group',np.round(q.x[c==15],2),'active',np.count_nonzero(q.ineqlin.marginals),flush=True)
    u=milp(obj,integrality=1,constraints=[LinearConstraint(A,ub=L*limit),LinearConstraint(T,r,r)],options={'time_limit':20})
    print('integer',n,k,u.fun,u.mip_dual_bound,flush=True)

if __name__=='__main__':
    for n in (PEAK,NEXT):
        for k in 'XZ':bound(n,k,'full'in sys.argv)
