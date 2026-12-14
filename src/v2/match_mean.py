"""Necessary inequalities on edge-selection frequencies in endpoint moves.
For a quartet choose all positions. For a contiguous arc, exactly the
leading of its two endpoints is inside it. For two half-intervals this
count doubles, except at full or empty overlap.
"""
from stagger_search import *
from bound_classes import rank_table,mats
from scipy.optimize import linprog
from ortools.sat.python import cp_model
from collections import defaultdict
from codes import *
ROOTS=OUT/'search/frequencies'
@lru_cache(4)
def lifts(L):
    grid=np.indices((L,)*3,dtype=np.int16).reshape(3,-1)
    p=np.vstack([np.zeros(grid.shape[1],np.int16),grid])
    return np.array([p[j]-p[i] for i,j in P]).T.copy()
def terms(L,g,h):
    assert L%2==0
    p=lifts(L);H=L//2
    row={}
    for d in (1,2):
        for v in ([(0,0,0)]if d==1 else it.product((0,H),repeat=3)):
            if d==2 and not any(v):continue
            u=p.copy();u[:,3:]+=np.array(v)+h;u%=L
            costs=(d*(8+np.minimum(u,L-u).sum(1))-g)//2
            if costs.min()<0:return None
            keep=costs<4*d
            if not keep.any():continue
            t=u[keep];cap=costs[keep]*L//d
            # At a tie of two equal half circles a point may choose either
            # shortest arc. For half intervals both ends lie in a full row.
            a=(t>0)&(t<=H);b=(t>=H)
            sig=np.stack([a,b],axis=2).reshape(-1,12)
            if d==1:
                # Tie rows cannot count twice. Keep every orientation.
                sing=(t==H)
                if sing.any():
                    masks=[]
                    for rep,vec,y in zip(sig,sing,cap):
                        ii=np.flatnonzero(vec)
                        for w in it.product((0,1),repeat=len(ii)):
                            q=rep.copy()
                            if len(ii):q[2*ii+np.array(w)]=False
                            masks.append((q,y))
                    sig,cap=map(np.array,zip(*masks))
            y=sig.astype(np.uint16)@(1<<np.arange(12))
            mn=np.full(4096,20*L,int);np.minimum.at(mn,y,cap)
            for j in np.flatnonzero(mn<4*L):
                v=int(mn[j]);idx=tuple(i for i in range(12)if (j>>i)&1)
                if len({P[t//2][t%2]for t in idx})*L<=v:continue
                row[idx]=min(v,row.get(idx,100*L))
    return list(row.items())
def cp(L,n,eq,le):
    m=cp_model.CpModel()
    a=[m.new_int_var(0,L,'')for i in range(n)]
    for u in eq:m.add(sum(a[t]for t in u)==L)
    for row,b in le:m.add(sum(a[t]for t in row)<=b)
    s=cp_model.CpSolver();s.parameters.num_search_workers=1
    s.parameters.random_seed=1;s.parameters.cp_model_presolve=True
    r=s.solve(m)
    if r==cp_model.INFEASIBLE:return
    assert r in (cp_model.FEASIBLE,cp_model.OPTIMAL)
    v=[s.value(i)for i in a]
    assert all(sum(v[t]for t in u)==L for u in eq)and all(sum(v[t]for t in row)<=b for row,b in le)
    return v
def small(L,g,h):
    f=terms(L,g,h)
    if f is None:return
    eq=[[2*i+p.index(j)for i,p in enumerate(P)if j in p]for j in range(4)]
    le=f+[((2*i,2*i+1),L)for i in range(6)]
    return cp(L,12,eq,le)
def trial(L,g,first):
    D,F=rank_table(L,first);hist=Counter();n=0
    for t in F:
        for s in [1,-1]:
            h=tuple(map(int,(t*s)%L))
            r=small(L,g,h)
            hist[int(D[h])//L**3,bool(r)]+=1
            if r and n<10:print(h,r,flush=True);n+=1
    print(hist,flush=True)
if __name__=='__main__':trial(*map(int,sys.argv[1:]))
