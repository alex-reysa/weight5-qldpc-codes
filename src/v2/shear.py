"""Counterexample-guided QEDist search over periodic perfect matchings.
An accepted code always requires the separate ordinary two-solver workflow.
"""
from codes import *
from pysat.solvers import Solver
from pysat.card import CardEnc,EncType
from itertools import combinations
from collections import Counter
import time
def source(name):
    doc=read(OUT/'codes'/(name+'.json'))
    sp=doc['spec'];assert sp['family']=='cycle'
    x,z,_=construct(sp)
    return doc,x,z,sp['L']

def translate(ids,L,a):return [int(i//L*L+(i+a)%L)for i in ids]
def prepare(x,z,L,T):
    N=len(x);assert x.shape==z.shape==(N,2*N) and L%T==0
    adj=x[:,:N];assert (adj.sum(0)==3).all() and (adj.sum(1)==3).all()
    # A variable names an edge modulo simultaneous translation by T.
    ix=np.zeros_like(adj,dtype=np.int32);cnt=0
    for j in range(N):
        if j%L>=T:continue
        for i in np.flatnonzero(adj[:,j]):
            cnt+=1
            ix[[i//L*L+(i+r)%L for r in range(0,L,T)],
               [j//L*L+(j+r)%L for r in range(0,L,T)]]=cnt
    assert ((ix>0)==adj).all() and cnt==3*N*T//L
    return ix,cnt
def update(x,z,M):
    n=len(x)
    # T = [[I,0],[M,I]] = T^{-1}
    xx=x.copy();xx[:,:n]^=x[:,n:]@M%2
    zz=z.copy();zz[:,n:]^=z[:,:n]@M.T%2
    for C in (xx,zz):
        assert np.all(C.sum(1)==5)
        test=C@C.T;np.fill_diagonal(test,0);assert test.max()<=1
    assert np.all(xx.sum(0)+zz.sum(0)==5) and not (xx@zz.T%2).any()
    return xx,zz
def solve_sat(name,t,goal,cap=50,solver='cadical195',warm=False):
    doc,x,z,L=source(name)
    path=OUT/'search/shear'/(f'{name}_{t}_{goal}'+('_joined'if warm else '')+'.jsonl');path.parent.mkdir(exist_ok=True,parents=True)
    assert not path.exists(),path
    n=len(x);ix,count=prepare(x,z,L,t)
    sat=Solver(name=solver);start=time.monotonic();seen=set();hist=Counter()
    for matrix in (ix,ix.T):
        for row in matrix:
            edge=row[row!=0].tolist()
            sat.add_clause(edge)
            for a,b in combinations(edge,2):sat.add_clause([-a,-b])
    def cuts(key,h,w):
        # Hamming cost of (h,w+M h) = 2 wt(h)+wt(w)-2 sum of incidences.
        # The same formula with M^T applies to X. Every translate in the
        # original cyclic product is also logical and gives a valid cut.
        nonlocal count
        rhs=(2*len(h)+len(w)-goal)//2
        jx=ix if key=='Z' else ix.T
        for a in range(t):
            part=jx[np.ix_(translate(w,L,a),translate(h,L,a))]
            lits=tuple(sorted(part[part!=0].tolist()))
            if rhs>=len(lits) or (lits,rhs) in seen:continue
            seen.add((lits,rhs))
            if rhs<0:sat.add_clause([]);continue
            if len(lits)<=8:
                for v in combinations(lits,rhs+1):sat.add_clause([-b for b in v])
            else:
                a=CardEnc.atmost(list(lits),bound=rhs,top_id=count,encoding=EncType.seqcounter)
                count=max(count,a.nv);sat.append_formula(a.clauses)
    def cut(key,w,M):
        sites=np.zeros(2*n,np.uint8);sites[w]=1
        if key=='Z':h,v=sites[:n],sites[n:];u=v^(M@h%2)
        else:h,v=sites[n:],sites[:n];u=v^(M.T@h%2)
        l=np.flatnonzero(h).tolist();a=np.flatnonzero(u).tolist()
        w0=l+[n+i for i in a] if key=='Z' else a+[n+i for i in l]
        witness(z if key=='X'else x,x if key=='X'else z,w0,len(w0))
        cuts(key,l,a)
        return l,a
    if warm:
        for other in sorted(path.parent.glob(f'{name}_*_{goal}.jsonl')):
            for obj in map(json.loads,open(other)):
                for key,h,w in obj.get('cuts',[]) if 'step'in obj and 'chosen' in obj else []:cuts(key,h,w)
    with open(path,'x')as out:
        def log(**kw):print(json.dumps(kw,separators=(',',':')),file=out,flush=True)
        for step in range(cap):
            sat.conf_budget(2000000 if warm else 150000)
            ok=sat.solve_limited()
            if not ok:
                print(name,t,step,ok,'constraints',len(seen),hist,flush=True)
                log(status='unsat' if ok==False else 'budget',step=step,cuts=len(seen))
                break
            bits=np.zeros(ix.max()+1,np.uint8)
            bits[[j for j in sat.get_model() if 0<j<len(bits)]]=1
            M=bits[ix];assert (M.sum(1)==1).all() and (M.sum(0)==1).all()
            xx,zz=update(x,z,M);dist={};learn=[]
            for key in ('XZ'if step%2==0 else 'ZX'):
                r=solve(xx,zz,key,timeout=900)
                d=r['exact_distance'];dist[key]=d;hist[d]+=1
                if d<goal:
                    h,w=cut(key,r['witness'],M);learn.append([key,h,w])
                    break
            log(step=step,chosen=bits.nonzero()[0].tolist(),ds=dist,cuts=learn)
            if step<3 or step%10==9:print(name,t,step,dist,len(seen),round(time.monotonic()-start,2),flush=True)
            if min(dist.values())>=goal:
                print('HIT',name,t,dist,step,flush=True)
                log(status='candidate',step=step);break
        else:log(status='cap',steps=cap,hist=dict(hist))
    sat.delete()
if __name__=='__main__':
    name=sys.argv[1];g=int(sys.argv[2]);cap=int(sys.argv[3])
    for t in map(int,sys.argv[4:]):solve_sat(name,t,g,cap)
