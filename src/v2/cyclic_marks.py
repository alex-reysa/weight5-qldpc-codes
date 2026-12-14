"""Fano endpoint changes equivariant under a rotation of all seven lines.

A marked incidence advances one step. The horizontal rotation can have a
vertical carry v around the seven-cycle. For v=0 we also quotient by
the multiplier 2, sending successive differences 0,1,3 into 1,3,0.
A surviving matching requires a separate logical and distance test.
"""
import numpy as np
from math import gcd
from itertools import combinations
from collections import Counter
from endpoint_cuts import qr,reduced
from endpoint_learn import make,labels,update,translate,solve,support
from antipode import metric
from codes import OUT,read,put
from pysat.solvers import Solver
from pysat.card import CardEnc,EncType
from functools import lru_cache
import sys,time,json
D=OUT/'search/cyclic_marks'
def shifts(L,x,y,v):
    return [(a+v*((j+s)//7))%L for a,s in [(x,1),(y,3)]for j in range(7)]
def choices(L,g):
    S=metric(L)+8
    step=[0]if L%7 else [0]+[k*(L//7)for k in range(1,7)]
    def vector(x,y,v):
        return [b for a,b,c in qr(7,L,shifts(L,x,y,v))[2]]
    A=np.array([vector(1,0,0),vector(0,1,0),vector(0,0,1)])
    for v in step:
        p=gcd(L,v)
        if p<2:continue
        for x in range(p):
            for y in range(L):
                if not v and min((x,y),((-y)%L,(x-y)%L),((y-x)%L,(-x)%L))!=(x,y):continue
                u=tuple((np.array([x,y,v])@A.reshape(3,-1)%L).reshape(-1,3).T)
                weights=S[u]
                assert (weights[:7]==weights[0]).all()and (weights[7:]==weights[7]).all()
                if weights.min()>=g:yield [L,g,x,y,v]
def problem(p,L,g,t):
    # The six colours fix physical site labels in the quotient.
    M,v,desc=qr(7,L,t)
    def var(edge,w):return int(1+p*(edge//7)+w%p)
    A=[]
    for i in range(p):
        for vals in [[var(7*j,i)for j in range(3)],[var(7*j,i-v[7*j])for j in range(3)]]:
            A.append(vals)
            for a,b in combinations(vals,2):A.append([-a,-b])
    for dual,h,adj in (desc[0],desc[7]):
        for q in reduced(L,h,g):
            if not q:return [[]]
            for w in range(p):
                A.append([-var(adj[a][0],adj[a][1]+w+(1-2*dual)*d)for a,d in q])
    return A
def bits(p,L,m):
    idx=np.array([int(c)for c in m]);assert idx.shape==(p,)
    h=(np.arange(3)[:,None,None]==idx[np.arange(L)%p]).astype(np.uint8)
    return np.r_[0,np.broadcast_to(h,(3,7,L)).ravel()].astype(np.uint8)
def cutset(p,L,g,t,words):
    n=7*L
    ids=labels(7,L,t)
    x,z=make(7,L,t)
    top=3*p;A=[]
    for k,u,a in words:
        if k=='X':support(z,x,a+[n+j for j in u]);v=ids.T
        else:support(x,z,u+[n+j for j in a]);v=ids
        cap=(2*len(u)+len(a)-g)//2
        if cap<0:return [[]]
        for sh in range(p):
            h=v[np.ix_(translate(a,L,sh),translate(u,L,sh))]
            old=h[h!=0]-1
            # A single selected quotient literal can pay several overlaps.
            q=(1+(old//n)*p+(old%L)%p).tolist()
            if len(q)<=cap:continue
            if len(q)<12:
                for h in combinations(q,cap+1):A.append([-i for i in h])
            else:
                m=CardEnc.atmost(q,bound=cap,top_id=top,encoding=EncType.seqcounter)
                top=m.nv;A.extend(m.clauses)
    return A
def matrices(L,t,m):
    x,z=make(7,L,t);n=7*L
    M=bits(len(m),L,m)[labels(7,L,t)]
    assert (M.sum(1)==1).all()and (M.sum(0)==1).all()
    X,Z=update(x,z,M)
    return X,Z,M
def analyze(q,limit=80):
    L,g,x,y,v=q;p=gcd(L,v);n=7*L;t=shifts(L,x,y,v)
    A=problem(p,L,g,t);words=[];record=dict(q=q,cuts=words,matched=None,status='budget')
    for i in range(limit):
        with Solver(name='cadical195',bootstrap_with=A+(cutset(p,L,g,t,words)if words else []))as s:
            if not s.solve():record['status']='unsat';break
            k=set(s.get_model())
            m=''.join(str(next(a for a in range(3)if 1+a*p+j in k)) for j in range(p))
        X,Z,M=matrices(L,t,m)
        for key in 'XZ':
            d=solve(X,Z,key,timeout=600)
            if d['exact_distance']>=g:continue
            w=np.zeros(2*n,np.uint8);w[d['witness']]=1
            if key=='X':h,r=w[n:],w[:n]^(M.T@w[n:]%2)
            else:h,r=w[:n],w[n:]^(M@w[:n]%2)
            cut=[key,np.flatnonzero(h).tolist(),np.flatnonzero(r).tolist()]
            assert cut not in words
            words.append(cut)
            break
        else:
            record['status']='candidate';record['matched']=m
            print('CANDIDATE',q,m,flush=True);break
    return record
def run(L,g,save=False,workers=2):
    from concurrent.futures import ProcessPoolExecutor
    D.mkdir(exist_ok=True);d=D/f'{L}_{g}.jsonl'
    qs=list(choices(L,g))
    start=time.monotonic()
    if save:
        done=[json.loads(q)['q']for q in d.open()]if d.exists()else[]
        assert qs[:len(done)]==done
        with ProcessPoolExecutor(workers)as pool,d.open('a')as f:
            for j,r in enumerate(pool.map(analyze,qs[len(done):],chunksize=3),len(done)+1):
                print(json.dumps(r,separators=(',',':')),file=f,flush=True)
                if j%100==0:print('phase',L,g,j,len(qs),round(time.monotonic()-start,2),flush=True)
    counts=Counter();nwords=0
    for q,row in zip(qs,map(json.loads,d.open()),strict=True):
        assert row['q']==q
        L,g,x,y,v=q;p=gcd(L,v);t=shifts(L,x,y,v)
        words=row['cuts'];m=row['matched']
        counts[row['status']]+=1;nwords+=len(words)
        A=problem(p,L,g,t)
        if words:A+=cutset(p,L,g,t,words)
        with Solver(name='cadical195',bootstrap_with=A)as s:
            if row['status']=='unsat':assert not s.solve() and m is None
            elif row['status']=='candidate':
                assert s.solve(assumptions=[1+int(a)*p+i for i,a in enumerate(m)])
                X,Z,M=matrices(L,t,m)
                assert all(solve(X,Z,k,timeout=600)['exact_distance']>=g for k in 'XZ')
            else:assert row['status']=='budget' and len(words)==80
    print('C7',L,g,len(qs),dict(counts),nwords,round(time.monotonic()-start,2),flush=True)
    return counts
if __name__=='__main__':
    for q in sys.argv[1:]:
        if '_'in q:run(*map(int,q.split('_')),save='save'in sys.argv)

def simple():
    """Z7 by Z6 symmetry in a compact presentation of the distance-16 mask."""
    from codes import construct
    v=read(OUT/'codes/mask_252_6_16.json')
    X,Z,_=construct(v['spec'])
    a,b,M=matrices(18,shifts(18,12,6,0),'120')
    def transport(phi,delta):
        q=[]
        for j in range(7):
            for i in range(18):
                t=(i+delta[j])%18
                q.append(18*phi[j]+(t%3)*6+t//3)
        assert sorted(q)==list(range(126))
        return np.asarray(q)
    rows=transport((0,1,5,3,6,2,4),(2,8,14,8,2,14,2))
    cols=transport((0,5,2,3,6,1,4),(2,8,2,8,2,14,2))
    data=np.r_[cols,126+rows]
    assert np.array_equal(a,X[rows][:,data])and np.array_equal(b,Z[cols][:,data])
    def act(j,h):
        return np.array([18*((i+j)%7)+(w+h)%18 for i in range(7)for w in range(18)])
    for j in range(7):
        for h in range(0,18,3):
            pi=act(j,h)
            assert not (pi==np.arange(126)).any()if j or h else True
            for q in (a,b):assert np.array_equal(q,q[pi][:,np.r_[pi,126+pi]])
    print('PASS C7 x C6, 42 simultaneous translations and both independent matrix equalities',flush=True)
    return rows,cols
def audit():
    cases=[(18,16),(18,17),(17,17),(19,17),(20,18),(21,18),(16,15),(15,14),(14,14),(13,13),
        (22,19),(23,19),(24,20),(25,20),(26,21),(27,22),(28,22),(29,23),(30,23)]
    a=Counter()
    for L,g in cases:a+=run(L,g)
    print('cyclic endpoint family',len(cases),a)
    simple()
