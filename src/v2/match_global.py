"""Intersect the position-averaged inequalities from both projections."""
from match_mean import *
from codes import quartet
from stagger_search import tests
@lru_cache(2000)
def minimal(L,g,h):
    p=terms(L,g,h)
    if p is None:return
    # Larger index set with no larger capacity implies smaller one.
    row=[]
    for z,b in sorted(p,key=lambda t:(t[1],-len(t[0]))):
        if not any(set(z)<=set(c)for c,u in row):row.append((z,b))
    return row
@lru_cache(8)
def constants(s):
    M=base(s);E,d=edge_ids(M)
    A=np.full_like(M,-1)
    for t,e in enumerate(E):A[tuple(e)]=t
    eq=[row[row>=0].tolist()for B in (A,A.T)for row in B]
    rows=[]
    for side,items in tests(M):
        B=A.T if side else A
        rows.append(np.array([[int(B[i])for i in v]for v in items]))
    return E,eq,np.array(rows)
def system(sp,g,return_cards=False):
    s,L=sp['a'],sp['L'];E,eq,F=constants(s)
    V=np.full((s,s),-1)
    for i,j,u in sp['edges']:V[i,j]=u
    voltage=V[base(s)>0]
    assert voltage.min()>=0
    R=(voltage[F[:,:,1]]-voltage[F[:,:,0]])@G.T%L
    le={}
    for t,A in zip(R,F):
        b=minimal(L,g,tuple(map(int,t)))
        if b is None:return
        u=A.flatten().tolist()
        for row,cap in b:
            a=tuple(sorted(u[i] for i in row))
            if le.get(a,6*L)>cap:le[a]=cap
    if return_cards:return eq,list(le.items())
    return cp(L,len(E),eq,list(le.items()))
def stream(s,L,ordered=False):
    for j,o in enumerate(map(json.loads,open(OUT/'search/ceiling.jsonl'))):
        if o['s']!=s or o['L']!=L:continue
        for pm in [1,-1]:
            sp=quartet(o)
            for e in sp['edges']:e[-1]=e[-1]*pm%L
            yield [j,pm],sp
def test(s,L,g):
    t=time.monotonic();sumc=Counter();yes=[]
    for j,(o,sp) in enumerate(stream(s,L)):
        a=system(sp,g)
        if a:yes.append([o,a])
        if j%500==499:print(s,L,g,j+1,len(yes),round(time.monotonic()-t,2),flush=True)
    print('total',j+1,'feasible',len(yes),'elapse',round(time.monotonic()-t,2),flush=True)
    put(ROOTS/f'{s}_{L}_{g}.json',yes)
if __name__=='__main__':test(*map(int,sys.argv[1:]))
