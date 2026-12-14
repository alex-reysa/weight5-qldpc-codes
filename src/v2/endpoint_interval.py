"""Test local quartet feasibility including complementary half-circle witnesses."""
from endpoint_cuts import *
import itertools,math
def interval(L,h,g):
    assert L%2==0
    H=L//2
    p=grid(L)
    u=np.array([(p[j]-p[i]+e)%L for (i,j),e in zip(P,(0,0,0,*h))])
    out=set()
    # Complementing one of the first three intervals merely changes how
    # its origin is indexed. The parity on the three chords is essential.
    for flips in product((0,H),repeat=3):
        if not any(flips):continue
        r=u.copy()
        r[3:]=(r[3:]+np.array(flips)[:,None])%L
        cost=16+2*np.minimum(r,L-r).sum(0)
        cap=(cost-g)//2
        if cap.min()<0:return {((),-1)}
        for t in np.flatnonzero(cap<8):
            e=[]
            for j,((a,b),v)in enumerate(zip(P,r[:,t])):
                if 0<v<=H:e.append((j*2,int(p[a,t]%H)))
                if v>=H:e.append((j*2+1,int(p[b,t]%H)))
            if 2*len(e)<=cap[t]:continue
            if 2*len({P[l//2][l%2]for l,v in e})<=cap[t]:continue
            norm=tuple((q,(w-e[0][1])%H)for q,w in e)
            out.add((norm,int(cap[t])))
    return sorted(out,key=lambda u:(u[1],len(u[0])))
def sample(L,h,g,budget=50000,probe=True):
    from pysat.card import CardEnc,EncType
    U=clauses(L,h,g)
    if () in U:return 'triangle'
    def enc(a,r):return 1+int(a*L+r%L)
    cnf=[]
    for t in range(L):
        for j in range(4):
            v=[enc(2*e+p.index(j),t)for e,p in enumerate(P)if j in p]
            cnf.append(v)
            for a,b in combinations(v,2):cnf.append([-a,-b])
        for e,j in enumerate([0,0,0,*h]):cnf.append([-enc(2*e,t+j),-enc(2*e+1,t)])
        for v in U:cnf.append([-enc(a,t+j)for a,j in v])
    with Solver(name='cadical195',bootstrap_with=cnf)as S:
        S.conf_budget(budget)
        if S.solve_limited() is False:return 'quartet'
        if L%2==0:
            conn=interval(L,h,g);m=12*L;H=L//2
            for q,cap in conn:
                if cap<0:return 'anti'
                for i in range(H):
                    v=[enc(a,j+t)for a,j in q for t in (i,i+H)]
                    if len(v)<=10:
                        for group in combinations(v,cap+1):S.add_clause([-x for x in group])
                    else:
                        c=CardEnc.atmost(v,bound=cap,top_id=m,encoding=EncType.seqcounter)
                        m=max(m,c.nv);S.append_formula(c.clauses)
            S.conf_budget(budget)
            r=S.solve_limited()
            if r is False:return 'interval'
            if r is None:return 'cap'
        if not probe:return 'allowed'
        # Force the choice on one column to vary with time.
        gate=S.nof_vars()+1
        aux=[]
        for a in range(12):
            aux.append(gate+a)
            S.add_clause([-(gate+a),enc(a,0)])
            S.add_clause([-(gate+a),-enc(a,1)])
        S.add_clause(aux);S.conf_budget(budget)
        r=S.solve_limited()
        return 'flex' if r else 'uniform' if r is False else 'cap'
def catalogue(L,g):
    from antipode import metric
    A=metric(L);a=np.argwhere(A>=g-8);x,y,z=a.T
    p=np.zeros((4,4,len(a)),int);p[1,2]=x;p[1,3]=y;p[2,3]=z;p-=p.transpose(1,0,2)
    canon=x*L**2+y*L+z
    for i,j,k,l in itertools.permutations(range(4)):
        u=np.array((p[i,j]+p[j,k]-p[i,k],p[i,j]+p[j,l]-p[i,l],p[i,k]+p[k,l]-p[i,l]))%L
        canon=np.minimum(canon,u[0]*L**2+u[1]*L+u[2])
    return [tuple(map(int,r))for r in a[canon==x*L**2+y*L+z]]
if __name__=='__main__':
    L,g=20,20
    for h in [(11,9,4),(9,11,16),(5,10,5),(4,8,12)]:
        t=time.monotonic()
        print(h,sample(L,h,g),round(time.monotonic()-t,3),flush=True)
    print('classes',len(catalogue(L,g)))
