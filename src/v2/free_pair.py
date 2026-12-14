"""Enumerate short hook obstructions modulo the transitive code action."""
from mask_select import *
from itertools import product
def choices(key):
    terms=accumulate(key);P,modes,*unused=layout(N,key)
    return [j for j in modes if all(sum(u==0 and b in j for u,b in t)<=c for t,c in terms.items())]
def extend(key,name):
    d,C,S,L,m,sets,M=case(N,key)
    transforms=lifts(key);rho={}
    for g in transforms:
        rho[g[0][0]]=g
    assert len(rho)==21
    return [[sorted(rho[i][j][1]for j in v)for i in range(21)]for v in choices(key)]
def bypair(key):
    opts=extend(key,N)
    # Use the 21 isometries to fix a pair label at group 0.
    # Every nonidentity element is paired with its inverse.
    take=[]
    for g in lifts(key):
        i=g[0][0];j=next(k for k in range(21)if g[k*10][0]==0)
        if i<j:take.append(i)
    assert len(take)==10
    for q in opts:yield q
    for i in take:
        for a,b in product(opts,repeat=2):
            u=[[] for _ in range(21)];u[0]=a[0];u[i]=b[i]
            yield u
def work(t):
    k,a,j=t;r=value((N,k,a))
    return k,j,r['d']
def testall(parts=False):
    tasks=[(k,u,j)for k in 'XZ'for j,u in enumerate(bypair(k))if parts or j<5]
    tasks.sort(key=lambda x:x[2])
    with ThreadPoolExecutor(4)as p:
        cnt=Counter()
        for key,j,y in p.map(work,tasks):
            cnt[key,y]+=1
            if j<5 or j%25==24:print(key,j,y,cnt,flush=True)
        print('total',cnt)
if __name__=='__main__':testall('pairs'in sys.argv)
