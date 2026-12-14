"""Separate the translation-averaged quartet inequalities.
For each edge there are three distinct linear costs: positive arc,
negative arc, and coincident endpoints. Their slopes depend only on
the chosen orientation, so retain a minimum intercept per pattern.
"""
from fibre_density import *
@lru_cache(16)
def positions(L):
    return np.vstack([np.zeros((1,L**3),int),np.indices((L,L,L)).reshape(3,-1)])
def quartets(name,g):
    x,z,L=source(name);n=len(x);s=n//L
    A=x[:,:n];p=positions(L)
    for k,mat in (('Z',A),('X',A.T)):
        r=np.full((s,s),-1)
        for j in range(s):
            rows=np.flatnonzero(mat[:,j*L])
            assert len(set(rows//L))==3
            r[rows//L,j]=rows%L
        for V in combinations(range(s),4):
            t=r[:,V]
            if ((t>=0).sum(1)%2).any():continue
            if set((t>=0).sum(1))-{0,2}:continue
            edges=[]
            for row,dx in enumerate(t):
                if (dx>=0).any():
                    i,j=np.flatnonzero(dx>=0)
                    edges.append([row,i,j,dx[i],dx[j]])
            assert len(edges)==6
            i,a,b,da,db=np.array(edges).T
            start=(p[a]+da[:,None])%L
            gap=(p[b]+db[:,None]-start)%L
            cost=np.minimum(gap,L-gap)
            # Even in the most favourable case a move changes the
            # minimum cost by at most one per edge.
            ix=np.flatnonzero(cost.sum(axis=0)+4<g+6)
            best={}
            for idx in ix:
                gap0=gap[:,idx].tolist()
                for o in product(*( ((0,) if not z else (1,) if 2*z<L-1 else (-1,) if 2*z>L+1 else (-1,1)) for z in gap0 )):
                    val=sum((L-w if t<0 else w)for w,t in zip(gap0,o))
                    if val+4>=g+6:continue
                    if o not in best or val<best[o][0]:best[o]=val,idx
            for orient,(val,j)in sorted(best.items(),key=lambda t:t[1]):
                h=[int(t*L+y) for t,y in zip(V,p[:,j])]
                w=[]
                for r0,u,d,o in zip(i,start[:,j],gap[:,j],orient):
                    if not o:continue
                    first,num=(u,d)if o>0 else (u+d,L-d)
                    w.extend([int(r0*L+(first+int(k=='X')+z)%L) for z in range(num)])
                assert len(w)==val
                yield k,h,w

def run(name,g,p=0,mode='all'):
    a=Density(name,g,p,mode);a.model()
    t=time.monotonic();n=0
    for k,h,w in quartets(name,g):
        n+=1;a.insert(k,h,w)
    print('adding quartets',name,g,n,len(a.cuts),round(time.monotonic()-t,2),flush=True)
    if name==PEAK:
        for rec in library(name):a.insert(*rec)
    ans,R=a.solve(30)
    print('cost screen',name,g,p or a.L,mode,len(a.cuts),ans,round(time.monotonic()-t,2),flush=True)
    if R is not None:print('profile',R.sum(axis=1).tolist(),flush=True)
    return ans,a
if __name__=='__main__':
    for p in sys.argv[1:]:
        if p.isnumeric():run(PEAK,20,int(p))
        else:run(PEAK,20,mode=p)
