"""Choose a unimodular basis of the cycle cochains that exposes the K4 tests early."""
import numpy as np
import itertools,sys,json
from bases import *
def get(s):
    if s==10:return ([1,2,3,4,0,6,7,8,9,5],[3,5,6,8,9,0,4,2,1,7])
    if s==7:return ([(i+1)%7 for i in range(7)],[(i+3)%7 for i in range(7)])
def forms(s):
    p,q=get(s)
    m=np.eye(2*s+1,dtype=int)[1:,1:]
    h=np.zeros((s,s),int)
    for i in range(s):h[i,i]=1;h[p[i],i]=i+2;h[q[i],i]=i+s+2
    # Identity on the diagonal, P path(s), plus the first Q edge linking components.
    free=([4,9]+[i+s for i in range(s) if i!=1]) if s==10 else [s-1]+list(range(s,2*s))
    E=np.vstack([np.zeros((2,s+1),int),m[:,free]])
    out=[]
    for st in (h,h.T):
        for w in kernel((st>0).astype(np.uint8)):
            if w.bit_count()!=4:continue
            f=[i for i in range(s) if w>>i&1];v=[]
            for i,j in combinations(f,2):
                a,=np.flatnonzero(st[:,i]*st[:,j])
                v.append(E[st[a,j]]-E[st[a,i]])
            b,c,d,e,f,g=v;out.append(np.array([e+b-c,f+b-d,g+c-d]))
    return free,np.array(out)
def choose(s):
    free,g=forms(s);n=len(g);r=s+1
    rank={};groups={};best={0:(0,[])}
    for k in range(1,n+1):
        for items in itertools.combinations(range(n),k):
            mask=sum(1<<b for b in items)
            A=g[list(items)].reshape(-1,r)
            h=rank[mask]=np.linalg.matrix_rank(A)
            z,o=min((best[mask^(1<<b)] for b in items),key=lambda v:v[0])
            best[mask]=z+int(20**h//(4**(k-1))),o+[items[0]] if k==1 else o+[next(b for b in items if b not in o)]
    score,order=best[(1<<n)-1]
    seq=[];p=[];tst=0
    for i in order:
        for j,v in enumerate(g[i]):
            if np.linalg.matrix_rank(seq+[v])>len(seq):seq.append(v);p.append((i,j))
        print(i,len(seq),end=' / ')
    print('estimate',score,'det',round(np.linalg.det(seq)),p)
    return g,p,seq
if __name__=='__main__':
    for n in [7,10]:choose(n)
