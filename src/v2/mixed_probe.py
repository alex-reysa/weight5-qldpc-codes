"""Construct unequal commuting cycles and probe their short words with QEDist."""
from mixed_symbols import *
from concurrent.futures import ThreadPoolExecutor
import random,hashlib
def linear(size):
    K=np.eye(sum(size),dtype=np.uint8);s=0
    for n in size:
        assert n>=2
        v=s+np.arange(n)
        K[s+(v+1-s)%n,v]=1;s+=n
    return K
def construct(M,N,edges):
    U=linear(M);V=linear(N);A=np.zeros((sum(M),sum(N)),np.uint8)
    assert len(set(map(tuple,edges)))==len(edges)
    for i,j,t in edges:
        m,n=M[i],N[j];u=sum(M[:i]);v=sum(N[:j])
        g=gcd(m,n);assert 0<=t<g
        for k in range(0,m,g):
            r=np.arange(n);A[u+k+(r+t)%g,v+r]=1
    x=np.column_stack([A,U]);z=np.column_stack([V.T,A.T])
    return x,z
def realize(row,s,shift):
    M,N,mat=(row[p]for p in ('M','N','mat'))
    links,r=tree(M,N,mat)
    assert len(shift)==r
    return [s*t for t in M],[s*t for t in N],[[i,j,shift[k]if k>=0 else 0]for i,j,k in links]
def spec(row,s,rng):
    M,N,mat=(row[p]for p in ('M','N','mat'))
    links,r=tree(M,N,mat)
    used=defaultdict(set);v=[None]*r
    for i,j,k in links:
        if k==-1:used[i,j].add(0);continue
        d=gcd(M[i],N[j])*s
        v[k]=rng.choice(sorted(set(range(d))-used[i,j]))
        used[i,j].add(v[k])
    return realize(row,s,v)
def task(t):
    p,row,s,g,r=t
    rng=random.Random(128439+897135*p+row['j']*7751+s+13479*r)
    M,N,e=spec(row,s,rng)
    x,z=construct(M,N,e)
    out=dict(p=p,j=row['j'],k=row['k'],s=s,g=g,M=M,N=N,e=e,rep=r,upper=[])
    for key in ('XZ' if r%2==0 else 'ZX'):
        q=solve(x,z,key,timeout=90);assert q['k']==row['k']
        out['upper'].append([key,q['witness']])
        if len(q['witness'])<g:return out
    print('check candidate',out,flush=True)
    return out
def tasks(limit):
    for p in range(3,11):
        for r in read(DIR/f'formal{p}.json'):
            # The highest scale gives the most room to exceed the score.
            s,g=r['scales'][-1]
            for i in range(limit):yield p,r,s,g,i
def run(limit=1):
    cap=Counter();d=DIR/'probes.jsonl'
    with ThreadPoolExecutor(3)as pool,d.open('w')as out:
        for i,b in enumerate(pool.map(task,tasks(limit))):
            score=min(len(w)for k,w in b['upper'])
            cap[score]+=1
            print(json.dumps(b,separators=(',',':')),file=out,flush=True)
            if i%100==99:print(i+1,sorted(cap.items()),flush=True)
    print('probes',i+1,sorted(cap.items()),flush=True)
if __name__=='__main__':run(int(sys.argv[1]))

def audit():
    from cubic_upper import support
    from fractions import Fraction
    n=t=0;peak=Fraction(0);closest=-99;best=None
    for spec0,r in zip(tasks(2),map(json.loads,open(DIR/'probes.jsonl')),strict=True):
        p,row,s,g,j=spec0
        rng=random.Random(128439+897135*p+row['j']*7751+s+13479*j)
        M,N,e=spec(row,s,rng)
        assert (p,row['j'],s,g,j,M,N,e,row['k'])==tuple(r[k]for k in ('p','j','s','g','rep','M','N','e','k'))
        x,z=construct(M,N,e)
        c=min(len(w)for k,w in r['upper'])
        assert c<g and set(k for k,v in r['upper'])<={'X','Z'}
        assert gf2_rank(x)+gf2_rank(z)+row['k']==sum(M+N)
        for k,v in r['upper']:support(*((z,x)if k=='X'else(x,z)),v)
        score=Fraction(c*c*row['k'],sum(M+N))
        if score>peak:peak=score;best=r['p'],r['j'],s,j
        closest=max(c-g,closest)
        n+=1;t+=len(r['upper'])
    assert n==1422
    print('mixed probes',n,t,'verified upper words, largest score cap',str(peak),best,'nearest gap',-closest,flush=True)
