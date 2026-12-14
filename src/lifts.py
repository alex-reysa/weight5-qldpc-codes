"""Cyclic centralizers of the right action. Permutations map column to row."""
from itertools import permutations,combinations
from collections import Counter
import numpy as np
import fast
from css_verify import build_clp_code

def matrix(p):
    return np.eye(len(p),dtype=np.uint8)[:,p]

def lift(p,t,r):
    return (np.array(p)[:,None]*r+(np.arange(r)+np.asarray(t)[:,None])%r).ravel()

def pair(a,u,reverse=False):
    i=np.eye(len(u),dtype=np.uint8)
    b=[[i,i],[i,matrix(u)]]
    return build_clp_code(b,[[a]]) if reverse else build_clp_code([[a]],b)

def partitions(n,lo=1):
    if n==0:yield []
    for i in range(lo,n+1):
        for p in partitions(n-i,i):yield [i]+p

def reps(s):
    for part in partitions(s):
        v=[]
        for c in part:
            i=len(v);v.extend(range(i+1,i+c));v.append(i)
        yield tuple(v)

def connected(p,q):
    seen={0}
    while True:
        new=seen|{p[i] for i in seen}|{q[i] for i in seen}
        if new==seen:return len(seen)==len(p)
        seen=new

def project(s):
    I=np.eye(s,dtype=np.uint8)
    for p in reps(s):
        x=I^matrix(p)
        for q in permutations(range(s)):
            y=x^I[:,q]
            k=2*(s-fast.rank(y))
            if k>=6 and connected(p,q):yield k,p,q

if __name__=='__main__':
    for s in range(4,9):
        counts=Counter();ex={}
        for k,p,q in project(s):
            counts[k]+=1;ex[k]=[p,q]
        print(s,counts,ex,flush=True)
