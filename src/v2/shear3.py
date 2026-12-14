"""Nonuniform full-circle searches using endpoint exchanges on the 3x3 support."""
import itertools as it,sys,time
from functools import lru_cache
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from pysat.solvers import Solver
from pysat.card import CardEnc,EncType
import complete3,pairs
from codes import OUT,read,put,construct,solve,witness,graph,json,sectors
from shear import update,prepare,translate
BASE=OUT/'search/shear3'
@lru_cache(None)
def vertices(L,a,b,g):
    """For each of nine endpoint choices, test all relative positions.
    Minimize the three vertical fillings independently."""
    V=(np.arange(L)[None,:,None]+np.array([0,a,b])[None,None,:]+
       (np.eye(3,dtype=int)[None]-np.eye(3,dtype=int)[:,None]).reshape(9,1,3))%L
    t=2+np.minimum(V,L-V).sum(2)
    return int(t.max(0).min()),np.argwhere(t<g).tolist()

def design(L,g):
    db={q:vertices(L,*q,g)[0] for q in pairs.representatives(L)}
    return complete3.design(L,db,g)
def uvolts(v):return np.array([[0,0,0],[0,v[0],v[1]],[0,v[2],v[3]]],dtype=int)
def pre(L,v,g,T=None):
    if T is None:T=L
    M=uvolts(v)
    # Each bit selects an edge from a horizontal site to an
    # X-check replica (also the corresponding vertical site).
    t=np.arange(L)
    I=(np.arange(9)*T)[:,None].reshape(3,3,1)+t%T+1
    J=I.transpose(1,0,2)
    J=np.take_along_axis(J,(t-M.T[:,:,None])%L,2)
    sat=Solver(name='cadical195')
    def one(ids):
        sat.add_clause(ids)
        for i,j in it.combinations(ids,2):sat.add_clause([-i,-j])
    for m,e,sgn in [(M,I,1),(M.T,J,-1)]:
        for row in e[:,:,:T].reshape(3,-1).T.tolist():one(row)
        for a,b in it.combinations(range(3),2):
            # For the transpose reverse time so both sectors move by +1.
            d=m[:,b]-m[:,a]
            r,h=(d[1:]-d[0])%L
            _,bad=vertices(L,int(r),int(h),g)
            for idx,c in bad:
                left=e[idx//3,a,:T];right=e[idx%3,b,(t[:T]+sgn*(c-d[0]))%L]
                for i,j in zip(left.tolist(),right.tolist()):
                    sat.add_clause([-i,-j])
    return sat,I,J
def audit(L,g):
    a=time.monotonic();V=design(L,g)
    ok=[]
    for v in V:
        s,I,J=pre(L,v,g)
        if s.solve():ok.append(v)
        s.delete()
    print(L,g,len(V),len(ok),round(time.monotonic()-a,2),ok[:2],flush=True)
    return ok
if __name__=='__main__':
    for args in sys.argv[1:]:
        L,g=map(int,args.split(','))
        d=audit(L,g)
        put(BASE/f'pool{L}_{g}.json',d)
