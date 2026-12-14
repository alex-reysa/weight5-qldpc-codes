"""Necessary average-cost inequalities for all physical endpoint moves.
Average each logical over synchronous translations. Joint marking
histograms give this average exactly even for XOR cancellations.
"""
from fibre_moves import *
from ortools.sat.python import cp_model
from functools import lru_cache
class Density:
    def __init__(self,name,g,p=0,mode='all'):
        self.name=name
        x,z,L=source(name)
        n=len(x);s=n//L
        self.x,self.z,self.n,self.s,self.L=x,z,n,s,L
        self.p=p or L;self.g=g;self.mode=mode
        assert L%self.p==0
        idx,self.N=prepare(x,z,L,1)
        self.idx=idx
        self.totals=np.zeros((2,s,8),int)
        self.half={}
        self.loc={}
        for side,grid in enumerate([idx,idx.T]):
            rset=[];pos=np.full_like(idx,-1)
            for u,row in enumerate(grid):
                live=sorted(row[row!=0].tolist())
                if u%L==0:rset.append(live)
                assert rset[-1]==live
                for j in np.flatnonzero(row):pos[u,j]=live.index(row[j])
            self.loc['ZX'[side]]=pos
            self.half[side]=rset
        self.cuts={}
    def model(self):
        P=self.p
        m=cp_model.CpModel()
        counts=[m.new_int_var(0,P,'')for _ in range(3*self.s)]
        self.counts=counts
        self.vars=[]
        for k in range(2):
            for i in range(self.s):
                v=[m.new_int_var(0,P,'') for _ in range(8)]
                self.vars.extend(v)
                m.add(sum(v)==P)
                if self.mode!='relax':
                    types=[m.new_bool_var('')for _ in range(4)]
                    m.add_exactly_one(types)
                    if self.mode=='inner':m.add(types[0]+types[3]==0)
                    if self.mode=='perfect':m.add(types[1]==1)
                    for j in range(8):m.add(v[j]<=P*types[j.bit_count()])
                for j,t in enumerate(self.half[k][i]):
                    m.add(sum(v[z]for z in range(8)if z>>j&1)==counts[t-1])
        self.m=m
        return m
    def cut(self,k,h,w,check=True):
        n,L=self.n,self.L
        if check:
            c,s=(self.z,self.x)if k=='X'else(self.x,self.z)
            validate(c,s,n,k,h,w)
        Q=self.loc[k][:,h];ww=set(w)
        u=np.zeros_like(self.totals)
        for row in np.flatnonzero((Q>=0).any(axis=1)):
            j=Q[row];mask=sum(1<<int(r)for r in j if r>=0)
            for state in range(8):
                if (state&mask).bit_count()&1:
                    u[int(k=='X'),row//L,state]+=1-2*(row in ww)
        rhs=self.g-len(h)-len(w)
        return tuple(u.ravel().tolist()),rhs
    def insert(self,k,h,w,check=True):
        key,rhs=self.cut(k,h,w,check)
        if key in self.cuts and self.cuts[key][0]>=rhs:return False
        self.cuts[key]=rhs,[k,h,w]
        f=sum(c*z for c,z in zip(key,self.vars) if c)
        self.m.add(f>=rhs*self.p)
        return True
    def solve(self,limit=10):
        solver=cp_model.CpSolver()
        solver.parameters.max_time_in_seconds=limit
        solver.parameters.num_search_workers=1
        state=solver.solve(self.m)
        if state in (cp_model.OPTIMAL,cp_model.FEASIBLE):
            A=np.array([solver.value(t) for t in self.vars]).reshape(self.totals.shape)
            return 'open',A
        return ('unsat'if state==cp_model.INFEASIBLE else 'timeout'),None

def library(name):
    yield from smallwords(name)
    for file in sorted(D.glob(f'{name}_*_*_*.json')):
        for row in read(file)['words']:yield row

def attempt(name,g,words,mode='all',p=0,limit=10):
    t=time.monotonic()
    a=Density(name,g,p,mode)
    a.model()
    for rec in words:a.insert(*rec)
    v,R=a.solve(limit)
    print('density',name,g,mode,p or a.L,len(a.cuts),v,round(time.monotonic()-t,3),flush=True)
    if v=='open':
        print('histogram',R.sum(axis=1).tolist(),flush=True)
    return v,R,a
if __name__=='__main__':
    for mode in sys.argv[1:]:
        attempt(PEAK,20,library(PEAK),mode=mode)
