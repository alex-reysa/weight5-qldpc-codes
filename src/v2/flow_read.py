"""Read and validate the local transport tables and budgets, retaining raw bits.
Nothing in this module links the global results to proof of a general maximum.
"""
import collections
from pathlib import Path
from functools import lru_cache
from transport_blocks import cases,profiles,points,header,DIR,OUT,ROOT
import struct,sys
import numpy as np
from codes import read,put
PATH=OUT/'recovery/flow3/merged'
def records():
    with (PATH/'ranges.bin').open('rb')as f:
        while True:
            w=f.read(16)
            if not w:break
            i,L,g,n=struct.unpack('<4i',w)
            b=27*L**3
            assert n==(b+7)//8
            v=np.unpackbits(np.frombuffer(f.read(n),np.uint8),bitorder='little')
            assert len(v)==8*n and not v[b:].any()
            yield i,L,g,v[:b].view(bool).reshape((3,3,3,L,L,L))

def verify(save=False):
    import resume_points
    assert resume_points.collect("flow3",["counts.txt","ranges.bin"],save)[0]==PATH
    assert points()==(DIR/'points').read_bytes().splitlines()
    assert header()==(DIR/'transport.h').read_text()
    todo={(i,L,g)for i,(row,num,b)in enumerate(cases())for L,g in [(18,17),(21,20),(21,18)] if g!=18 or not b}
    result={};missing={}
    for row in (PATH/'counts.txt').read_text().splitlines():
        i,L,g,n,a,b,c=map(int,row.split());key=i,L,g
        todo.remove(key)
        assert 0<=c<=b<=a<=n==27*L**3
        if L==18:assert a==b
        if b:missing[key]=b
        r=result.setdefault((L,g,cases()[i][2]),[0]*7)
        for j,x in enumerate([1,n,a,b,c,int(b>0),int(c>0)]):r[j]+=x
    assert not todo
    for i,L,g,v in records():
        assert int(v.sum())==missing.pop((i,L,g))
    assert not missing
    out=[]
    for (L,g,jump),r in sorted(result.items()):
        print('transport',L,g,jump,*r,flush=True)
        out.append(dict(L=L,g=g,jump=jump,orbits=r[0],trials=r[1],first=r[2],passed=r[3],higher=r[4],live=r[5],live_plus=r[6]))
    f=DIR/'summary.json'
    if save:put(f,out)
    assert read(f)==out
    return out

@lru_cache(2)
def allowed(L,g):
    rows={i:v for i,l,t,v in records()if l==L and t==g}
    lookup=np.zeros(len(cases()),np.int32)
    for j,i in enumerate(sorted(rows),1):lookup[i]=j
    A=np.zeros((len(rows)+1,27,L,L,L),bool)
    for i,v in rows.items():A[lookup[i]]=v.reshape(27,L,L,L)
    return A,lookup
if __name__=='__main__':verify('save'in sys.argv)
