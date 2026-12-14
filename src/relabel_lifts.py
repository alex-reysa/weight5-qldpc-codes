"""Enumerate cyclically equivariant three-matching presentations of the base incidence."""
import numpy as np,json,time
from sympy.combinatorics import Permutation,PermutationGroup
from voltage import p,q,out
from collections import Counter
def match(allowed,i=0,selected=()):
    if i==10:yield selected;return
    for a in sorted(allowed[i]):
        if a not in selected:yield from match(allowed,i+1,selected+(a,))
def partitions():
    a=[{i,p[i],q[i]} for i in range(10)]
    for u in match(a):
        b=[si-{i} for si,i in zip(a,u)]
        for v in match(b):
            w=tuple(next(iter(si-{i})) for si,i in zip(b,v))
            if u<v<w:yield u,v,w

def group(v,perms):
    r=v['r'];x,y=v['shifts']
    m=[{i:0,p[i]:x[i],q[i]:y[i]} for i in range(10)]
    def lift(t):return Permutation([r*l+(j+m[i][l])%r for i,l in enumerate(t) for j in range(r)])
    u1,u2,u3=map(lift,perms)
    return int(PermutationGroup(u2*~u1,u3*~u1).order())

if __name__=='__main__':
    t=time.monotonic();parts=list(partitions())
    print('partitions',len(parts),flush=True)
    for name in ['lift8_13','lift9_128']:
        spec=json.load(open(out/(name+'.spec')))
        values=[group(spec,j) for j in parts]
        print(name,Counter(values),min(values),time.monotonic()-t,flush=True)
