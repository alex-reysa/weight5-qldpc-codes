"""Compact worker packet. Expand the common integer basis once per mask."""
from itertools import combinations
from math import prod,gcd
import os,base64,zlib,json,random

def stream(cfg):
    for mx,m,ds,F,modes in cfg:
        first,maximum,ls=modes
        for tag,L in enumerate(ls,first):
            rad=[gcd(d,L) for d in ds];cols=[i for i,k in enumerate(rad) if k>1]
            rad=[rad[i] for i in cols];size=prod(rad)
            budget=min(maximum,size)
            pr=random.Random(9371221+tag);seed=pr.randrange(size);step=pr.randrange(1,size)
            while gcd(step,size)!=1:step+=1
            E=[(c,[u[j]*(L//k)%L for j,k in zip(cols,rad)]) for c,u in F]
            rows=[dict(E[j:j+5]) for j in range(0,len(E),5)]
            bad=set()
            for sector in (rows[:mx],rows[mx:]):
                for u,v in combinations(sector,2):
                    for a,b in combinations(sorted(u.keys()&v.keys()),2):
                        bad.add(tuple((s-t+q-p)%L for s,t,q,p in zip(u[a],v[a],v[b],u[b])))
            line=[tag,L,m,len(rad),len(bad),2,size,budget,seed,step,*rad,mx]
            for c,w in E:line.extend([c,*w])
            for row in sorted(bad):line.extend(row)
            yield tag,line
if __name__=='__main__':
    for i,row in stream(json.loads(zlib.decompress(base64.b64decode(os.environ['XIPER_POINT'])))):
        print(*row)
