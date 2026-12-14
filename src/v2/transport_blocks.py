"""Orbits of period-three monotone transports on a four-vertex support."""
import itertools,sys,collections,base64,json,zlib
from pathlib import Path
from functools import lru_cache
from itertools import permutations,product
from time import monotonic
import numpy as np
import cloud,watch
from codes import ROOT,OUT,read,put
DIR=OUT/'search/flow'
GROUP=list(permutations(range(4)))
@lru_cache(None)
def shifts(profile):
    # sequence of rows, one per neighbour. rotate the source time.
    return min((tuple(r[t:]+r[:t]for r in profile),t)for t in range(3))
@lru_cache(None)
def profiles():
    edges=[u for u in product(range(4),repeat=3)if sum(u)==3]
    return sorted({shifts(v)[0]for v in product(edges,repeat=3)if all(sum(t)==3 for t in zip(*v))})
def neighbours(i):
    return [j for j in range(4) if j!=i]
@lru_cache(None)
def maprow(q,p,rev,i):
    sensors=profiles()
    terms=sensors[q]
    j=p[i];ids=neighbours(j)
    rows=tuple(terms[ids.index(p[u])][::-1 if rev else 1]for u in neighbours(i))
    n,k=shifts(rows)
    return sensors.index(n),k
@lru_cache(200000)
def canonical(key):
    return min((tuple(maprow(key[p[i]],p,r,i)[0]for i in range(4)),p,r)
               for p in GROUP for r in range(2))
@lru_cache(1)
def cases():
    sensors=profiles();n=len(sensors);seen=set();reps=[]
    for v in product(range(n),repeat=4):
        if v in seen:continue
        bucket={tuple(maprow(v[p[i]],p,r,i)[0] for i in range(4))for p in GROUP for r in range(2)}
        assert v==min(bucket) and not bucket & seen
        seen.update(bucket)
        reps.append((v,len(bucket),int(any(3 in edge for j in v for edge in sensors[j]))))
    assert len(seen)==n**4
    return reps
def header():
    a=profiles();v=np.asarray(a).reshape(-1,9)
    return ('static const int moves[%d][9] = '%len(a)+json.dumps(v.tolist()).replace('[','{').replace(']','}')+';\n')
def points():
    a=cases()
    bags=[[]for j in range(16)]
    groups=collections.defaultdict(list)
    for j,(v,n,b) in enumerate(a):groups[b].append([j,b,*v])
    for k,v in groups.items():
        for i,q in enumerate(v):bags[i%16].append(q)
    return [base64.b64encode(zlib.compress((' '.join(' '.join(map(str,w))for w in bag)).encode(),9))for bag in bags]
def setup(save=False):
    print('profiles',len(profiles()),'orbits',len(cases()),collections.Counter(t[-1]for t in cases()),flush=True)
    d=DIR/'points';h=DIR/'transport.h'
    DIR.mkdir(exist_ok=True)
    h.write_text(header());a=points()
    print('point bytes',max(map(len,a)))
    assert max(map(len,a))<=3900
    d.write_bytes(b'\n'.join(a)+b'\n')
    cmd='gcc -O3 -march=native -pthread /tmp/flow_local.c -o /tmp/f; python3 -c \'import base64,zlib,os;print(zlib.decompress(base64.b64decode(os.environ["XIPER_POINT"])).decode())\' > /tmp/cases; /tmp/f < /tmp/cases > "$XIPER_RUN_OUT/counts.txt" 2> "$XIPER_RUN_OUT/ranges.bin"; wc -c "$XIPER_RUN_OUT/"*'
    inputs=['src/v2/flow_local.c',h]
    print('payload',len(cloud.payload(inputs,cmd)),flush=True)
    if save:
        t='flow3'
        cloud.start(t,inputs,cmd,d,16,75,reduce=cloud.zipped(['counts.txt','ranges.bin']),memory=4)
        watch.fetch(t)
if __name__=='__main__':setup('launch'in sys.argv)
