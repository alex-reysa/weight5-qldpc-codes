"""Compile search jobs, including multiple vertical orbits and rectangular covers."""
import json,sys,random,itertools,math,zlib,base64
from pathlib import Path
import numpy as np
from collections import defaultdict,Counter
from bases import edge_ids,info
from cloud import start,zipped
OUT=Path('results/v2/search')
def record(m,L,step,goal,budget,cap,label,extra=None):
    e,v=edge_ids(m);k,d=info(m)
    edges=[[i,j,1+v.index(t) if t in v else 0,0] for t,(i,j) in enumerate(e)]
    return dict(a=m.shape[0],b=m.shape[1],L=L,step=step,k=k,dist=d,goal=goal,cap=cap,draws=budget,edges=edges,nvar=len(v),label=label)
def orbit(v,L,step,carry,goal,budget,cap,ix):
    s,g=v['s'],v['g']
    edges=[]
    for t,((i,j),d) in enumerate(zip(v['edges'],v['delta'])):
        for q in range(g):
            edges.append([i*g+(q+d)%g,j*g+q,1+v['v'].index(t) if t in v['v'] else 0,carry*((q+d)//g)])
    return dict(a=s*g,b=s*g,L=L,step=step,k=v['k'],dist=v['dist'],goal=goal,cap=cap,draws=budget,edges=edges,nvar=len(v['v']),label=('A1' if carry else 'A2')+f'_{s}_{g}_{ix}')
def base(v):
    m=np.zeros(v['shape'],np.uint8)
    for i,j in v['edges']:m[i,j]=1
    return m
def regular():
    data=json.loads((OUT/'projections.json').read_text())
    for name,v in data.items():
        a,b=v['shape'];k=v['k'];d=min(v['minimum'])
        if name[0]=='g' and (k>=8 or (k>=6 and a<=12) or (k==4 and a<=9)):
            m=base(v)
            for L in sorted(set([12,14,16,17,18,19,20,21,22,23,24,420//(a+b)])):
                if (a+b)*L>420:continue
                target=max(12,min(L,math.ceil(math.sqrt(5.56*(a+b)*L/k))))
                for step in [1,2,3]:
                    if L%step:continue
                    budget=2500000 if k>=8 or a==7 else 100000
                    yield record(m,L,step,target,budget,6,'A3_'+name)
        if name[0]=='c':
            # A rectangular incidence gives a lower complexity product with one all-row relation.
            m=base(v)
            for L in sorted(set([12,420//(a+b),min(420//(a+b),300//(a+b))])):
                if (a+b)*L>420 or L<12:continue
                yield record(m,L,1,12,24000,1,'rect_'+name)
def multi():
    ls=json.loads((OUT/'multi.json').read_text());groups=defaultdict(list)
    for ix,v in enumerate(ls):
        if v['k']<6:continue
        groups[v['s'],v['g'],v['k'],min(v['dist'])].append((ix,v))
    rng=random.Random(371109)
    for desc,group in sorted(groups.items()):
        for ix,v in rng.sample(group,min(4,len(group))):
            s,g,k,d=desc
            for L in sorted(set([420//(s*g*2),300//(s*g*2),14,16,18,20])):
                if not 12<=L<=35 or L*s*g*2>420:continue
                target=max(12,min(L,math.ceil(math.sqrt(5.56*2*L*s*g/k))))
                if d==2:target=min(target,2+2*L//3)
                for step in [2,1]:
                    if L%step:continue
                    for carry in [0,1]:
                        yield orbit(v,L,step,carry,target,150000 if s*g<=12 else 40000,3,ix)
def launch(tag,jobs,width=16):
    jobs=list(jobs);random.Random(64001).shuffle(jobs)
    d=OUT/tag;d.mkdir(exist_ok=True,parents=True)
    with open(d/'gauge.in','w') as out:
        for i,v in enumerate(jobs):
            v['seed']=172391+193*i
            print(i,v['a'],v['b'],v['L'],v['step'],v['goal'],v['cap'],len(v['edges']),v['nvar'],v['draws'],v['seed'],*(x for r in v['edges'] for x in r),file=out)
    (d/'tasks.json').write_text(json.dumps(jobs))
    print(tag,len(jobs),sum(v['draws']*4 for v in jobs),flush=True)
    lines=(d/'gauge.in').read_bytes().splitlines(True)
    points=width
    while True:
        ps=[base64.b64encode(zlib.compress(b''.join(lines[j::points]),9)) for j in range(points)]
        if max(map(len,ps))<=3300:break
        points*=2
    print(len(ps),max(map(len,ps)))
    (d/'points').write_bytes(b'\n'.join(ps)+b'\n')
    start(tag,['src/v2/gauge.c','src/v2/gauge_points.sh'],'sh /tmp/gauge_points.sh',d/'points',width,60,reduce=zipped(['hits.txt','budget.txt']),memory=2)
def materialize(t,f):
    v=t[f[0]];shifts=[0]+f[4:]
    assert len(shifts)==v['nvar']+1 and max(shifts)<v['L']//v['step']
    e=[[i,j,(shifts[q]+d)*v['step']%v['L']] for i,j,q,d in v['edges']]
    return dict(spec=dict(family='cycle',a=v['a'],b=v['b'],L=v['L'],edges=e),label=v['label'],goal=v['goal'],bound=f[3],origin=f[:3])
if __name__=='__main__':launch(sys.argv[1],{'regular':regular,'multi':multi}[sys.argv[1]]())
