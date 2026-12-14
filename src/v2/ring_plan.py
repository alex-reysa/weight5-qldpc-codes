"""Smith coordinates for paired-difference equations over arbitrary Z/L.
The C sampler tests full binary ranks even for repeated roots."""
from masks import *
from math import gcd,prod
from pathlib import Path
import cloud,watch,time,base64,zlib
D=Path('results/v2/search')
def smith(sys):
    from sympy.polys.matrices import DomainMatrix
    from sympy.polys.domains import ZZ
    from sympy.polys.matrices.normalforms import smith_normal_decomp
    n=len(sys['free'])
    rows=[[dict(v).get(i,0) for i in range(n)] for v in sys['rows']]
    A=DomainMatrix.from_list(rows,ZZ)
    G,U,V=smith_normal_decomp(A)
    assert (U*A*V)==G
    diag=[int(G[i,i].element) for i in range(min(G.shape))]
    return diag+[0]*(n-len(diag)),[list(map(int,r)) for r in V.to_list()]
def adapt(sys,info,L):
    diag,V=info
    rad=[gcd(L,t) for t in diag];ids=[j for j,t in enumerate(rad) if t>1]
    if not ids:return
    r=len(ids);basis=[[row[i]*(L//rad[i])%L for i in ids] for row in V]
    def form(row):return tuple(sum(basis[i][t]*c for i,c in row)%L for t in range(r))
    assert all(not any(form(row)) for row in sys['rows'])
    bad=sorted(set(form(row) for row in sys['bad']))
    if not all(any(w) for w in bad):return
    edges=[[i,j]+(basis[sys['free'][i,j]] if (i,j) in sys['free'] else [0]*r) for i,j in sys['e']]
    return dict(L=L,rad=[rad[i] for i in ids],edges=edges,bad=bad)
def systems():
    A=json.loads((D/'masks/templates.json').read_text());B=list(map(json.loads,open(D/'cover5a/templates.jsonl')))
    seen=set()
    for j,row in enumerate(A+B):
        n=row['n'];x,z=row['x'],row['z'];tag=row.get('tag','binary')
        if n!=len(x)+len(z):continue
        if tag=='ring' and n>14:continue
        ident=x,z,row['pairs']
        if str(ident) in seen:continue
        seen.add(str(ident))
        yield j,tag,row,equations(*ident)
def tasks():
    rng=random.Random(82827)
    for i,group,item,sys in systems():
        h=smith(sys);m=item['n'];mx=len(item['x'])
        for L in range(max(3,(100+m-1)//m),420//m+1):
            if group=='ring' and L%2==1:continue
            u=adapt(sys,h,L)
            if not u:continue
            size=prod(u['rad']);assert 0<size<2**64
            seed=0;step=1
            while gcd(step,size)!=1:step+=1
            basic={'sparse':60000,'double':200000,'random':42000,'binary':110000,'ring':8000}[group]
            yield dict(**u,sys=i,kind=group,cols=m,mx=mx,size=size,seed=seed,step=step,budget=min(size,basic),cap=2)
def fmt(j,u):
    code=[j,u['L'],u['cols'],len(u['rad']),len(u['bad']),u['cap'],u['size'],u['budget'],u['seed'],u['step'],*u['rad'],u['mx']]
    for i,k,*w in u['edges']:code.extend([k,*w])
    for r in u['bad']:code.extend(r)
    return (' '.join(map(str,code))+'\n').encode()
def plan(tag='ringB'):
    d=D/tag;d.mkdir(exist_ok=True)
    raw=d/'inputs.jsonl'
    if not raw.exists():
        t=time.monotonic()
        with open(d/'inputs.tmp','w') as f:
            for v in tasks():print(json.dumps(v,separators=(',',':')),file=f)
        (d/'inputs.tmp').rename(raw);print('generated',time.monotonic()-t,flush=True)
    cfg=list(map(json.loads,open(raw)));n=16
    print(len(cfg),sum(t['budget']for t in cfg),Counter(t['kind']for t in cfg),flush=True)
    from ring_feed import stream
    by=defaultdict(list)
    for j,v in enumerate(cfg):
        by[v['sys']].append([j,v['L'],v['budget']])
        pr=random.Random(9371221+j);v['seed']=pr.randrange(v['size']);v['step']=pr.randrange(1,v['size'])
        while gcd(v['step'],v['size'])!=1:v['step']+=1
    raw.write_text(''.join(json.dumps(v,separators=(',',':'))+'\n' for v in cfg))
    items=[]
    for i,group,item,sys in systems():
        if not by[i]:continue
        diag,V=smith(sys)
        choice=[j for j,d0 in enumerate(diag) if abs(d0)!=1]
        F=[[c,[V[sys["free"][r,c]][j] for j in choice] if (r,c) in sys["free"] else [0]*len(choice)]for r,c in sys['e']]
        ids,ls,sizes=zip(*by[i])
        assert all(v==ids[0]+j for j,v in enumerate(ids))
        bag=[sys['nx'],item['n'],[diag[j] for j in choice],F,[ids[0],max(sizes),list(ls)]]
        for j,line in stream([bag]):assert list(map(int,fmt(j,cfg[j]).split()))==line
        items.append(bag)
    def zipit(v):return base64.b64encode(zlib.compress(json.dumps(v,separators=(',',':')).encode(),9))
    groups=[[]for _ in range(16)];load=[0]*16
    for bag in sorted(items,key=lambda v:-v[-1][1]*len(v[-1][-1])):
        k=load.index(min(load))
        if len(zipit(groups[k]+[bag]))>3800:groups.append([bag]);load.append(bag[-1][1]*len(bag[-1][-1]))
        else:groups[k].append(bag);load[k]+=bag[-1][1]*len(bag[-1][-1])
    pts=list(map(zipit,groups))
    assert max(map(len,pts))<=3900
    print('points',len(pts),max(map(len,pts)),flush=True)
    (d/'points').write_bytes(b'\n'.join(pts)+b'\n')
    return d
def launch(tag):
    d=plan(tag)
    cmd='''gcc -O3 -march=native -pthread /tmp/ring_rank.c -o /tmp/rank; python3 /tmp/ring_feed.py >/tmp/input; /tmp/rank </tmp/input > "$XIPER_RUN_OUT/hits.txt" 2> "$XIPER_RUN_OUT/budget.txt"'''
    cloud.start(tag,['src/v2/ring_rank.c','src/v2/ring_feed.py'],cmd,d/'points',minutes=60,reduce=cloud.zipped(['hits.txt','budget.txt']),memory=2)
    watch.fetch(tag)
if __name__=='__main__':
    if 'submit' in sys.argv:launch('ringB')
    else:plan()
