"""Replayable certificates for the simple, connected, cubic cyclic products.
Upper bounds use explicit Z or X witnesses on residual voltage classes."""
import classify,complete3,subgraph,bound_classes,symmetry,antipode,double
from codes import *
from bases import kernel
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict,Counter
import networkx as nx
import math,time,itertools
CUBIC=OUT/'search/cubic'
def support(check,stab,w):
    n=check.shape[1]
    assert w and len(w)==len(set(w)) and min(w)>=0 and max(w)<n
    assert not (check[:,w].sum(1)%2).any()
    piv={}
    for r in np.packbits(stab,axis=1,bitorder='little'):
        y=int.from_bytes(r,'little')
        while y:
            i=y.bit_length()
            if i in piv:y^=piv[i]
            else:piv[i]=y;break
    x=sum(1<<j for j in w)
    while x:
        j=x.bit_length()
        if j not in piv:return
        x^=piv[j]
    raise AssertionError('trivial support')
def short_cert(task):
    name,spec,g=task
    x,z,_=construct(spec)
    for key,c,s in sectors(x,z):
        a=solve(x,z,key)
        if a['exact_distance']<g:
            return [name,key,sorted(a['witness'])]
    raise ArithmeticError(task)
def check_cert(task,r):
    name,spec,g=task
    assert name==r[0] and r[1] in 'XZ' and len(r[2])<g
    x,z,_=construct(spec)
    c,s=(z,x) if r[1]=='X' else (x,z)
    support(c,s,r[2])
def proofset(f,tasks,save,workers=3):
    if save:
        CUBIC.mkdir(exist_ok=True)
        with ThreadPoolExecutor(workers) as po,open(CUBIC/f,'w') as fp:
            for row in po.map(short_cert,tasks):print(json.dumps(row),file=fp,flush=True)
    for task,r in zip(tasks,map(json.loads,open(CUBIC/f)),strict=True):check_cert(task,r)
    print('upper witnesses',f,len(tasks),flush=True)
def classification():
    # An independent re-enumeration starting from the column supports of a row basis.
    assert json.loads(json.dumps(classify.enumerate_classes()))==read(OUT/'search/classes.json')
    p=read(OUT/'search/projections.json')
    for s in (7,10):
        x,z,_=construct(quartet(dict(s=s,L=3,shifts=[0]*(2*s))))
        M=x[:,:s*3].reshape(s,3,s,3).any((1,3)).astype(np.uint8)
        G=classify.graph(M)
        h=classify.graph(classify.base(p['g7_0' if s==7 else 'g10_1']))
        assert nx.is_isomorphic(G,h)
    assert np.all(classify.base(p['a3_0'])==1)
def triple(save=False):
    # Verify the 3x2 witnesses used as upper bounds in 3x3 and 6x6 with twins.
    grp=defaultdict(dict)
    for v in map(json.loads,open(OUT/'search/pair-bounds.jsonl')):
        L,a,b,d,w=[v[j] for j in ['L','a','b','d','w']]
        x,z,_=construct(complete3.pair(L,a,b));assert len(w)==d and (a,b) not in grp[L]
        support(x,z,w);grp[L][a,b]=d
    assert sum(len(v) for v in grp.values())==10818
    for L,g in classify.bounds(6,3,True):
        assert max(grp[L].values())<g
    # A vertical relation supported on the three common rows must be 111 or 000.
    vals=[len(m) for k,G,m,w in double.pkg('a6_3') if k==2]
    assert vals and set(vals)=={3}
    print('pair witnesses',sum(len(v) for v in grp.values()),flush=True)
    tasks=[]
    for L,g in classify.bounds(3,2,True):
        assert set(grp[L])==set(complete3.representatives(L))
        for v in sorted(complete3.design(L,grp[L],g)):
            tasks.append(([L,*v],complete3.spec3(L,v),g))
    proofset('triple.jsonl',tasks,save)
def quartets(save=False):
    checked=set()
    for s in (7,10):
        symmetry.automorphisms(s);antipode.verify(s)
        for L,g in classify.bounds(s,3 if s==7 else 4,False):
            if L not in checked:antipode.check_walk(L);checked.add(L)
    items=sorted({(k,G,m) for k,G,m,A in double.pkg('a7_10')})
    for L,g in classify.bounds(7,2,False):
        assert any(int(double.lookup(k,G,m,L).max())<g for k,G,m in items)
    # The earlier exact census retained every class above 7.20. Use its shorter
    # witnesses for the strict >7.22 gate, and add the <=300 gate separately.
    known={}
    for line in open(OUT/'search/ceiling-exact.jsonl'):
        r=json.loads(line);v=r['input'];key=(v['s'],v['L'],tuple(v['shifts']))
        assert key not in known;known[key]=min(r['witnesses'],key=lambda a:a['d'])
    assert len(known)==2207
    extra=[];count=0
    for s in (7,10):
        for L,g in classify.bounds(s,3 if s==7 else 4,False):
            rows=bound_classes.enumerate_tuples(s,L,g)
            for u in rows:
                v=bound_classes.instance(s,L,u)
                task=([s,L,*u],quartet(v),g);key=s,L,tuple(v['shifts'])
                if key in known:
                    w=known[key];check_cert(task,[task[0],w['sector'],w['support']]);count+=1
                else:extra.append(task)
    print('quartet witnesses reused',count,flush=True)
    proofset('quartet.jsonl',extra,save)
if __name__=='__main__':
    t=time.monotonic();classification()
    quartets('save' in sys.argv);triple('save' in sys.argv)
    print('seconds',time.monotonic()-t)
