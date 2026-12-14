"""Audit all survivor coordinates and materialize the lifted matrices."""
from double_compile import *
from codes import *
from cubic_upper import support
from concurrent.futures import ThreadPoolExecutor,as_completed
from collections import Counter,defaultdict
from pathlib import Path
import time,sys
TAG={7:'a6_5',9:'a8_4',10:'a9_28'}
SEARCH=ROOT/'results/v2/search'
@lru_cache(None)
def model(key):
    a=base(read(SEARCH/'projections.json')[key])
    return edge_ids(a),a.shape[0],layout(key)
def instance(key,L,h):
    (E,V),s,(A,R,U,auto,last,G,masks)=model(key)
    voltage=np.zeros(len(E),int);voltage[V]=R@h%L
    edges=[[i,j,int(v)] for (i,j),v in zip(E,voltage)]
    return dict(family='cycle',a=s,b=s,L=L,edges=edges)
def view(tag,materialize=True):
    p=ROOT/'results/xiper_downloads'/tag/'out';d=SEARCH/tag
    if tag=='four_lower':p=d
    params=read(d/'params.json');cap=params['cap']
    stats=defaultdict(Counter);needed={};seen=set()
    for l in open(p/'budget.txt'):
        n,L,g,t,c,pa,ca,s,*h=map(int,l.split())
        assert len(h)==L-g+1 and (n,L,g,t) not in seen;seen.add((n,L,g,t))
        stats[n,L,g].update(final_level=c,fours=pa,canonical=ca,six_checks=s,sixes=sum(h),retained=sum(min(i,cap) for i in h))
        for j,num in enumerate(h):needed[n,L,g,t,g+j]=min(num,cap)
    assert len(seen)==4*len(params['pairs'])
    groups=defaultdict(list)
    for l in open(p/'hits.txt'):
        n,L,g,t,bound,*h=map(int,l.split());needed[n,L,g,t,bound]-=1
        assert len(h)==n and min(h)>=0 and max(h)<L and (h[0]*L+h[1])%4==t%4
        groups[n,L,g].append([bound]+h)
    assert not any(needed.values())
    rows=[]
    for (n,L,g),items in groups.items():
        key=TAG[n];(E,V),s,(A,R,U,auto,last,G,masks)=model(key)
        v=np.array(items);w=v[:,1:];assert len(np.unique(w,axis=0))==len(w)
        for a in auto:
            z=w@a.T%L
            ix=np.argmax(z!=w,axis=1);j=np.arange(len(w))
            assert np.all(w[j,ix]<=z[j,ix])
        bound=np.full(len(w),L)
        for q,mask in zip(U,masks):
            bad=tuple(v for v in product(range(2),repeat=3) if mask>>int(np.dot(v,[4,2,1]))&1)
            a=lookup(4,tuple(map(tuple,G.tolist())),bad,L)
            bound=np.minimum(bound,a[tuple(q@w.T%L)])
        assert (bound>=v[:,0]).all() and (v[:,0]>=g).all()
        if not materialize:continue
        for b,*h in items:
            rows.append(dict(n=L*2*s,k=6 if s==9 else 4,spec=instance(key,L,h),label='parallel_'+key,origin=[n,L,g,*h],goal=g,bound=b))
    return stats,sorted(rows,key=lambda r:(-r['bound']**2*r['k']/r['n'],r['origin']))
def lower_audit():
    stats,_=view('four_lower',False)
    expected=read(SEARCH/'four_lower/params.json')['pairs']
    assert set(stats)=={(7,L,g)for k,L,g,_,_ in expected if k=='a6_5'}
    counts=sum(stats.values(),Counter())
    assert (counts['final_level'],counts['sixes'],counts['retained'])==(12050665137,2041989,191947)
    print('PASS four-logical projection, all capped survivor coordinates',counts['retained'],flush=True)

def screen(it):
    j,v=it;x,z,_=construct(v['spec']);ws=[]
    for key,c,s in sectors(x,z):
        a=solve(x,z,key)
        assert a['k']==v['k'] and a['n']==v['n']
        ws.append(dict(sector=key,d=a['exact_distance'],support=sorted(a['witness'])))
        if a['exact_distance']<v['goal']:break
    ds=[a['d'] for a in ws];assert min(ds)<=v['bound']
    return dict(index=j,input=v,n=v['n'],k=v['k'],ds=ds,witnesses=ws,Qcap=v['k']*min(ds)**2/v['n'])
def run(tag,workers):
    stats,rows=view(tag)
    put(SEARCH/tag/'summary.json',[[*k,v] for k,v in sorted(stats.items())])
    print(tag,len(rows),sum(v['sixes'] for v in stats.values()),flush=True)
    with open(SEARCH/tag/'hits.jsonl','w') as fp:
        for row in rows:print(json.dumps(row),file=fp)
    prior={}
    if tag=='parallelB':
        with open(SEARCH/'parallelA-exact.jsonl') as fp:
            for r in map(json.loads,fp):
                if r['input']['origin'][:3]==[10,22,22]:prior[tuple(r['input']['origin'])]=r
    now=time.monotonic();dest=SEARCH/(tag+'-exact.jsonl')
    done={r['index'] for r in map(json.loads,open(dest))} if dest.exists() else set()
    with ThreadPoolExecutor(workers) as po,open(dest,'a') as out:
        work=[]
        for i,v in enumerate(rows):
            if i in done:continue
            r=prior.get(tuple(v['origin']))
            if r:
                assert r['input']==v;print(json.dumps(dict(r,index=i)),file=out)
            else:work.append((i,v))
        print('remaining',len(work),flush=True)
        for j,f in enumerate(as_completed(po.submit(screen,t) for t in work)):
            r=f.result();print(json.dumps(r),file=out,flush=True)
            if min(r['ds'])>=r['input']['goal']:print('hit',r['n'],r['k'],r['ds'],r['index'],flush=True)
            if j%500==499:print(j+1,round(time.monotonic()-now,2),flush=True)
    print('done',time.monotonic()-now)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]))
