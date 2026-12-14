"""Manhattan routing of flagged checks through vacant sites, with exact Pauli marginals.

One static 5-by-6 patch of sites per tile cell. There are two data sites and two
five-qubit banks for stabilizer and flag ancillas. Keep the last row and each
odd column open for motion. A moving token only ever swaps with unused space.
"""
import numpy as np,stim,json,time,sys
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from scipy.optimize import linear_sum_assignment
from artifacts import OUT,NAMES
from bench import instance,memory,sample,interval
from circuits import bulk
from circuits import certify_dem
from multiprocessing import get_context
from flagsearch import find
from heapq import heappush,heappop

def layout(doc,x,z,s):
    L=doc['spec']['lx']
    assert L==doc['spec']['ly']
    home=[None]*s['total']
    for i,(o,a,b) in enumerate(doc['coordinates']):
        home[i]=(5*a+1+o,6*b+2)
    assert len(set(home[:s['n']]))==s['n']
    cells=[(5*i,6*j) for i in range(L) for j in range(L)]
    for a,H,bank in [('X',x,[(1,0),(0,0),(2,0),(0,2),(3,0)]),
                     ('Z',z,[(2,4),(3,4),(1,4),(3,2),(0,4)])]:
        med=np.array([np.median([home[v] for v in r.nonzero()[0]],axis=0) for r in H])
        sites=np.array(cells)+bank[0]
        cost=(np.abs(med[:,None,:]-sites[None,:,:])**2).sum(2)
        for i,j in zip(*linear_sum_assignment(cost)):
            u,v=cells[j]
            for q,(r,c) in zip([s['anc'][a][i]]+s['flags'][a][i],bank):
                home[q]=(u+r,v+c)
    assert None not in home and len(set(home))==len(home)
    return dict(shape=[5*L,6*L],home=home,anc=s['anc']['X']+s['anc']['Z'])

class Router:
    def __init__(self,layout):
        self.home=list(map(tuple,layout['home']));self.shape=layout['shape']
        self.fixed=set(self.home);self.anc=set(layout['anc'])
    @lru_cache(None)
    def path(self,a,b):
        start=self.home[a];goal=self.home[b]
        def dist(r,c):return abs(goal[0]-r)+abs(goal[1]-c)
        heap=[(dist(*start),0,start)];prev={start:None};best={start:0}
        while heap:
            _,d,cur=heappop(heap);r,c=cur
            if dist(r,c)==1:
                out=[]
                while cur is not None:out.append(cur);cur=prev[cur]
                return out[::-1]
            if d!=best[cur]:continue
            for v,w in [(r-1,c),(r,c-1),(r,c+1),(r+1,c)]:
                t=v,w
                if not (0<=v<self.shape[0] and 0<=w<self.shape[1]):continue
                if t in self.fixed or best.get(t,10**9)<=d+1:continue
                best[t]=d+1;prev[t]=(r,c);heappush(heap,(dist(v,w)+d+1,d+1,t))
        raise ValueError((a,b,start,goal))
    @lru_cache(None)
    def layer(self,qs):
        assert len(set(qs))==len(qs)
        jobs=[]
        for u,v in zip(qs[::2],qs[1::2]):
            a,b=(u,v) if u in self.anc else (v,u)
            assert a in self.anc and b not in self.anc
            path=self.path(a,b)
            jobs.append((len(path),a,b,u==a,path))
        busy=defaultdict(set);dur=0;routes=[]
        for length,a,b,forward,path in sorted(jobs,reverse=True):
            steps=list(zip(path,path[1:]))
            gates=steps+[(path[-1],self.home[b])]+steps[::-1]
            start=0
            while any(x in busy[start+t] or y in busy[start+t] for t,(x,y) in enumerate(gates)):start+=1
            for j,(x,y) in enumerate(gates):
                assert abs(x[0]-y[0])+abs(x[1]-y[1])==1
                busy[start+j].update([x,y])
            dur=max(dur,start+len(gates))
            routes.append([start,a,b,forward,path])
        return dict(ticks=dur,routes=routes)

def validate_layer(layout,lay,qs):
    home=list(map(tuple,layout['home']));fixed=set(home);anc=set(layout['anc'])
    ht,wd=layout['shape']
    assert len(fixed)==len(home) and all(0<=i<ht and 0<=j<wd for i,j in fixed)
    used=defaultdict(set);seen=[]
    for t,a,b,forward,seq in lay['routes']:
        seen.append((a,b) if forward else (b,a))
        assert a in anc and b not in anc and t>=0
        path=list(map(tuple,seq))
        assert path[0]==home[a] and not fixed.intersection(path[1:])
        assert all(0<=i<ht and 0<=j<wd for i,j in path)
        steps=list(zip(path,path[1:]))
        for j,(u,v) in enumerate(steps+[(path[-1],home[b])]+steps[::-1]):
            assert abs(u[0]-v[0])+abs(u[1]-v[1])==1
            assert u not in used[t+j] and v not in used[t+j]
            used[t+j].update([u,v])
    assert sorted(seen)==sorted(zip(qs[::2],qs[1::2])) and max(used)+1==lay['ticks']
    assert len(set(qs))==len(qs)

def apply(c,layout,p,save=False):
    """Eliminate empty SWAP legs algebraically. Preserve every active gate and idle.
    A marginal DEP2(1.5p) on one active leg is DEP1(1.2p). Independent DEP1
    channels compose by multiplying 1-4p/3. Each matching has one CX per used
    qubit, so idle and movement noise split exactly into pre/post CX factors.
    """
    router=Router(layout);out=stim.Circuit();layers={};order=[];skip=False;extra=swaps=0
    allq=set(range(len(layout['home'])))
    def emit(groups):
        for (idle,moves),indices in sorted(groups.items()):
            assert idle>=0 and moves>=0
            prob=.75*(1-(1-4*(p/10)/3)**idle*(1-4*1.2*p/3)**moves)
            if prob:bulk(out,'DEPOLARIZE1',indices,prob)
    for op in c:
        if op.name=='CX':
            assert not skip
            qs=tuple(v.value for v in op.targets_copy())
            if qs not in layers:
                layer=router.layer(qs);validate_layer(layout,layer,qs)
                layers[qs]=(layer,len(layers))
            lay,key=layers[qs];order.append(key)
            ticks=lay['ticks'];extra+=ticks-1
            pre=defaultdict(list);post=defaultdict(list)
            pre[ticks,0].extend(sorted(allq-set(qs)))
            for off,a,b,_,path in lay['routes']:
                steps=len(path)-1;after=ticks-1-off-steps*2;swaps+=2*steps
                pre[off,steps].append(a);post[after,steps].append(a)
                pre[off+steps,0].append(b);post[after+steps,0].append(b)
            emit(pre);out.append(op);bulk(out,'DEPOLARIZE2',qs,p);emit(post);skip=True
        elif op.name=='TICK':
            out.append(op);skip=False
        elif skip:
            assert op.name in ('DEPOLARIZE1','DEPOLARIZE2')
        else:out.append(op)
    return out,dict(layout=layout,order=order,layers=[v[0] for v in layers.values()] if save else [],
                    swaps=swaps,physical_ticks=c.num_ticks+extra,physical_sites=int(np.prod(layout['shape'])))

def run(job):
    key,b,r,p,shots,seed=job
    t=time.monotonic();x,z,s=instance(key)
    doc=json.loads((OUT/(NAMES[key]+'.json')).read_text())
    land=layout(doc,x,z,s)
    original,info=memory(x,z,s,b,r,p,'si1000')
    emit=r==1 and p==.0008
    c,spec=apply(original,land,p,emit)
    path=OUT/'routing'/NAMES[key]
    if emit:
        if b=='Z':path.with_suffix('.json').write_text(json.dumps(spec,separators=(',',':')))
        c.to_file(str(path)+'_'+b+'.stim')
    H,S,sector=(x,z,'Z') if b=='X' else (z,x,'X')
    proof=certify_dem(c,info,H,S,doc['witnesses'][sector][0])
    print('built',key,b,r,spec['physical_ticks'],spec['swaps'],time.monotonic()-t,flush=True)
    bad,osd=sample(c,shots,seed)
    return dict(code=key,basis=b,rounds=r,p=p,shots=shots,seed=seed,proof=proof,failures=bad,osd=osd,
                p_block=bad/shots,wilson95=interval(bad,shots),seconds=time.monotonic()-t,
                **{k:spec[k] for k in ('physical_ticks','physical_sites','swaps')})

if __name__=='__main__':
    start=time.monotonic()
    (OUT/'routing').mkdir(exist_ok=True)
    for n in range(4,9):find(n)
    many=len(sys.argv)>1 and sys.argv[1]=='repeated'
    jobs=[]
    for f,d in [('clean12',13),('clean13',14),('clean14',16),('clean15',18),('clean20',19)]:
        for b in ('Z','X'):
            for p in ([.0008] if many else [.0008,.001,.0006]):
                jobs.append((f,b,d if many else 1,p,8 if many else 128,2137100+len(jobs)+100*many))
    name='routed_repeated' if many else 'routed'
    with get_context('fork').Pool(3 if many else 7) as pool,open(OUT/(name+'.jsonl'),'w') as out:
        for v in pool.imap_unordered(run,jobs):
            print(json.dumps(v),file=out,flush=True)
            print(v['code'],v['basis'],v['rounds'],v['p'],v['failures'],v['shots'],v['seconds'],flush=True)
    print('seconds',time.monotonic()-start)
