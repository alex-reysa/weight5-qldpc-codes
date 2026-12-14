"""Validate inverse gauges and the C census on all saved classes.
Identify the remaining cases capable of improving at the stated gate."""
from bound_classes import *
from codes import *
from collections import Counter,defaultdict
from ceiling import test
from concurrent.futures import ThreadPoolExecutor,as_completed
import time
D=OUT/'search'
def recover():
    tag='anti1'
    raw=ROOT/'results/xiper_downloads'/tag/'out';cfg=read(D/tag/'params.json')
    stats=defaultdict(Counter);counts={};bags=defaultdict(list)
    for line in open(raw/'budget.txt'):
        s,L,g,j,h,n,c,b=map(int,line.split())
        assert 0<=j<16 and 0<=h<4 and 0<=b<=c and (s,L,g,4*j+h) not in counts
        counts[s,L,g,j*4+h]=min(b,cfg['limit'])
        stats[s,L,g].update(last=c,survived=b,saved=min(b,cfg['limit']))
    assert len(counts)==len(cfg['items'])*64
    for line in open(raw/'hits.txt'):
        s,L,g,j,root,*v=map(int,line.split())
        counts[s,L,g,j]-=1
        bags[s,L,g].append([root]+v)
    assert not any(counts.values())
    # Static improvement gates from archive, V1 and known short n.
    goals={7:[13,13,13,14,14,15,15,15,16,17,17,17,18,18,21,21,21,21,21],10:[13,14,15,16,17,17,19,19,20,20]}
    seen=set();vout=[];report=[]
    for s,L,g in sorted(stats):
        goal=goals[s][L-12]
        items=bags.pop((s,L,g),[]);v=stats[s,L,g]
        assert len(items)==v['saved'];new=[]
        if items:
            v0=np.array(items,np.int32);free,G=forms(s)
            assert np.all(v0[:,1:][:,[i for i in range(2*s) if i not in free]]==0)
            score,_=rank_table(L,g)
            freev=v0[:,1:][:,free]
            assert freev.min()>=0 and freev.max()<L
            for k in range(0,len(items),8000):
                xx=freev[k:k+8000];idx=(xx@G.reshape(-1,s+1).T%L).reshape(len(xx),-1,3)
                a=score[tuple(idx.transpose(2,0,1))]
                ix0=int(np.flatnonzero(mats(s)[2]==3)[0]);i=idx[:,ix0]@np.array([L**2,L,1])
                assert np.array_equal(i,v0[k:k+len(xx),0])
                assert np.array_equal(a.min(1),a[:,ix0]) and np.all(a[:,ix0]//(L**3)>=g)
                if s==10 and L>17:continue # already in ceiling
                for u,bound in zip(xx,a[:,ix0]//(L**3)):
                    if bound<goal:continue
                    key=s,L,*u
                    if key in seen:continue
                    seen.add(key);new.append(dict(**instance(s,L,u.tolist()),goal=goal,bound=int(bound),label=tag))
        v.update(exact=len(new));vout.extend(new);report.append([s,L,g,v])
        print(s,L,g,dict(v),flush=True)
    extra=enumerate_tuples(7,14,13)
    print('extra 7/14/13',len(extra),flush=True)
    for row in extra:vout.append(dict(**instance(7,14,row),goal=13,label='aux'))
    put(D/tag/'summary.json',report)
    vout.sort(key=lambda x:(-x['goal']**2*(4 if x['s']==10 else 3)/(x['s']*x['L']),x['L'],x['shifts']))
    with open(D/tag/'hits.jsonl','w') as f:
        for r in vout:print(json.dumps(r),file=f)
    print('new',len(vout),flush=True)
def run(tag='anti1',workers=6):
    now=time.monotonic();dest=D/(tag+'-exact.jsonl')
    records=list(map(json.loads,open(D/tag/'hits.jsonl')))
    seen={v['index'] for v in map(json.loads,open(dest))} if dest.exists() else set()
    print('remaining',len(records)-len(seen),flush=True)
    with ThreadPoolExecutor(workers) as pool,open(dest,'a') as f:
        for j,v in enumerate(as_completed(pool.submit(test,(i,r)) for i,r in enumerate(records) if i not in seen)):
            r=v.result()
            print(json.dumps(r),file=f,flush=True)
            if len(r['ds'])==2 and min(r['ds'])>=r['input']['goal']:print(j,r['n'],r['k'],r['ds'],r['index'],flush=True)
            if j%1000==999:print(j+1,round(time.monotonic()-now,2),flush=True)
    print('done',len(records),time.monotonic()-now,flush=True)
if __name__=='__main__':
    if 'resume' not in sys.argv:recover()
    run()
