"""Recover CPMs and check each lifted rank, commutator and Tanner condition."""
import json,sys,collections,itertools
from codes import *
import fast
from mask_run import materialize,cycles
M=OUT/'search'/'masks'
def audit(tag):
    d=M/tag;raw=ROOT/'results/xiper_downloads'/tag/'out'
    tasks=read(d/'tasks.json');T=read(M/'templates.json')
    stats=collections.defaultdict(collections.Counter);seen=set();need=collections.Counter()
    for line in open(raw/'budget.txt'):
        i,h,total,g,pass4,kept=map(int,line.split());a=tasks[i];b=stats[a['tag']]
        assert (i,h) not in seen and total==(a['budget']+3-h)//4 and 0<=kept<=pass4<=g<=total
        seen.add((i,h));need[i,h]+=kept
        b.update(draws=total,connected=g,pass4=pass4,saved=kept)
    assert len(seen)==len(tasks)*4
    cache={};dest=OUT/'search'/tag;dest.mkdir(exist_ok=True)
    with open(dest/'hits.jsonl','w') as out:
        for line in open(raw/'hits.txt'):
            i,h,idx,score,*v=map(int,line.split());a=tasks[i];b=stats[a['tag']];need[i,h]-=1
            assert h==idx%4 and 0<=idx<a['budget'] and need[i,h]>=0
            if i not in cache:
                w=materialize(a,T[a['template']]);cache[i]=(w,cycles(w))
            w,forms=cache[i];p=w['L'];q=a['size']
            assert p**len(v)==q and (a['offset']+idx*a['stride'])%q==sum(x*p**t for t,x in enumerate(v))
            def val(f):return sum(a*b for a,b in zip(f,v))%p
            assert all(val(f) for f in w['bad']) and score==sum(t for f,t in forms.items() if not val(f))
            xh=w['mx'];E={(r,c):val(f) for r,c,*f in w['edges']}
            assert all((E[x,c]-E[y+xh,c]-E[x,k]+E[y+xh,k])%p==0 for x,y,c,k in w['pairs'])
            spec=dict(family='masked',L=p,cols=w['cols'],mx=xh,mz=w['mz'],ex=[[r,c,t] for (r,c),t in E.items() if r<xh],ez=[[r-xh,c,t] for (r,c),t in E.items() if r>=xh])
            x,z,_=construct(spec);n=x.shape[1]
            k=n-fast.rank(x)-fast.rank(z)
            if not k:b['k0']+=1;continue
            if k<4 and a['tag']!='random':b['small']+=1;continue
            # Sparse matrices to verify actual lifted incidences without dense cubics
            X,Z=map(csr_matrix,(x,z))
            assert np.all(x.sum(1)==5) and np.all(z.sum(1)==5) and max(x.sum(0)+z.sum(0))<=5
            assert not np.any((X@Z.T).data%2)
            for H in [X,Z]:
                count=H@H.T;count.setdiag(0);assert count.max()<=1
            assert connected_components((X.T@X+Z.T@Z),directed=False,return_labels=False)==1
            obj=dict(label='B_'+a['tag'],spec=spec,n=n,k=k,origin=[i,h,idx],voltage=v,score=score)
            b['positive_candidate']+=1
            print(json.dumps(obj),file=out)
    assert not any(need.values())
    print(dict(stats));put(dest/'stats.json',stats)
if __name__=='__main__':audit(sys.argv[1])
