"""Jointly solve the per-fibre hook choice and the simultaneous CX order.
The inequalities are necessary for the extension to attain distance 16.
The relative order condition is the usual CSS check-overlap condition.
"""
from pulse_clock import *
from itertools import product
from collections import Counter
import time
from pathlib import Path
DEST=DIR/N/'joint'

@lru_cache(2)
def cuts(k):
    return accumulate(k)
def synth(span,limit,order,seed=4523,extra=(),basic=False):
    model=cp_model.CpModel();iv=model.new_int_var
    rows={};starts={};where=defaultdict(list);pairs=list(combinations(range(5),2));used={}
    for k in 'XZ':
        terms=cuts(k)
        for i,id0 in enumerate(groups(k)):
            start=starts[k,i]=iv(0,span-7,'t')
            gate=[iv(1,span-2,'g')for _ in range(5)]
            masks=[model.new_bool_var('p')for _ in pairs]
            legal=[]
            local=[(a,b)for a,b in terms.items()if all(t==i for t,z in a)]
            for g in permutations(range(5)):
                h=sorted(pairs.index(tuple(sorted(v))) for v in (g[:2],g[3:]))
                if any(sum(j in h for t,j in a)>cap for a,cap in local):continue
                for t in range(span-6):
                    legal.append([t]+[t+g.index(j)+1 for j in range(5)]+[int(j in h)for j in range(10)])
            model.add_allowed_assignments([start]+gate+masks,legal)
            used[k,i]=masks
            rows[k,i]=dict(zip(id0,gate))
            for j,p in rows[k,i].items():where[j].append(p)
        if not basic:
            for a,b in terms.items():model.add(sum(used[k,i][j]for i,j in a)<=b)
    for k,a,b in extra:model.add(sum(used[k,i][j]for i,j in a)<=b)
    for q in where.values():model.add_all_different(q)
    model.add_min_equality(0,list(starts.values()))
    for i,j in product(range(21),repeat=2):
        x=rows['X',i];z=rows['Z',j];overlap=set(x)&set(z)
        if not overlap:continue
        u=model.new_bool_var('');assert len(overlap)==2
        if order:model.add(u==1)
        for d in overlap:
            model.add(z[d]<x[d]).only_enforce_if(u)
            model.add(z[d]>x[d]).only_enforce_if(u.Not())
            model.add(z[d]>x[d]-7)
            model.add(z[d]<x[d]+7)
    S=cp_model.CpSolver()
    S.parameters.max_time_in_seconds=limit;S.parameters.num_search_workers=1;S.parameters.random_seed=seed
    ans=S.solve(model);print('clock',span,order,basic,S.status_name(ans),S.num_branches,round(S.wall_time,3),flush=True)
    if ans not in (cp_model.OPTIMAL,cp_model.FEASIBLE):return S.status_name(ans)
    clock={k:[]for k in 'ZX'};opt={k:[]for k in 'ZX'}
    for (k,i),row in rows.items():
        p=sorted(range(5),key=lambda j:S.value(list(row.values())[j]))
        clock[k].append(dict(t=S.value(starts[k,i]),flag=False,A=p))
        opt[k].append([j for j in range(10)if S.value(used[k,i][j])])
    return dict(name=N,period=7,capacity=42,choice=opt,clock=clock,simultaneous=not order)

def attempt(q):
    span,order,secs,trials=q
    tag=str(span)+'_'+str(order)
    words=[];dist=[]
    for j in range(trials):
        d=synth(span,secs,order,extra=words)
        if not isinstance(d,dict):break
        status=[]
        for k in 'XZ':
            r=value((N,k,d['choice'][k]))
            status.append(r['d'])
            if r['d']<16:
                pairs,modes,inv,table,slots=layout(N,k)
                ids=[inv[tuple(p)]for p in r['hooks']]
                bound=len(r['support'])+2*len(r['hooks'])-16
                for g in lifts(k):
                    a=tuple(sorted(g[i*10+h]for i,h in ids))
                    words.append((k,a,bound))
        print(tag,j,status,len(words),flush=True)
        dist.append(status)
        if min(status)==16:
            put(DEST/(tag+'.json'),d)
            break
    put(DEST/(tag+'_report.json'),dict(solutions=dist,terminal=d if isinstance(d,str)else'candidate'))
if __name__=='__main__':
    DEST.mkdir(exist_ok=True)
    for k in 'XZ':cuts(k)
    with ThreadPoolExecutor(3)as pool:list(pool.map(attempt,[(span,flag,int(sys.argv[1]),int(sys.argv[2]))for span in (7,8,9) for flag in (0,1)]))
