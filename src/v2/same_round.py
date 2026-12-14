"""Try a depth-five simultaneous schedule subject to consistent relative order."""
from itertools import product
from pulse_clock import *
def pack(a,b,span=7,limit=4):
    assert len(a)==len(b)==21
    assert ()not in a+b
    choices={'X':a,'Z':b}
    M=cp_model.CpModel();T=M.new_int_var
    starts={};data=defaultdict(list);rows={};pairs=list(combinations(range(5),2));pre={}
    for k in 'XZ':
        for i,id0 in enumerate(groups(k)):
            starts[k,i]=T(0,span-7,'')
            g=[T(1,span-2,'')for _ in range(5)]
            h=choices[k][i]
            legal=[]
            for order in permutations(range(5)):
                if tuple(sorted(pairs.index(tuple(sorted(v)))for v in [order[:2],order[3:]]))==h:
                    legal.append([order.index(j)+1 for j in range(5)])
            assert len(legal)==8
            M.add_allowed_assignments(g+[starts[k,i]],[[v+t for v in r]+[t]for r in legal for t in range(span-6)])
            rows[k,i]=dict(zip(id0,g))
            for j,p in rows[k,i].items():data[j].append(p)
    for items in data.values():M.add_all_different(items)
    for i,j in product(range(21),repeat=2):
        x=rows['X',i];z=rows['Z',j]
        overlap=set(x)&set(z)
        if not overlap:continue
        v=M.new_bool_var('');assert len(overlap)==2
        for d in overlap:
            M.add(x[d]<z[d]).only_enforce_if(v)
            M.add(x[d]>z[d]).only_enforce_if(v.Not())
    M.add_min_equality(0,list(starts.values()))
    solver=cp_model.CpSolver();solver.parameters.num_search_workers=1;solver.parameters.max_time_in_seconds=limit
    ans=solver.solve(M);print('same round',solver.status_name(ans),flush=True)
    if ans not in (cp_model.OPTIMAL,cp_model.FEASIBLE):return
    clock={k:[]for k in 'XZ'}
    for (k,i),r in rows.items():
        order=sorted(range(5),key=lambda j:solver.value(list(r.values())[j]))
        clock[k].append(dict(t=solver.value(starts[k,i]),flag=False,A=order))
    return dict(name=N,period=7,capacity=42,choice=choices,clock=clock,simultaneous=True)
if __name__=='__main__':
    x=[u for u in options('X')if ()not in u];z=[u for u in options('Z')if ()not in u]
    def trial(w):
        i,j,t=w
        r=pack(x[i],z[j],t,15)
        if r:put(DIR/N/f'same_{t}_{i}_{j}.json',r)
        return r
    with ThreadPoolExecutor(3)as po:
        for span in range(7,10):
            rr=list(po.map(trial,[(i,j,span)for i in range(len(x))for j in range(len(z))]))
            print(span,sum(v is not None for v in rr),flush=True)
            if any(rr):break
