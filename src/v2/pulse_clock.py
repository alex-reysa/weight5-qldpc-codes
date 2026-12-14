"""Clock synthesis for the 21 check fibres of the 252-site memory."""
from mask_select import *
from pulse_memory import memory_clock
from hybrid_clock import pulses,duration
from itertools import permutations
from math import ceil

def options(key):
    d,C,S,L,m,sets,M=case(N,key)
    P,modes,inv,table,slots=layout(N,key)
    opts={}
    for p in sorted((DIR/N/'flex'/key).glob('*.json')):
        r=read(p);o=r['choice']
        if r['d']!=d['d']or not all(len(t)in (0,2)for t in o):continue
        for g in lifts(key):
            new=[[] for i in range(21)]
            for i,t in enumerate(o):
                for j in t:
                    k,b=g[i*10+j];new[k].append(b)
            a=tuple(tuple(sorted(v))for v in new)
            opts[a]=p.name
    return sorted(opts,key=lambda v:(v.count(()),v))

def groups(key):
    d,C,S,L,m,sets,M=case(N,key)
    return [(np.flatnonzero(row)//L).tolist()for row in S[::L]]
def design(a,b,T=11,span=14,limit=6,restricted=False,seed=4523):
    choices={k:[list(x)for x in v]for k,v in zip('XZ',[a,b])}
    f=a.count(())+b.count(())
    if 7*42+9*f>42*T:return
    model=cp_model.CpModel();iv=model.new_int_var
    cost=[[]for _ in range(T)]
    starts={};gates={};data=defaultdict(list)
    comb=list(combinations(range(5),2))
    for k in 'ZX':
        for i,row in enumerate(groups(k)):
            h=choices[k][i];flag=not h
            time=duration(flag);q=pulses(flag)
            t=iv(0,span-time,'t');starts[k,i]=t
            values=range(span-time+1)
            flags=[model.new_bool_var('')for _ in values]
            model.add_exactly_one(flags);model.add(t==sum(l*u for l,u in enumerate(flags)))
            for delta,u in enumerate(flags):
                for j in range(time):cost[(j+delta)%T].append(u)
                if flag:
                    for j in range(1,8):cost[(j+delta)%T].append(u)
            pos=[iv(1,time-2,'p')for _ in row]
            if flag:
                domain=cp_model.Domain.from_values(q)
                for v in pos:model.add_linear_expression_in_domain(v,domain)
                model.add_all_different(pos)
            else:
                legal=[]
                for order in permutations(range(5)):
                    if restricted and order[0]>=2 and k=='Z':continue
                    if restricted and order[0]>=3 and k=='X':continue
                    js=sorted(comb.index(tuple(sorted(w)))for w in [order[:2],order[-2:]])
                    if js==h:legal.append([order.index(j)+1 for j in range(5)])
                model.add_allowed_assignments(pos,legal)
            gates[k,i]=pos
            for j,v in zip(row,pos):
                y=iv(1,span-2,'g')
                model.add(y==t+v)
                data[k,j].append(y)
    model.add_min_equality(0,list(starts.values()))
    for items in cost:model.add(sum(items)<=42)
    for j in range(42):
        q,z=data['X',j],data['Z',j]
        assert len(q)+len(z)==5
        model.add_all_different(q+z)
        for u in q:
            for v in z:model.add(u>v);model.add(u<v+T)
    S=cp_model.CpSolver();S.parameters.max_time_in_seconds=limit
    S.parameters.num_search_workers=1;S.parameters.random_seed=seed
    status=S.solve(model)
    if status not in (cp_model.FEASIBLE,cp_model.OPTIMAL):return
    clock={k:[]for k in 'ZX'}
    for (k,i),t in starts.items():
        order=sorted(range(5),key=lambda j:S.value(gates[k,i][j]))
        assert i==len(clock[k])
        clock[k].append(dict(t=S.value(t),flag=not choices[k][i],A=order))
    result=dict(name=N,period=T,capacity=42,choice=choices,clock=clock)
    d,C,H,L,m,sets,Ms=case(N,'X')
    c,I=memory_clock(H,C,result,'X',16,.001,'standard')
    print('CLOCK',T,span,c.num_qubits,c.num_ticks,flush=True)
    return result

def go(T,span,limit,tag,n=5,restrict=False):
    a,b=options('X'),options('Z')
    print('full orders',[(len(p),p[0].count(())) for p in (a,b)],flush=True)
    for j in range(min(n,len(b))):
        d=design(a[0],b[j],T,span,limit,restrict)
        if d:
            put(DIR/N/(tag+'.json'),d);return d
        print('not found',T,span,j,flush=True)
if __name__=='__main__':
    args=sys.argv[1:]
    go(*map(int,args[:3]),args[3],int(args[4])if len(args)>4 else 5,'restrict'in args)
