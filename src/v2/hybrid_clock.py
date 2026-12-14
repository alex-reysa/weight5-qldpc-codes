"""Find a periodic, collision-free clock. The verifier uses no CP solver.
A row is a lifted check fibre. Every gate pairs two entire fibres bijectively.
Check rows can have different offsets. All locations within a fibre share
a clock. A finite interval-colouring assigns a new bank at each reset.
"""
from hybrid import *
from ortools.sat.python import cp_model
import math

def pulses(flag):
    return [1,3,4,5,7] if flag else [1,2,3,4,5]
def duration(flag):return 9 if flag else 7
def incidences(name,k):
    d,C,S,L,m,sets,M=case(name,k)
    block=S[:,0:m]if k=='X'else S[:,m:]
    b=m//L
    A=block.reshape(b,L,b,L).sum((1,3))
    assert set(np.unique(A))=={0,L}and np.all(A.sum(1)==3*L)
    return [row.nonzero()[0].tolist()for row in A]
def cp(name,choices,period,limit=8,depth=0,verbose=False):
    klist='ZX';sides={k:incidences(name,k)for k in klist};T=period
    b=len(sides['Z'])
    flags=sum(v.count(-2)for v in choices.values())
    capacity=2*b+depth
    if T*capacity<14*b+9*flags:return
    model=cp_model.CpModel()
    iv=model.new_int_var;low=-9;hi=12;anchor=0
    tmin=iv(low,0,'min');tmax=iv(6,hi+8,'max')
    starts={};pairs={};cost=[[]for _ in range(T)]
    for k in klist:
        for u,N in enumerate(sides[k]):
            omit=choices[k][u];f=omit==-2
            a=iv(low,hi,f't{k}{u}');starts[k,u]=a
            if k=='Z'and u==0:model.add(a==anchor)
            model.add(a>=tmin)
            model.add(tmax>=a+duration(f)-1)
            domain=range(low,hi+1)
            A=[model.new_bool_var('')for _ in domain]
            model.add_exactly_one(A);model.add(a==sum(t*z for t,z in zip(domain,A)))
            for t,z in zip(domain,A):
                for delta in range(duration(f)):cost[(t+delta)%T].append(z)
                if f:
                    for delta in range(1,8):cost[(t+delta)%T].append(z)
            offered=pulses(f)[:3]if k=='X'else pulses(f)[2:]
            deltas=[model.new_int_var_from_domain(cp_model.Domain.from_values(offered),'')for _ in N]
            model.add_all_different(deltas)
            for j,beta in zip(N,deltas):
                if j==omit:model.add(beta==3)
                e=iv(low+1,hi+7,'');model.add(e==a+beta)
                pairs[k,u,j]=e
    for slots in cost:model.add(sum(slots)<=capacity)
    for k in klist:
        opp='X' if k=='Z'else 'Z'
        for u,N in enumerate(sides[k]):
            # The two events on the cycle data share each such site.
            # Every opposite cubic edge must follow both Z cycle events
            # and precede both X cycle events of the same round.
            a=starts[k,u];f=choices[k][u]==-2
            p=pulses(f)[:2]if k=='Z'else pulses(f)[-2:]
            s=[pairs[opp,j,u]for j in N]
            model.add_all_different(s)
            for e in s:
                if k=='Z':
                    model.add(e>a+p[1]);model.add(e<a+p[0]+T)
                else:
                    model.add(e<a+p[0]);model.add(e>a+p[1]-T)
    model.minimize(tmax-tmin)
    solver=cp_model.CpSolver();solver.parameters.num_search_workers=1
    solver.parameters.max_time_in_seconds=limit;solver.parameters.random_seed=431
    r=solver.solve(model)
    if verbose:print(T,depth,solver.status_name(r),solver.num_branches,flush=True)
    if r not in (cp_model.OPTIMAL,cp_model.FEASIBLE):return
    val=solver.value
    offset=min(val(v)for v in starts.values())
    table={}
    for k in klist:
        table[k]=[]
        for i,N in enumerate(sides[k]):
            row=sorted(N,key=lambda j:val(pairs[k,i,j]))
            table[k].append(dict(t=val(starts[k,i])-offset,A=row,flag=choices[k][i]==-2))
    return dict(name=name,period=T,capacity=capacity,choice=choices,clock=table)
def trial(name,choices,worst=16,limit=8,depth=0):
    total=sum(len(a)for a in choices.values())
    extra=sum(a.count(-2)for a in choices.values())
    start=max(7,math.ceil((7*total+9*extra)/(total+depth)))
    for T in range(start,worst+1):
        u=cp(name,choices,T,limit,depth,True)
        if u:return u
if __name__=='__main__':
    name=PEAK
    options={k:[int(j)if j!='f'else -2 for j in v]for k,v in zip('XZ',('20716f358','2056834f1'))}
    print(trial(name,options,limit=3))
