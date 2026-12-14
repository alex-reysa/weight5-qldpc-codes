"""Two- and three-period hook orders of the length-396 and 378 memories.
Within each physical fibre, split checks and sites by residues modulo p.
The local positions of cubic, and of cycle, pairs are kept separate.
"""
from orbit_pairs import *
from pulse_memory import memory_clock
from ortools.sat.python import cp_model
from itertools import permutations
from collections import defaultdict
from functools import lru_cache

@lru_cache(None)
def reindex(n,p):
    d,C,S,L,m,sets,Ms=case(n,'X')
    idx=np.arange(2*m).reshape(-1,L//p,p).transpose(0,2,1).ravel()
    x,z=[h[idx[:m]][:,idx] for h in (S,C)]
    assert not (x@z.T%2).any()
    return x,z,idx,L//p
def rows(n,p,key):
    x,z,idx,H=reindex(n,p)
    v=x if key=='X'else z
    return [(np.flatnonzero(r)//H).tolist()for r in v[::H]]
def options(n,p,f,k='X'):
    v=read(DIR/n/'refine/exact'/f)
    assert 21<=v['d']<=load_doc(n)['d'] and v['period']==p
    choices=sorted({w for h,w in images(n,v['key'],p,v['choice'])if k==h})
    assert choices
    return choices
@lru_cache(None)
def rotation(n,k,p):
    """Transport each pair from physical incidence order into residue order."""
    x,z,idx,H=reindex(n,p)
    S=x if k=='X'else z
    pairs,modes,terms,ins,slots=layout(n,k)
    inverse=np.argsort(idx)
    table=[]
    for j in range(len(S)//H):
        row=np.flatnonzero(S[j*H]).tolist()
        mapped=inverse[slots[idx[j*H]]].tolist()
        assert sorted(mapped)==row and len(set(i//H for i in row))==5
        change=[row.index(t) for t in mapped]
        for h in range(H):
            old=inverse[slots[idx[j*H+h]]].tolist()
            assert old==[t//H*H+(t+h)%H for t in mapped]
        table.append([pairs.index(tuple(sorted((change[a],change[b])))) for a,b in pairs])
    return table
def convert(n,k,p,opt):
    return [sorted(r[t] for t in w)for r,w in zip(rotation(n,k,p),opt,strict=True)]
@lru_cache(None)
def permitted(pair):
    comb=list(combinations(range(5),2));out=[]
    for order in permutations(range(5)):
        if tuple(sorted(comb.index(tuple(sorted(w)))for w in [order[:2],order[-2:]]))==pair:
            out.append([order.index(j)+1 for j in range(5)])
    assert len(out)==8
    return out
def synth(n,p,a,b,span=10,T=7,limit=10,seed=293):
    model=cp_model.CpModel();var=model.new_int_var
    starts={};gates={};data=defaultdict(list)
    choices={k:convert(n,k,p,u)for k,u in zip('XZ',(a,b))}
    for k in 'ZX':
        for j,row in enumerate(rows(n,p,k)):
            h=choices[k][j]
            t=var(0,span-7,'');starts[k,j]=t
            pos=[var(1,5,'')for _ in row]
            model.add_allowed_assignments(pos,permitted(tuple(h)))
            gates[k,j]=pos
            assert len(row)==len(set(row))==5
            for site,v in zip(row,pos):
                y=var(1,span-2,'')
                model.add(y==t+v);data[k,site].append(y)
    model.add_min_equality(0,list(starts.values()))
    for j in range(18*p):
        xs,zs=data['X',j],data['Z',j]
        assert len(xs)+len(zs)==5
        model.add_all_different(xs+zs)
        for x in xs:
            for z in zs:model.add(x>z);model.add(x<z+T)
    S=cp_model.CpSolver();S.parameters.max_time_in_seconds=limit
    S.parameters.num_search_workers=1;S.parameters.random_seed=seed
    code=S.solve(model)
    if code not in (cp_model.FEASIBLE,cp_model.OPTIMAL):return None
    plan={k:[]for k in 'ZX'}
    for (k,j),t in starts.items():
        o=sorted(range(5),key=lambda v:S.value(gates[k,j][v]))
        plan[k].append(dict(t=S.value(t),flag=False,A=o))
    res=dict(name=n,refine=p,period=T,capacity=18*p,choice=choices,clock=plan)
    x,z,idx,H=reindex(n,p)
    for basis in 'XZ':
        u,I=memory_clock(x,z,res,basis,2,.001,'standard')
        assert u.num_qubits==2*x.shape[1]
    return res
def goal(n,p,f):
    v=read(DIR/n/'refine/exact'/f)
    a=tuple(map(tuple,v['choice']))
    opts=options(n,p,f,'Z'if v['key']=='X'else 'X')
    loc=DIR/n/'refine'/'fast';loc.mkdir(exist_ok=True)
    for T in range(7,11):
        for span in range(9,15):
            for j,b in enumerate(opts):
                x,y=(a,b) if v['key']=='X'else (b,a)
                res=synth(n,p,x,y,span,T,4)
                if res:
                    res.update(source=f)
                    print('CLOCK',n,f,j,T,span,flush=True)
                    put(loc/f,res);return res
            print('no clock',n,T,span,len(opts),flush=True)
def target(n):
    for f in sorted((DIR/n/'refine/exact').glob('*.json')):
        q=read(f)
        if q['d']>=21 and not (DIR/n/'refine/fast'/f.name).exists():goal(n,q['period'],f.name)
if __name__=='__main__':
    for n in PEAK,NEXT:target(n)
