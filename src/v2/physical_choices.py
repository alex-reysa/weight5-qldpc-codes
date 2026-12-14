"""Periodic, physically variable omission bounds and candidates."""
from deep_hooks import *
from orbit_pairs import solve_opt,images
from hook_general import layout
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json,hashlib
def problem(n,p,k,words,g,perfect=False,cap=10000):
    d,C,S,L,m,sets,M=case(n,k)
    tt={v:(i//L*p+i%p,j)for(i,j),v in layout(n,k)[3].items()}
    terms,cnf=variables(n,k)
    if not perfect:cnf=cnf[:m*4]
    def lit(a):
        row,t=divmod(abs(a)-1,3)
        return (1 if a>0 else -1)*(3*(row//L*p+row%p)+t+1)
    rules={tuple(map(lit,row))for row in cnf}
    codes={}
    for pair,j in terms.items():
        if j>0:
            i,u=tt[pair]
            assert codes.setdefault(lit(j),(i,u))==(i,u)
    for a,h in words:
        e=[terms[tuple(z)]for z in h]
        need=len(a)+len(h)+sum(int(j!=0)for j in e)-g+1
        v=[lit(j)for j in e if j]
        if need>len(v):continue
        assert need>=0
        for r in set(combinations(v,need)):
            for t in range(p):
                q=tuple(sorted({1+(j-1)//(3*p)*(3*p)+(j-1+3*t)%(3*p)for j in r}))
                rules.add(tuple(-i for i in q))
    result=[];cycle=9 if k=='X'else 0
    with Solver(name='cadical195',bootstrap_with=rules)as so:
        while len(result)<cap and so.solve():
            ids=[i for i in so.get_model()if i>0]
            assert len(ids)==9*p
            z=[None]*(9*p)
            for i in ids:
                t,j=codes[i]
                assert z[t] is None
                z[t]=tuple(sorted([j,cycle]))
            result.append(tuple(z))
            so.add_clause([-i for i in ids])
    return result
def choices(n,p,g,perfect=False,cap=5000):
    k='X'
    w=list(joined(n,k,g))
    for f in (DIR/n).glob(f'project_{g}_{k}_*.json'):w.extend(read(f))
    print('bank',n,p,g,len(w),flush=True)
    ans=problem(n,p,k,w,g,perfect,cap)
    sel=set();orbits=[]
    for v in ans:
        if v in sel:continue
        sel.update(b for a,b in images(n,k,p,v)if a==k)
        orbits.append(v)
    print(n,p,g,perfect,'options',len(ans),'orbits',len(orbits),flush=True)
    return [(n,k,p,list(map(list,o)))for o in orbits]
if __name__=='__main__':
    n=PEAK if sys.argv[1]=='396'else NEXT
    p,g=map(int,sys.argv[2:4])
    opt=choices(n,p,g,'perfect'in sys.argv)
    if 'solve'in sys.argv:
        n0=int(sys.argv[-1])
        with ThreadPoolExecutor(3)as tp:list(tp.map(solve_opt,opt[:n0]))
