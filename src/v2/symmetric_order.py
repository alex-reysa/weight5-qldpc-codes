"""Find physical omissions preserving the order-three projected rotation."""
from hetero import *
from orbit_pairs import induce
from functools import lru_cache
def symmetry(n,p):
    group=induce(n,'X',p)
    for i,(k,v)in enumerate(group):
        if not i or k!='X':continue
        if all(v[v[v[u]]]==u for u in v):return v
    raise ValueError
def relation(n,p):
    f=symmetry(n,p)
    def lit(i,j):return 11*i+j+1
    return [[-lit(*u),lit(*v)] for u,v in f.items()]
def run(n,p,mode,sym=True,cap=50):
    F=system(n,p,base(n),mode)
    if sym:F+=relation(n,p)
    count=Counter();out=[]
    with Solver(name='cadical195',bootstrap_with=F)as s:
        while len(out)<cap and s.solve():
            v=set(s.get_model())
            opt=tuple(tuple(q for q in range(10)if 11*i+1+q in v)for i in range(9*p))
            assert all(len(row)==2 for row in opt)
            for key,image in images(n,'X',p,opt):
                if key=='X':s.add_clause([-11*i-1-j for i,h in enumerate(image)for j in h])
            count[sum(9 not in u for u in opt)]+=1
            out.append([list(x)for x in opt])
    print('search',n,p,'cycle',mode,'C3',sym,len(out),count,flush=True)
    return out
@lru_cache(None)
def base(n):return simplify(n,'X',allwords(n,'X'))
def probe(n=PEAK):
    for p in (11,22):
        for sym,force in [(True,True),(True,False),(False,True)]:
            v=run(n,p,force,sym,25)
            put(DIR/n/'refine'/f'p{p}_{int(force)}_{int(sym)}.json',v)
if __name__=='__main__':probe()
