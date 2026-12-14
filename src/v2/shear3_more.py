"""Include the reverse orientation, which is distinct with directed matching moves."""
from shear3_solve import *
def reverse(L,g):
    V=design(L,g);ok=[]
    for v in V:
        u=[(-t)%L for t in v]
        if u==v:continue
        item=early(L,u,g)
        if item:item[0].delete();ok.append(u)
    print('reversed',L,g,len(V),len(ok),flush=True)
    put(BASE/f'reverse{L}_{g}.json',ok)
    hwords.cache_clear();library.cache_clear()
def shortest(L,g,sym,tag):
    for r in range(2,1+sym):
        if L%r==0:run(L,g,r,70,4,tag)
if __name__=='__main__':
    for v in sys.argv[1:]:
        L,g=map(int,v.split(','))
        if not (BASE/f'reverse{L}_{g}.json').exists():reverse(L,g)
        if (BASE/f'near{L}_{g}.json').exists():shortest(L,g,min(L//2,12),'near')
        shortest(L,g,min(L//2,12),'reverse')
        run(L,g,None,45,4,'reverse')
