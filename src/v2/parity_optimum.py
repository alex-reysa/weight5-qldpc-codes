"""Count all parity-dependent bare hook sets compatible with distance 22.
Only hook pairs count. Constants in the two pairs can be reversed
without changing this list. Certificates use actual data logicals.
"""
from hetero import *
from general_proof import weights
from strong_clock import convert
from collections import Counter
from pathlib import Path
F=['X5592b07ee191e08c70.json','X84dc5040c16e500e1a.json']
P=DIR/PEAK/'refine'/'parity_optimum.json'
def known():
    root=P.parent/'exact'
    out={}
    for j,f in enumerate(F):
        a=read(root/f)
        assert a['period']==2 and a['key']=='X' and a['d']==22
        for side,o in images(PEAK,'X',2,a['choice']):
            if side!='X':continue
            assert out.setdefault(o,j)==j
    return out

def block(q):return [-11*i-1-j for i,h in enumerate(q)for j in h]
def restrict(a,engine='cadical195',tight=True,verbose=False,limit=2000):
    n=PEAK;k='X';p=2
    f,tags,ix=formula(n,k,p,a,0,core=tight)
    A=known()
    clauses=f+[block(q)for q in A]
    if verbose:print('constraints',engine,len(a),len(f),len(tags),len(A),flush=True)
    with Solver(name=engine,bootstrap_with=clauses)as so:
        count=0
        if not so.solve(assumptions=tags):
            if not tight:return []
            te=set(so.get_core())
            return [a[j]for j,t in zip(ix,tags)if t in te]
        found=[]
        while True:
            v=set(so.get_model())
            opt=tuple(tuple(j for j in range(10)if 11*i+1+j in v)for i in range(18))
            assert all(len(z)==2 for z in opt)
            found.append(opt)
            so.add_clause(block(opt))
            if len(found)==limit or not so.solve(assumptions=tags):break
        print('residual',len(found),Counter((sum(9 not in h for h in o),sum(u!=v for u,v in zip(o[::2],o[1::2]))) for o in found).most_common(6),flush=True)
        if found:print('example',found[0],flush=True)
        return None
def search(save=False):
    a=simplify(PEAK,'X',allwords(PEAK,'X'))
    print('seed',len(a),Counter(known().values()),flush=True)
    for i in range(12):
        v=restrict(a,verbose=True)
        if v is None:return
        if len(v)==len(a):break
        a=v
    print('core',len(a),flush=True)
    if save:put(P,dict(words=a,files=F))
if __name__=='__main__':search('save'in sys.argv)
