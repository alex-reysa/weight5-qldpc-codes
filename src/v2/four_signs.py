"""Check the 3-row reflected-cycle survivors with explicit logicals."""
from four_static import BASE,need
from codes import *
from cubic_upper import support
from collections import Counter
import dihedral
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
def tasks():
    data=read(BASE/'a3_0-signed.json')
    assert len(data)==26
    for t,(name,v,L,g,h)in enumerate(data):
        assert name=='a3_0' and g==need(6*L)
        for j,u in enumerate(h):yield t,j,name,v,L,g,u
def generate(inp):
    t,j,name,v,L,g,u=inp
    m,E,V,A=dihedral.profile(name)
    y=A@u;neg=A@v%2
    return dihedral.matrices(len(m),L,[(i,q,y[i,q],neg[i,q])for i,q in E])
def job(inp):
    x,z=generate(inp);t,j,name,v,L,g,u=inp
    assert not (x@z.T%2).any()
    w=[]
    for key in 'XZ':
        q=solve(x,z,key)
        w.append(sorted(q['witness']))
        if len(w[-1])<g:break
    return [t,j,w]
def verify(save=False):
    f=BASE/'signed3.jsonl';items=list(tasks())
    if save:
        start=monotonic()
        offset=sum(1 for u in open(f))if f.exists()else 0
        with ThreadPoolExecutor(3)as pool,open(f,'a')as out:
            for i,v in enumerate(pool.map(job,items[offset:]),offset):
                print(json.dumps(v),file=out,flush=True)
                if i%50==49:print(i+1,round(monotonic()-start,2),flush=True)
                if min(map(len,v[-1]))>=items[i][5]:print('gate',items[i],flush=True)
    c=Counter();gates=[]
    for u,(t,j,out)in zip(items,map(json.loads,open(f)),strict=True):
        assert (t,j)==u[:2]
        x,z=generate(u);q=u[5]
        for v,(_,C,S) in zip(out,sectors(x,z)):support(C,S,v)
        c[min(map(len,out))]+=1
        if min(map(len,out))>=q:gates.append(u)
    print('reflected K33',len(items),c,len(gates),flush=True)
    assert len(items)==1109 and not gates
if __name__=='__main__':verify('save'in sys.argv)
