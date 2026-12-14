"""Single-cut exact tests for the L=16 square. Each child gets its own solver input."""
from squares import *
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory

def allowed(spec):
    x,z,pos=build(spec);labels=list(range(512))
    for a,q in spec['cuts']:labels.remove(q)
    options=[]
    for a,H in [('X',x),('Z',z)]:
        for j in np.flatnonzero((H.sum(0)==1)|(H.sum(0)==2)):
            q=labels[j]
            if shorten(x,z,pos,j,a,4,4,8) is None:continue
            _,i,b=pos[j]
            options.append((int(min(i,15-i)+min(b,15-b)),a,q))
    return sorted(options)

def verify_one(v):
    spec,a,q=v
    proposal={**spec,'cuts':spec['cuts']+[[a,q]]}
    x,z,pos=build(proposal)
    n=len(pos)
    if n-fast.rank(x)-fast.rank(z)!=18:return a,q,False,0
    sector='z' if a=='X' else 'x'
    name=f'try{n}{a}{q}'
    doc=dict(schema='cssdist.code.v1',name=name,n=n,hx=sparse(x),hz=sparse(z))
    H,S=(x,z) if a=='X' else (z,x)
    ub,wit=fast.isd(H,S,trials=50,goal=18,deep=False,seed=q+10)
    if ub<19:return a,q,False,ub
    res=rust(doc,sector,name,18)
    (root/(name+'.json')).unlink()
    if (res.get('distance_lower_bound') or 0)>=19:return a,q,True,res['distance_lower_bound']
    assert res['witness_verified'] and len(res['witness'])<19
    return a,q,False,len(res['witness'])

if __name__=='__main__':
    start=time.monotonic();s=json.load(open(root/'clean16.spec'));jobs=allowed(s)
    with ThreadPoolExecutor(5) as pool:
        choices=[]
        for a,q,ok,d in pool.map(verify_one,[(s,a,q) for _,a,q in jobs]):
            print(a,q,ok,d,time.monotonic()-start,flush=True)
            if ok:choices.append([a,q])
        print('count',len(choices),time.monotonic()-start,flush=True)
        while choices and "--single-pass" not in sys.argv:
            batch=[(s,a,q) for a,q in choices if (a,q) in [y[1:] for y in allowed(s)]]
            if not batch:break
            choices=[[a,q] for a,q,ok,d in pool.map(verify_one,batch) if ok]
            if not choices:break
            s['cuts'].append(choices.pop(0))
            (root/'best16.spec').write_text(json.dumps(s))
            print('accepted',s['cuts'][-1],512-len(s['cuts']),time.monotonic()-start,flush=True)
    print('seconds',time.monotonic()-start)
