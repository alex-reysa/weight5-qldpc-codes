from pathlib import Path
from lifts import pair,matrix
import numpy as np
import json,fast,sys,subprocess,time
from mirrors import construct

def sparse(a):return [v.nonzero()[0].tolist() for v in a]
def css(x,z,name,trials=500):
    witnesses={}
    for s,a,b in [('X',x,z),('Z',z,x)]:
        d,v=fast.isd(b,a,trials=trials,threads=4,seed=91)
        assert not np.any(b@v%2) and fast.rank(np.vstack([a,v]))==fast.rank(a)+1
        witnesses[s]=[v.nonzero()[0].tolist()]
    return dict(schema='cssdist.code.v1',name=name,n=x.shape[1],hx=sparse(x),hz=sparse(z),witnesses=witnesses)

def group(c):
    u=c['u']
    a=np.eye(len(u),dtype=np.uint8)
    for v in c['triple']:a^=matrix(v)
    return pair(a,u,c['reverse'])

def refine(f,count):
    start=time.monotonic()
    a=[w for x in open('results/runs/'+f+'.jsonl') for w in json.loads(x)['wins'].values()]
    for w in [5,6]:
        ranked=sorted([x for x in a if x['w']==w],key=lambda c:-c['Q_upper'])
        for i,c in enumerate(ranked[:count]):
            name=f'{f}{w}_{i}';n=c['n'];k=c['k'];root=Path('results/runs')/name
            if f=='groups':
                x,z=group(c);doc=css(x,z,name,trials=1200)
                ds=[len(t[0]) for t in doc['witnesses'].values()]
                d=min(ds)
            else:
                H=construct(c['spec']);C=np.roll(H,n,axis=1)
                d,v=fast.isd(C,H,trials=2500,threads=4,sym=True)
                assert not np.any(C@v%2) and fast.rank(np.vstack([H,v]))==n-k+1
                pauli=''.join('IXZY'[j] for j in v[:n]+v[n:]*2)
                assert d==n-pauli.count('I')
                doc=dict(schema='qedist.stabilizer.v1',name=name,n=n,x=sparse(H[:,:n]),z=sparse(H[:,n:]),witnesses=[pauli])
                ds=[d]
            print(name,n,k,c['upper'],ds,round(k*d*d/n,5),flush=True)
            root.with_suffix('.json').write_text(json.dumps(doc))
            root.with_suffix('.spec').write_text(json.dumps(c))
    print('seconds',time.monotonic()-start)
if __name__=='__main__':refine(sys.argv[1],int(sys.argv[2]))
