"""Prune a screened sequence using counterexamples from sector exclusions."""
from pathlib import Path
import json,time,subprocess,sys
from multiprocessing import get_context
from tiles import *
from refine import sparse
from exact import exclude, dense

root=Path('results/runs')
def rust(doc,sector,name,cutoff=None):
    path=root/(name+'.json')
    path.write_text(json.dumps(doc))
    cmd=['tools/QEDist/rust/target/release/qedist-cli','certify',str(path),'--protocol','w30-auto','--sector',sector,'--threads','1','--json']
    cmd+=(['--cutoff',str(cutoff)] if cutoff is not None else ['--exact'])
    p=subprocess.run(cmd,capture_output=True,text=True,timeout=600)
    if p.returncode not in (0,10):raise RuntimeError((p.returncode,p.stderr[:500]))
    ans=json.loads(p.stdout)
    assert ans['coverage_scope']=='full'
    return ans

def clean(l):
    start=time.monotonic()
    source=json.loads((root/f'square{l}_3.spec').read_text())
    spec=source['spec'];d=source['target'];original=spec['cuts'][:]
    attempts=0
    while True:
        attempts+=1;spec['cuts']=[]
        x,z,pos=build(spec);labels=list(range(len(pos)));steps=[]
        for a,q in original:
            j=labels.index(q);res=shorten(x,z,pos,j,a,4,4,8)
            if res is None:continue
            C=x if a=='X' else z
            pivot=C[np.flatnonzero(C[:,j])[0]].copy()
            steps.append((a,q,j,pivot));spec['cuts'].append([a,q])
            x,z=res;labels.pop(j);pos=np.delete(pos,j,axis=0)
        n=len(pos);name=f'clean{l}'
        assert n-fast.rank(x)-fast.rank(z)==18 and not (x@z.T%2).any()
        doc=dict(schema='cssdist.code.v1',name=name,n=n,hx=sparse(x),hz=sparse(z))
        for sector in 'xz':
            ans=rust(doc,sector,name,d-1)
            if (ans.get('distance_lower_bound') or 0)>=d:continue
            assert ans['witness_verified']
            v=np.zeros(n,np.uint8);v[ans['witness']]=1
            assert v.sum()<d
            for a,q,j,pivot in reversed(steps):
                v=np.insert(v,j,0)
                if a.lower()!=sector and pivot@v%2:
                    original.remove([a,q]);break
            else:raise AssertionError('lower bound of parent')
            print(l,n,sector,len(ans['witness']),attempts,time.monotonic()-start,flush=True)
            break
        else:break
    doc['witnesses']={}
    for sector in 'xz':
        ans=rust(doc,sector,name)
        assert ans['witness_verified'] and ans['exact_distance']>=d
        doc['witnesses'][sector.upper()]=[ans['witness']]
        (root/f'{name}.{sector}.json').write_text(json.dumps(ans))
    (root/f'{name}.json').write_text(json.dumps(doc))
    (root/f'{name}.spec').write_text(json.dumps(spec))
    print('FINAL',l,n,{k:len(v[0]) for k,v in doc['witnesses'].items()},attempts,time.monotonic()-start,flush=True)

if __name__=='__main__':
    with get_context('fork').Pool(4) as pool:pool.map(clean,[13,14,15,16])
