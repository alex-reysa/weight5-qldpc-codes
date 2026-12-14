"""Compact, deterministic V2 CSS construction and independent distance checks."""
import hashlib,json,subprocess,sys,tempfile
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'src'))
from css_verify import gf2_rank,gf2_rref
from exact import tests,orbit_reps,parallel,dense
from refine import sparse
from artifacts import construct as v1
from tiles import build as tile_build
QEDIST=ROOT/'tools/QEDist/rust/target/release/qedist-cli'
OUT=ROOT/'results/v2'
def read(path):return json.loads(Path(path).read_bytes())
def put(path,doc):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(doc,indent=1)+'\n')
def digest(file):return hashlib.sha256(Path(file).read_bytes()).hexdigest()
def shifts(rows,cols,L,edges):
    a=np.zeros((rows*L,cols*L),np.uint8);s=np.arange(L)
    for i,j,e in edges:
        assert 0<=i<rows and 0<=j<cols and 0<=e<L
        a[i*L+(s+e)%L,j*L+s]^=1
    return a
def quartet(r):
    s,L=r['s'],r['L']
    assert s in (7,10)
    p=[1,2,3,4,0,6,7,8,9,5] if s==10 else [(i+1)%7 for i in range(7)]
    q=[3,5,6,8,9,0,4,2,1,7] if s==10 else [(i+3)%7 for i in range(7)]
    edges=[[i,i,0] for i in range(s)]+[[v[i],i,r['shifts'][j*s+i]] for j,v in enumerate((p,q)) for i in range(s)]
    return dict(family='cycle',a=s,b=s,L=L,edges=edges)
def cmatrix(spec):
    L=spec['L'];a=spec['a'];b=spec['b']
    A=shifts(a,b,L,spec['edges'])
    B=np.eye(L,dtype=np.uint8)^np.roll(np.eye(L,dtype=np.uint8),1,axis=0)
    x=np.hstack((A,np.kron(np.eye(a,dtype=np.uint8),B)))
    z=np.hstack((np.kron(np.eye(b,dtype=np.uint8),B.T),A.T))
    return x,z,None
def construct(spec):
    family=spec['family']
    if family=='cycle':return cmatrix(spec)
    if family=='exchange':
        from exchange import build
        return build(spec)
    if family=='rotated':
        from rotated import patch
        return (*(dense(rows,spec['d']**2) for rows in patch(spec['d'])),None)
    if family=='masked':
        L=spec['L'];cols=spec['cols']
        return (*(shifts(spec['m'+t],cols,L,spec['e'+t]) for t in 'xz'),None)
    if family=='census':
        from zipfile import ZipFile
        with ZipFile(ROOT/'benchmarks/challenge-codes.zip') as archive:
            body=archive.read('codes/'+spec['id']+'.json')
        assert hashlib.sha256(body).hexdigest()==spec['hash']
        d=json.loads(body)
        return (*(dense(d['checks'][t],d['n']) for t in 'XZ'),None)
    if family=='reference':
        p=ROOT/'results/runs'/('reference-'+spec['id']+'.json')
        d=read(p);assert digest(p)==spec['hash']
        return (*(dense(d['checks'][t],d['n']) for t in 'XZ'),None)
    if family=='clean_tile':
        x,z,pos=tile_build(spec['base'])
        assert min(np.concatenate([x.sum(1),z.sum(1)]))>=1
        cut=spec['removed']
        units=sorted(single(x)+single(z))
        assert units==cut and len(cut)==len(set(cut))
        def remove(a):
            b=np.delete(a,cut,axis=1);return b[b.any(1)]
        return remove(x),remove(z),np.delete(pos,cut,axis=0)
    return v1(spec)
def single(a):
    r=gf2_rref(a)[0]
    return sorted(r[r.sum(1)==1].nonzero()[1].tolist())
def graph(x,z,limit=5):
    assert x.shape[1]==z.shape[1] and not (x@z.T%2).any()
    n=x.shape[1];both=np.vstack([x,z])
    assert set(np.unique(both))=={0,1}
    weights=both.sum(1);deg=both.sum(0)
    assert weights.min()>=2 and weights.max()<=limit and deg.min()>=1 and deg.max()<=limit
    assert not single(x) and not single(z)
    assert connected_components(csr_matrix(both.T@both),directed=False,return_labels=False)==1
    rx,rz=gf2_rank(x),gf2_rank(z)
    assert n>rx+rz
    def hist(a):return {str(int(v)):int((a==v).sum()) for v in np.unique(a)}
    return dict(n=n,k=n-rx-rz,rank=[rx,rz],weights=hist(weights),degrees=hist(deg))
def witness(check,stab,w,d):
    v=np.zeros(check.shape[1],np.uint8)
    assert len(w)==len(set(w))==d and min(w)>=0 and max(w)<len(v)
    v[w]=1
    assert not (check@v%2).any() and gf2_rank(np.vstack([stab,v]))==gf2_rank(stab)+1
def solve(x,z,key,timeout=3600,protocol='w30-auto'):
    """No hints, no cutoffs, no supplied automorphisms or named instance."""
    inp=dict(schema='cssdist.code.v1',name='input',n=x.shape[1],hx=sparse(x),hz=sparse(z))
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp)/'matrix.json').write_text(json.dumps(inp))
        cmd=[str(QEDIST),'certify','matrix.json','--protocol',protocol,'--sector',key.lower(),'--threads','1','--exact','--json']
        # QEDist has an independent 3600-second wall limit. The larger
        # extension replays request more time from both processes.
        if timeout>3600:cmd+=['--timeout',str(int(timeout))]
        p=subprocess.run(cmd,cwd=tmp,capture_output=True,text=True,timeout=timeout+30)
        if p.returncode:raise RuntimeError((p.returncode,p.stderr[:500],p.stdout[:300]))
        res=json.loads(p.stdout)
    d=res['exact_distance']
    assert res['coverage_scope']=='full' and res['distance_scope'].upper()==res['witness_sector'].upper()==key
    assert res['n']==inp['n'] and d and d==res['distance_lower_bound']==res['distance_upper_bound']==res['witness_weight']
    assert res['witness_verified'] and res['witness_source']!='supplied'
    witness(z if key=='X' else x,x if key=='X' else z,res['witness'],d)
    return res
def translation(spec):
    L=spec['L'];b=spec['cols'] if spec['family']=='masked' else spec['a']+spec['b']
    return [(j//L)*L+(j+1)%L for j in range(L*b)]
def sectors(x,z):
    return [('X',z,x),('Z',x,z)]
def certify(spec,name,perms=None,independent=True,workers=8):
    x,z,pos=construct(spec);stats=graph(x,z,8 if pos is not None else 6 if spec['family']=='BB' else 5)
    if perms is None:perms=[translation(spec)] if spec['family'] in ('cycle','masked') else []
    roots=orbit_reps(stats['n'],perms,x,z);ds={};ws={};cert={}
    for key,c,s in sectors(x,z):
        res=solve(x,z,key)
        assert res['k']==stats['k'];d=res['exact_distance']
        ds[key]=d;ws[key]=[sorted(res['witness'])]
        cert[key]=dict(rust=res)
        if independent:
            bad,nodes=parallel(c,s,d-1,roots,workers=workers)
            assert not bad
            cert[key].update(excluded_through=d-1,nodes=nodes)
    d=min(ds.values())
    return dict(schema='qldpc.frontier.v2',name=name,**stats,d=d,distances=ds,Q=stats['k']*d*d/stats['n'],spec=spec,
                hx=sparse(x),hz=sparse(z),witnesses=ws,symmetry_generators=perms,independent_roots=len(roots),
                coordinates=None if pos is None else pos.tolist(),certification=cert)
