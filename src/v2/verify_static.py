"""Rebuild every selected code, its witnesses and both independent lower bounds."""
from codes import *
from concurrent.futures import ThreadPoolExecutor
from exact import exclude
import time,random,tiles_v2,ex_cloud
from collections import defaultdict
KEYS=('matrix_sha256','n','k','exact_distance','distance_lower_bound','distance_upper_bound','coverage_scope','distance_scope','witness_weight','witness_sector','protocol')
def check_rust(report,other,key,c,s,d):
    for k in KEYS:assert report[k]==other[k],(key,k,report[k],other[k])
    assert report['code']=='input' and report['code_path']=='matrix.json'
    assert report['protocol']=='w30-auto' and report['witness_verified'] and report['witness_source']!='supplied'
    assert report['exact_distance']==d and report['witness_sector'].upper()==key
    witness(c,s,report['witness'],d)
def invariant(doc,control=False):
    n=doc['n'];spec=doc['spec'];x,z,pos=construct(spec)
    assert doc['schema']=='qldpc.frontier.v2' and sparse(x)==doc['hx'] and sparse(z)==doc['hz']
    assert doc['coordinates']==(pos.tolist() if pos is not None else None)
    st=graph(x,z,8 if pos is not None else 6 if doc['name']=='ibm_144_12_12' else 5)
    assert all(doc[k]==v for k,v in st.items()) and len(x)>0 and len(z)>0
    assert np.all(x.any(0)&z.any(0))
    # A generator can straddle independent blocks even when the stabilizer
    # group factors. RREF in a fixed coordinate order cannot do this.
    from scipy.sparse import vstack
    B=vstack([csr_matrix(gf2_rref(a)[0].astype(np.int32)) for a in (x,z)])
    assert connected_components(B.T@B,directed=False,return_labels=False)==1
    if spec['family']=='clean_tile':
        loc=tiles_v2.locality(x,z,pos)
        assert all(doc['audit'][k]==v for k,v in loc.items())
        b=spec['base'];assert np.all(pos<[2,b['lx'],b['ly']])
    if spec['family']=='cycle':
        a,b,L=spec['a'],spec['b'],spec['L']
        m=np.zeros((a,b),np.uint8)
        for i,j,v in spec['edges']:m[i,j]^=1
        assert doc['k']==a+b-2*gf2_rank(m) and n==(a+b)*L and doc['d']<=L
    if not control and pos is None:
        assert 100<=n<=420 and doc['d']>=12
    d=min(doc['distances'].values())
    assert d==doc['d'] and doc['Q']==doc['k']*d*d/n
    reps=orbit_reps(n,doc['symmetry_generators'],x,z)
    assert len(reps)==doc['independent_roots']
    for k,c,s in sectors(x,z):
        assert len(doc['witnesses'][k])>0
        for w in doc['witnesses'][k]:witness(c,s,w,doc['distances'][k])
        v=tests(c,s)
        assert len(v)==doc['k'] and not (v@s.T%2).any() and gf2_rank(np.vstack([c,v]))==gf2_rank(c)+doc['k']
    return x,z,reps
def ruled_out(c,s,cap,roots,workers,r):
    # Mirror the independent Cloud enumeration where one was used. The
    # no-automorphism runs use a different root shuffle from exact.parallel.
    if 'xiper' not in r:
        v,count=parallel(c,s,cap,roots,workers)
        assert not v
    else:
        seq=roots.copy();all_roots=len(roots)==c.shape[1]
        if all_roots:random.Random(98137).shuffle(seq)
        else:seq=np.random.default_rng(98137).permutation(seq).tolist()
        t=tests(c,s)
        def check(j):
            v,count=exclude(c,s,cap,seq,t,0,all_roots,j,64)
            assert not v,(cap,v)
            return count
        with ThreadPoolExecutor(workers) as po:count=sum(po.map(check,range(64)))
    assert r['excluded_through']==cap and count==r['nodes']>0,(cap,count,r['nodes'])
    return count
def rust(doc,pair):
    x,z=pair
    for k,c,s in sectors(x,z):
        fresh=solve(x,z,k)
        assert fresh['k']==doc['k'] and fresh['n']==doc['n']
        check_rust(doc['certification'][k]['rust'],fresh,k,c,s,doc['distances'][k])
def check_static(workers=8,subset=None):
    start=time.monotonic();allfiles=[]
    items=list(tiles_v2.specs())
    assert len(items)==7 and {n:v for n,s,v in items}==read(tiles_v2.TILES/'audit.json')
    for n,s,v in items:
        doc=read(tiles_v2.TILES/(n+'.json'))
        assert doc['spec']==s and doc['audit']==v and doc['distances']==dict(X=doc['d'],Z=doc['d'])
    for folder,mask in [('controls','*.json'),('codes','*.json'),('companion','tile_*.json')]:
        for f in sorted((OUT/folder).glob(mask)):
            if not subset or f.stem in subset:allfiles.append(f)
    assert allfiles
    tags=defaultdict(set);total=0
    with ThreadPoolExecutor(2) as pool:
        jobs=[]
        for f in allfiles:
            doc=read(f)
            assert f.stem==doc['name']
            x,z,reps=invariant(doc,f.parent.name=='controls')
            for r in doc['certification'].values():
                if 'xiper' in r:tags[r['xiper']].add(f)
            jobs.append((doc,x,z,reps,pool.submit(rust,doc,(x,z))))
        for tag,files in sorted(tags.items()):
            sources={ROOT/p for p in read(OUT/'cert'/tag/'paths.json')}
            for f in files-sources:
                # For the doubled-leaf search we certify in the screening
                # directory before promoting the final undominated subset.
                candidate=OUT/'search/leaf2/candidates'/f.name
                assert candidate in sources and f.parent==OUT/'codes'
                assert candidate.read_bytes()==f.read_bytes()
            ex_cloud.check(tag)
        for doc,x,z,reps,job in jobs:
            name=doc['name'];counts=[]
            for k,c,s in sectors(x,z):
                d=doc['distances'][k]
                counts.append(ruled_out(c,s,d-1,reps,workers,doc['certification'][k]))
            job.result();total+=sum(counts)
            print('dual exact',name,doc['distances'],counts,'at',round(time.monotonic()-start,1),'s',flush=True)
    print('PASS static',len(allfiles),'cases',total,'nodes',flush=True)
if __name__=='__main__':check_static(7,sys.argv[1:])
