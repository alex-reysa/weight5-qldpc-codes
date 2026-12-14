#!/usr/bin/env python3
"""Rebuild, re-exclude, and check the actual circuit files. Run from any directory."""
import hashlib,os,sys,subprocess,tempfile,json,math,shutil
from pathlib import Path
ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
if (ROOT/'.venv/bin/python').is_file() and Path(sys.prefix).resolve()!=(ROOT/'.venv').resolve():
    os.execv(str(ROOT/'.venv/bin/python'),[str(ROOT/'.venv/bin/python'),str(Path(__file__).resolve()),*sys.argv[1:]])
if not __debug__:raise RuntimeError('Verification requires assertions enabled')
sys.path.insert(0,str(ROOT/'src/v2'))
sys.path.insert(0,str(ROOT/'src'))
cli=Path('tools/QEDist/rust/target/release/qedist-cli')
def check_solver_tree():
    """Recreate the Git object ID even when running from a source ZIP."""
    rust=Path('tools/QEDist/rust')
    def obj(kind,data):
        return hashlib.sha1(kind+b' '+str(len(data)).encode()+b'\0'+data).digest()
    def tree(folder):
        items=[]
        for f in folder.iterdir():
            if f==rust/'target' or f.name in ('.DS_Store','__pycache__'):continue
            assert not f.is_symlink(),f
            name=f.name.encode()
            if f.is_dir():
                t=tree(f)
                if t is None:continue
                items.append((name+b'/',b'40000 '+name+b'\0'+t))
            else:
                items.append((name,b'100644 '+name+b'\0'+obj(b'blob',f.read_bytes())))
        if items:return obj(b'tree',b''.join(v for k,v in sorted(items)))
    sha=tree(rust).hex()
    # dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0:rust
    assert sha=='8fafdeb3a16bbbd3841d25db03a673d9a6fa0076',sha
    print('PASS pinned QEDist Rust source tree',sha,flush=True)

def compile_tools():
    for name in ['fast_qec','exclude']:
        src=Path('src')/(name+'.c');dst=src.with_name('lib'+name+'.so')
        if __name__=='__main__' or not dst.exists() or dst.stat().st_mtime_ns<src.stat().st_mtime_ns:
            with tempfile.TemporaryDirectory(dir='src') as d:
                path=Path(d)/dst.name
                subprocess.run([shutil.which('clang') or 'gcc','-O3','-march=native','-pthread','-shared','-fPIC',str(src),'-o',str(path),'-lm'],check=True)
                path.replace(dst)
    if not cli.exists():
        subprocess.run(['cargo','build','--release','--locked','--manifest-path','tools/QEDist/rust/Cargo.toml','--bin','qedist-cli'],check=True)
if __name__=='__main__':check_solver_tree()
compile_tools()
if __name__=='__main__':
    assert subprocess.check_output([cli,'--version'],text=True).strip()=='qedist-cli 1.0.0'
    print('QEDist CLI binary SHA-256',hashlib.sha256(cli.read_bytes()).hexdigest(),flush=True)
import numpy as np
import stim
from artifacts import NAMES,construct,checksum,OUT
from exact import tests,orbit_reps,parallel,translations
from css_verify import gf2_rank
from refine import sparse
from circuits import schedule,memory,certify_dem
from tiles import mixed
from bench import interval
from check_trials import controls,check_trials
import check_routes
from concurrent.futures import ThreadPoolExecutor

def validate(doc):
    x,z,pos=construct(doc['spec']);n=doc['n'];k=doc['k'];w=doc['w']
    assert x.shape[1]==z.shape[1]==n
    assert doc['hx']==sparse(x) and doc['hz']==sparse(z)
    assert not np.any((x@z.T)&1)
    assert doc['check_ranks']==[gf2_rank(x),gf2_rank(z)]
    assert n-sum(doc['check_ranks'])==k>0
    assert max(a.sum(1).max() for a in (x,z))==w
    assert max(x.sum(0)+z.sum(0))<=w
    if pos is not None:
        assert pos.tolist()==doc['coordinates'] and len(set(map(tuple,pos)))==n
        s=doc['spec']
        assert (s['bx'],s['by'])==(4,4) and mixed(s['f'],s['g'])>=k
        assert np.all(pos>=0) and np.all(pos<[2,s['lx'],s['ly']])
        # Each check must fit without wraparound, including recombinations.
        for h in (x,z):
            for row in h:
                assert np.all(np.ptp(pos[row!=0,1:],axis=0)<[s['bx'],s['by']])
    if doc['spec']['family']=='CLP':
        assert doc['spec']['actions']==[[4,1,2],[11,-1,1],[6,1,3]]
        assert doc['symmetry_generators']==translations()
        assert all(min(t for t in range(1,11) if (i+6*t)%15==i and (j+3*t)%6==j)==10
                   for i in range(15) for j in range(6))
        # Full column Gram test for the three-term permutation sum.
        a=x[:90,:90]
        gram=a.T@a
        assert (gram.diagonal()==3).all()
        np.fill_diagonal(gram,0)
        assert gram.max()<=2
    if doc['spec']['family'] in ('cyclic-CLP','two-orbit-CLP'):
        import voltage_exact
        specs=doc['spec']
        if specs['family']=='two-orbit-CLP':
            from compact import define
            assert define(specs['r'],*specs['parameters'])==specs and specs['order']==400
        else:assert voltage_exact.spec(specs)==specs
        r=specs['r']
        assert specs['transitive'] and specs['order']==10*r*specs['H'] and specs['H']>1
        assert r in (8,9) and n==40*r and k==8
        assert doc['symmetry_generators']==[[i*r+(j+1)%r for i in range(40) for j in range(r)]]
        a=x[:10*r,:10*r]
        gram=a.T@a
        assert (gram.diagonal()==3).all()
        np.fill_diagonal(gram,0)
        assert gram.max()<=2
    roots=orbit_reps(n,doc['symmetry_generators'],x,z)
    assert len(roots)==doc['independent_roots']
    for key,c,s in [('X',z,x),('Z',x,z)]:
        d=doc['distances'][key];v=doc['witnesses'][key][0]
        assert v==sorted(set(v)) and len(v)==d and min(v)>=0 and max(v)<n
        row=np.zeros(n,np.uint8);row[v]=1
        assert not ((c@row)&1).any() and gf2_rank(np.vstack([s,row]))==gf2_rank(s)+1
        T=tests(c,s)
        assert len(T)==k and not (T@s.T%2).any() and gf2_rank(np.vstack([c,T]))==gf2_rank(c)+k
    assert doc['d']==min(doc['distances'].values()) and doc['Q']==k*doc['d']**2/n
    return x,z,pos,roots

def engine_a(doc):
    from codes import solve
    from exact import dense
    x,z=(dense(doc['h'+k],doc['n']) for k in 'xz')
    for sector in 'XZ':
        result=solve(x,z,sector)
        assert result['n']==doc['n'] and result['k']==doc['k']
        assert result['exact_distance']==doc['distances'][sector]

def check_circuit(doc,x,z,pos):
    n=doc['n'];left=pos[:,0]==0 if pos is not None else np.arange(n)<n//2
    sch=schedule(x,z,left);m=doc['circuit']
    assert m['stim_version']==stim.__version__
    assert m['qubits']==sch['total'] and m['cx_layers_per_period']==sch['depth']
    assert m['data']==n and m['checks']==len(x)+len(z) and m['flags']==sch['total']-n-len(x)-len(z)
    assert m['p']==.001 and m['noise']=='standard' and m['rounds']==1
    for a,check,stab,key in [('X',x,z,'Z'),('Z',z,x,'X')]:
        cert=m['memory'][a]
        assert cert['sector']==key
        for suffix in ('stim','dem'):
            path=Path(cert[suffix]['file'])
            assert path==OUT/'circuits'/(doc['name']+'_'+a+'.'+suffix)
            assert checksum(path)==cert[suffix]['sha256']
        saved=stim.Circuit.from_file(cert['stim']['file'])
        dem=stim.DetectorErrorModel.from_file(cert['dem']['file'])
        circ,info=memory(x,z,sch,a)
        assert str(saved)==str(circ) and str(circ.detector_error_model())==str(dem)
        assert saved.num_observables==doc['k'] and saved.num_detectors==cert['detectors']
        assert saved.num_ticks==cert['ticks'] and saved.num_qubits==sch['total']
        proof=certify_dem(saved,info,check,stab,doc['witnesses'][key][0])
        assert all(cert[field]==v for field,v in proof.items()) and proof['d_circ']==doc['distances'][key]
    assert m['d_circ']==doc['d']

def verify_bench():
    from bench import surface
    grids=[
        ('benchmarks',list(n for n in NAMES if n not in ('clean17','clean20','lift8_13','lift9_128','lift400'))+['rot'+str(d) for d in (13,14,16,18,19,20)],1),
        ('compact_benchmarks',['lift400'],1),
        ('lift_benchmarks',['lift8_13','lift9_128','prior192','prior240'],1),
        ('extra_benchmarks',['clean17'],1),('shortest_benchmarks',['clean20'],1),
        ('parent_benchmarks',['prior288','parent12','parent16'],1),
        ('repeated_flagged',['flag360','rot20'],20),('repeated_memory',['bare360','rot18'],18),
        ('short_schedule',['bare360','rot18'],1)]
    for file,names,cycles in grids:
        rows=list(map(json.loads,open(OUT/(file+'.jsonl'))))
        want=set()
        for name in names:
            for a in 'XZ':
                want.update((name,a,'standard',p) for p in [.001,.002,.003,.005])
                if cycles>1 or file in ('lift_benchmarks','compact_benchmarks') or name in ('bb72','bb144','groups5_0','rot20'):continue
                ps=[.0008,.001,.002,.003,.005] if file=='short_schedule' else [.0006,.0008,.001,.002,.003,.005]
                want.update((name,a,'si1000',p) for p in ps)
        assert len(rows)==len(want),(file,len(rows),len(want))
        for r in rows:
            want.remove((r['code'],r['basis'],r['model'],r['p']))
            assert r['rounds']==cycles and 0<=r['failures']<=r['shots'] and r['shots']>0
            assert r['p_block']==r['failures']/r['shots'] and r['wilson95']==interval(r['failures'],r['shots'])
        assert not want
    for d in [13,14,16,18,19,20]:
        for a in 'XZ':
            assert len(surface(d,a,.001,'standard').shortest_graphlike_error())==d
    print('Checked matching patch distances, all benchmark cells and intervals. Sampling is separate.',flush=True)

def check_short_circuit():
    from bare import prove
    from circuits import make
    from circuits import events,bits
    doc=json.loads((OUT/'clp_360_6_20.json').read_text())
    x,z,sch=make(doc,flagged=False)
    ref=json.loads((OUT/'runs/bare_groups5_0.json').read_text())
    assert sch['total']==ref['qubits']==720 and sch['depth']==ref['cx']==5
    for a,c,s,key in [('X',x,z,'Z'),('Z',z,x,'X')]:
        expected=ref['memory'][a]
        stimfile=OUT/'circuits'/('bare_groups5_0_'+a+'.stim')
        circ,info=memory(x,z,sch,a)
        assert str(circ)==str(stim.Circuit.from_file(str(stimfile)))
        def solve(inp,sector,name):
            from exact import dense
            H=dense(inp['hz' if key=='X' else 'hx'],inp['n'])
            S=dense(inp['hx' if key=='X' else 'hz'],inp['n'])
            w=expected['hook_witness'];v=np.zeros(inp['n'],np.uint8);v[w]=1
            assert v.sum()==len(w) and not np.any(H@v%2) and gf2_rank(np.vstack([S,v]))>gf2_rank(S)
            from codes import solve as unhinted
            ans=unhinted(S,H,key) if key=='X' else unhinted(H,S,key)
            assert ans['exact_distance']==len(w)
            return dict(exact_distance=len(w),witness_verified=True,witness=w)
        assert prove(circ,info,c,s,sch,key,'extended360',solve)==expected
        det=obs=0
        for i,(ds,ls,_) in enumerate(events(circ.detector_error_model())):
            if i in expected['fault_witness']:det^=bits(ds);obs^=bits(ls)
        assert det==0 and obs
    print('Verified both unflagged 360-qubit DEMs at circuit distance 18 and 20.',flush=True)

def verify_trials():
    with ThreadPoolExecutor(max_workers=2) as pool:
        runs=[pool.submit(engine_a,r) for r in controls()]
        check_trials()
        for run in runs:run.result()
    print('Verified both static distances of all seven matched CSS comparators.',flush=True)

def historical():
    if sys.argv[1:]:raise SystemExit('Usage: .venv/bin/python verify_results.py')
    with ThreadPoolExecutor(max_workers=5) as work:
        movement=work.submit(check_routes.verify)
        packet_checks=work.submit(verify_trials)
        short=work.submit(check_short_circuit)
        for f,name in NAMES.items():
            doc=json.loads((OUT/(name+'.json')).read_text())
            assert doc['name']==name and doc['benchmark_key']==f
            x,z,pos,roots=validate(doc)
            a=work.submit(engine_a,doc)
            b=work.submit(check_circuit,doc,x,z,pos)
            for key,c,s in [('X',z,x),('Z',x,z)]:
                bad,nodes=parallel(c,s,doc['distances'][key]-1,roots,workers=10)
                assert not bad,(name,key,bad)
                print(name,key,'excluded through',doc['distances'][key]-1,'in',nodes,'independent nodes',flush=True)
            a.result();b.result()
            print(name,'OPTIMAL',doc['distances'],'d_circ',doc['circuit']['d_circ'],flush=True)
        short.result();packet_checks.result();movement.result()
    verify_bench()
    from check_trials import check_lifts
    check_lifts(engine_a)
    import stress,compact_trial
    assert len(stress.compare())==4
    print('Verified held-out stress trials and four corrected Fisher tests.',flush=True)
    compact_trial.check()
    check_routes.repeated()
    print('PASS',len(NAMES),'fully checked CSS instances including two controls',flush=True)
def main():
    if sys.argv[1:]:raise SystemExit('Usage: .venv/bin/python verify_results.py')
    print('Replaying the historical V1 files, including unshortened parents.',flush=True)
    historical()
    from verify_v2 import verify
    verify()
if __name__=='__main__':main()
