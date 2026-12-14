"""Fresh fixed-size comparison at 12 logicals, two horizons, both Pauli memories."""
from bench import *
from artifacts import OUT
from circuits import certify_dem
from squares import rust
from scipy.stats import beta
import hashlib

# Each shot is an independent 12-logical memory. Pooling is forbidden across
# X/Z memories, horizons or architectures. Simultaneous upper limits are
# one-sided Clopper-Pearson with Bonferroni correction over all twelve cells.
COUNT=1024
P=.001
TARGET=.01
COPIES={'clp360':2,'prior288':3,'rot20':12}
def upper(f,n=COUNT):
    return float(beta.ppf(1-.05/12,f+1,n-f)) if f<n else 1.
def measure(job):
    name,b,r,seed=job
    copies=COPIES[name]
    t=time.monotonic()
    if name=='rot20':
        c=surface(20,b,P,'standard',r)
        assert len(c.shortest_graphlike_error())==20
        q=799
    else:
        f='groups5_0' if name=='clp360' else name
        x,z,s=instance(f)
        q=s['total']
        c,info=memory(x,z,s,b,r,P,'standard')
        check,stab,key=(x,z,'Z') if b=='X' else (z,x,'X')
        witness=json.load(open(OUT/'runs'/(f+'.json')))['witnesses'][key][0]
        proof=certify_dem(c,info,check,stab,witness)
        assert proof['d_circ']==20
        (OUT/'runs'/f'block_{name}_{b}_{r}.json').write_text(json.dumps(proof))
    dem=c.detector_error_model()
    H,L,bp=decoder(dem)
    sampler=c.compile_detector_sampler(seed=seed)
    bad=osd=shots=0
    detail=[]
    while shots<COUNT:
        step=min(64,COUNT-shots)
        det,obs=sampler.sample(step*copies,separate_observables=True)
        fail=[]
        for row,expect in zip(det,obs):
            estimate=bp.decode(row.astype(np.uint8))
            assert np.array_equal((H@estimate)&1,row)
            osd+=int(not bp.converge)
            fail.append(int(np.any(((L@estimate)&1)!=expect)))
        failures=np.array(fail).reshape(step,copies)
        bad+=int(failures.any(1).sum())
        detail+=np.packbits(failures,axis=1,bitorder='little').tobytes().hex().split()
        shots+=step
        (OUT/'runs'/f'progress_{name}_{b}_{r}.log').write_text(f'{shots} {bad} {time.monotonic()-t}\n')
    return dict(code=name,basis=b,packets=COUNT,logical=12,p=P,rounds=r,seed=seed,copies=copies,
                qubits=copies*q,failures=bad,p_block=bad/COUNT,upper95_simultaneous=upper(bad),
                target=TARGET,clears=upper(bad)<TARGET,osd=osd,fail_bits_hex=''.join(detail),
                seconds=time.monotonic()-t)
def prior():
    doc=json.load(open(OUT/'runs/prior288.json'));doc['schema']='cssdist.code.v1'
    for s in 'xz':
        result=rust(doc,s,'prior288_verify')
        assert result['witness_verified'] and result['exact_distance']==20 and result['k']==4
        (OUT/'runs'/f'prior288_{s}.json').write_text(json.dumps(result))
if __name__=='__main__':
    start=time.monotonic();prior()
    jobs=[(a,b,r,13061801+i) for i,(r,a,b) in enumerate((r,a,b) for r in [1,20] for a in COPIES for b in 'XZ')]
    with get_context('fork').Pool(6) as pool,open(OUT/'matched12.jsonl','w') as out:
        for row in pool.imap_unordered(measure,jobs):
            print(json.dumps(row),file=out,flush=True)
            print(row['code'],row['basis'],row['rounds'],row['failures'],row['upper95_simultaneous'],row['seconds'],flush=True)
    print('seconds',time.monotonic()-start)
