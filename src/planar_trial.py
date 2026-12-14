"""One-cycle, direct-CX SI1000 matched packets. Fixed design, independent of the sweeps."""
from bench import *
from artifacts import OUT
from scipy.stats import beta
from circuits import certify_dem
from flagsearch import find

N=1536
P=.001
TARGET=.01
SETS={13:('clean12','B4','rot13'),14:('clean13','square13','rot14'),
      16:('clean14','square14','rot16'),18:('clean15','square15','rot18'),
      19:('clean20','square16','check492X','rot19')}
JOBS=[(name,d,b) for d,e in SETS.items() for name in e for b in 'XZ']
def upper(bad):
    return float(beta.ppf(1-.05/len(JOBS),bad+1,N-bad)) if bad<N else 1.
def circuit(name,d,b):
    if name.startswith('rot'):
        c=surface(d,b,P,'si1000',1)
        assert len(c.shortest_graphlike_error())==d
        return c,18,18*(2*d*d-1),4,None
    x,z,sch=instance(name)
    doc=json.load(open(OUT/'runs'/(name+'.json')))
    c,info=memory(x,z,sch,b,1,P,'si1000')
    check,stab,key=(x,z,'Z') if b=='X' else (z,x,'X')
    proof=certify_dem(c,info,check,stab,doc['witnesses'][key][0])
    assert c.num_observables==18 and proof['d_circ']==d
    return c,1,sch['total'],sch['depth'],proof

def measure(job):
    t=time.monotonic()
    name,d,b=job
    seed=714566200+JOBS.index(job)
    c,copies,q,depth,proof=circuit(*job)
    H,L,bp=decoder(c.detector_error_model())
    sampler=c.compile_detector_sampler(seed=seed)
    bad=osd=0;detail=[]
    for _ in range(N//64):
        det,obs=sampler.sample(64*copies,separate_observables=True)
        fail=[]
        for row,expect in zip(det,obs):
            estimate=bp.decode(row.astype(np.uint8))
            assert np.array_equal((H@estimate)&1,row)
            osd+=int(not bp.converge)
            fail.append(int(np.any(((L@estimate)&1)!=expect)))
        failures=np.array(fail).reshape(64,copies)
        bad+=int(failures.any(1).sum())
        detail.append(np.packbits(failures,axis=1,bitorder='little').tobytes().hex())
    return dict(code=name,basis=b,packets=N,logical=18,p=P,rounds=1,seed=seed,copies=copies,model='si1000',
                d_circ=d,proof=proof,qubits=q,depth=depth,failures=bad,p_block=bad/N,
                upper95_simultaneous=upper(bad),target=TARGET,clears=upper(bad)<TARGET,osd=osd,
                fail_bits_hex=''.join(detail),seconds=time.monotonic()-t)
if __name__=='__main__':
    t=time.monotonic()
    for i in range(4,9):find(i)
    assert N%64==0
    with get_context('fork').Pool(8) as pool,open(OUT/'matched18.jsonl','w') as out:
        for row in pool.imap_unordered(measure,JOBS[::-1]):
            print(json.dumps(row),file=out,flush=True)
            print(*(row[k] for k in ['code','basis','qubits','depth','failures','upper95_simultaneous','seconds']),flush=True)
    print('seconds',time.monotonic()-t)
