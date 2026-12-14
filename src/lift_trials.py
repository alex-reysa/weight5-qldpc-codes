"""Matched eight-logical comparison against public weight-five and rotated controls."""
from bench import *
from scipy.stats import beta
from artifacts import OUT
from circuits import certify_dem
from squares import rust
from flagsearch import find

N=1024
P=.001
TARGET=.01
# Each entry is code name, copies, reference distance.
SETS={16:{'lift8_13':1,'prior192':2,'rot16':8},18:{'lift9_128':1,'prior240':2,'rot18':8}}
JOBS=[(name,d,b,r) for d,items in SETS.items() for name in items for b in 'XZ' for r in [1,d]]
def original(n,d):
    obj=json.load(open(OUT/'runs'/f'reference-{n}-4-{d}.json'))
    return dict(schema='cssdist.code.v1',name='prior'+str(n),n=n,hx=obj['checks']['X'],hz=obj['checks']['Z'],
                witnesses={a:[obj['distance'][a]['witness']] for a in 'XZ'})

def references():
    for n,d in [(192,16),(240,18)]:
        doc=original(n,d)
        for b in 'xz':
            result=rust(doc,b,doc['name'])
            assert result['k']==4 and result['exact_distance']==d and result['witness_verified']
            (OUT/'runs'/f'prior{n}_{b}.json').write_text(json.dumps(result))

def circuit(job):
    name,d,b,r=job
    copies=SETS[d][name]
    if name.startswith('rot'):
        c=surface(d,b,P,'standard',r)
        assert len(c.shortest_graphlike_error())==d
        return c,copies*(2*d*d-1),None
    doc=json.load(open(OUT/'runs'/(name+'.json')))
    x,z,s=instance(name)
    c,info=memory(x,z,s,b,r,P,'standard')
    check,stab,opp=(x,z,'Z') if b=='X' else (z,x,'X')
    proof=certify_dem(c,info,check,stab,doc['witnesses'][opp][0])
    assert c.num_observables*copies==8 and proof['d_circ']==d
    return c,s['total']*copies,proof

def measure(job):
    t=time.monotonic()
    name,d,b,r=job
    seed=8002553+JOBS.index(job)
    copies=SETS[d][name]
    c,q,proof=circuit(job)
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
    bound=float(beta.ppf(1-.05/len(JOBS),bad+1,N-bad)) if bad<N else 1.
    return dict(code=name,basis=b,packets=N,logical=8,p=P,rounds=r,seed=seed,copies=copies,model='standard',
                d_circ=d,proof=proof,qubits=q,failures=bad,p_block=bad/N,
                upper95_simultaneous=bound,target=TARGET,clears=bound<TARGET,osd=osd,
                fail_bits_hex=''.join(detail),seconds=time.monotonic()-t)
if __name__=='__main__':
    t=time.monotonic()
    references()
    for n in range(4,6):find(n)
    with get_context('fork').Pool(5) as pool,open(OUT/'matched8.jsonl','w') as out:
        for row in pool.imap_unordered(measure,JOBS):
            print(json.dumps(row),file=out,flush=True)
            print(*(row[k] for k in ['code','basis','rounds','qubits','failures','upper95_simultaneous','seconds']),flush=True)
    print('seconds',time.monotonic()-t)
