"""Separate, confirmatory one-cycle comparison after low-count screening.

Test four one-sided hypotheses (2 distances x 2 bases) only against
the prior weight-five construction. The rotated system is descriptive.
"""
import lift_trials as lt
import numpy as np, json,time,sys
from scipy.stats import fisher_exact
from multiprocessing import get_context
from pathlib import Path
from bench import interval,instance,surface,memory,decoder
from circuits import certify_dem
from artifacts import OUT
import csv
P=.005
N=4096
JOBS=[j for j in lt.JOBS if j[-1]==1]
def trial(job,p=P,seed0=24817041):
    name,d,b,r=job
    copies=lt.SETS[d][name]
    seed=seed0+JOBS.index(job)
    t=time.monotonic()
    if name.startswith('rot'):
        c=surface(d,b,p,'standard',1)
        assert len(c.shortest_graphlike_error())==d
    else:
        x,z,s=instance(name);c,info=memory(x,z,s,b,1,p,'standard')
        check,stab,opp=(x,z,'Z') if b=='X' else (z,x,'X')
        witness=json.load(open(OUT/'runs'/(name+'.json')))['witnesses'][opp][0]
        assert certify_dem(c,info,check,stab,witness)['d_circ']==d
    assert c.num_observables*copies==8
    H,L,bp=decoder(c.detector_error_model())
    sampler=c.compile_detector_sampler(seed=seed)
    outcomes=np.zeros((N,copies),np.uint8)
    osd=0
    for offset in range(0,N,128):
        det,obs=sampler.sample(128*copies,separate_observables=True)
        for j,(row,expect) in enumerate(zip(det,obs)):
            estimate=bp.decode(row.astype(np.uint8))
            assert np.array_equal((H@estimate)&1,row)
            osd+=int(not bp.converge)
            outcomes[offset+j//copies,j%copies]=np.any(((L@estimate)&1)!=expect)
    bad=int(outcomes.any(1).sum())
    return dict(code=name,basis=b,packets=N,logical=8,p=p,rounds=1,seed=seed,copies=copies,model='standard',
                d_circ=d,failures=bad,p_block=bad/N,wilson95=interval(bad,N),osd=osd,
                fail_bits_hex=np.packbits(outcomes,axis=1,bitorder='little').tobytes().hex(),seconds=time.monotonic()-t)

def compare(write=False):
    data=list(map(json.loads,open(OUT/'stress8.jsonl')))
    assert len(data)==len(JOBS)
    counts={}
    for row in data:
        job=name,d,b,r=tuple(row[k] for k in ('code','d_circ','basis','rounds'))
        assert row['seed']==24817041+JOBS.index(job)
        copies=row['copies']
        assert row['p']==P and row['packets']==N and copies==lt.SETS[d][name]
        assert row['logical']==8 and row['model']=='standard' and 0<=row['osd']<=copies*N
        a=np.frombuffer(bytes.fromhex(row['fail_bits_hex']),np.uint8)
        assert len(a)==N and int(a.max())<2**copies
        bad=int(np.count_nonzero(a))
        assert row['failures']==bad and row['p_block']==bad/N and row['wilson95']==interval(bad,N)
        counts[name,b]=bad
    table=[]
    for d,systems in lt.SETS.items():
        for b in 'XZ':
            x,y,z=[counts[f,b] for f in systems]
            pv=fisher_exact([[x,N-x],[y,N-y]],alternative='less').pvalue
            table.append(dict(distance=d,basis=b,p=P,packets=N,lift=x,reference=y,surface=z,
                              relative_risk=x/y if y else None,one_sided_p=pv,bonferroni_p=min(1.,4*pv)))
    path=OUT/'stress8.csv'
    if write:
        with open(path,'w',newline='') as fp:
            c=csv.DictWriter(fp,fieldnames=list(table[0]));c.writeheader();c.writerows(table)
    else:
        rows=list(csv.DictReader(open(path)))
        assert len(rows)==4
        for d,r in zip(table,rows):
            for k,v in d.items():
                if k=='basis':assert r[k]==v
                else:assert np.isclose(float(r[k]),float(v),rtol=1e-10,atol=0)
        # The second point of the finite block comparison reuses these packets.
        from finite import limits
        assert len(limits())==8
        print('Verified the eight simultaneous finite-size binomial intervals.',flush=True)
    return table
if __name__=='__main__':
    start=time.monotonic()
    with get_context('fork').Pool(5) as pool,open(OUT/'stress8.jsonl','w') as out:
        for row in pool.imap_unordered(trial,JOBS):
            print(json.dumps(row),file=out,flush=True)
            print(*(row[k] for k in ['code','basis','failures','seconds']),flush=True)
    print(compare(True),flush=True);print('seconds',time.monotonic()-start)
