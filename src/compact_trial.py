"""Separate small-host trial with four additional cells. Reuse pre-existing references."""
import json,time
import numpy as np
import lift_trials as lt
from scipy.stats import beta
from artifacts import OUT
from multiprocessing import get_context
TASKS=[('lift400',16,b,r) for b in 'XZ' for r in [1,16]]
def configure():
    lt.SETS[16]['lift400']=1
    if len(lt.JOBS)==24:lt.JOBS.extend(TASKS)
    assert lt.JOBS[24:]==TASKS

def check():
    configure()
    records=list(map(json.loads,open(OUT/'matched8small.jsonl')))
    assert len(records)==len(TASKS)
    remaining=set(TASKS)
    for row in records:
        job=name,d,b,r=tuple(row[k] for k in ('code','d_circ','basis','rounds'))
        remaining.remove(job)
        assert row['seed']==8002553+lt.JOBS.index(job)
        n=row['packets']
        assert n==1024 and row['copies']==1 and row['model']=='standard' and row['p']==.001
        assert row['target']==.01 and row['logical']==8 and 0<=row['osd']<=n
        bits=np.frombuffer(bytes.fromhex(row['fail_bits_hex']),dtype=np.uint8)
        assert len(bits)==n and int(bits.max())<=1
        bad=int(bits.sum());limit=float(beta.ppf(1-.05/28,bad+1,n-bad)) if bad<n else 1.
        assert row['failures']==bad and row['p_block']==bad/n
        assert abs(row['upper95_simultaneous']-limit)<1e-13 and row['clears']==(limit<.01)
        c,q,proof=lt.circuit(job)
        assert c.num_observables==8 and q==row['qubits'] and proof==row['proof']
    assert not remaining
    print('Verified four additional small-group trial cells and fault witnesses.',flush=True)
if __name__=='__main__':
    t=time.monotonic()
    configure()
    with get_context('fork').Pool(4) as pool,open(OUT/'matched8small.jsonl','w') as out:
        for row in pool.imap_unordered(lt.measure,TASKS):
            print(json.dumps(row),file=out,flush=True)
            print(*(row[k] for k in ['code','basis','rounds','qubits','failures','upper95_simultaneous','seconds']),flush=True)
    print('seconds',time.monotonic()-t)
