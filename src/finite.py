"""Finite one-cycle block failure relative to the two-qubit error probability."""
import stress
from artifacts import OUT
from scipy.stats import beta
from bench import interval
import numpy as np,json,time,csv
from multiprocessing import get_context
LOW=.003
FAMILIES=['lift8_13','lift9_128']
N=4096
JOBS=[j for j in stress.JOBS if j[0] in FAMILIES]
def run(job):return stress.trial(job,LOW,3886019)
def limits(write=False):
    records=list(map(json.loads,open(OUT/'finite8.jsonl')))
    assert len(records)==4
    records.extend(r for r in map(json.loads,open(OUT/'stress8.jsonl')) if r['code'] in FAMILIES)
    assert len(records)==8
    expected={(name,b,p) for name in FAMILIES for b in 'XZ' for p in [LOW,.005]}
    out=[]
    for row in sorted(records,key=lambda r:(r['code'],r['basis'],r['p'])):
        job=name,d,b,r=tuple(row[k] for k in ('code','d_circ','basis','rounds'))
        p=row['p'];expected.remove((name,b,p))
        assert job in JOBS and row['seed']==(3886019 if p==LOW else 24817041)+stress.JOBS.index(job)
        assert row['packets']==N and row['logical']==8 and row['copies']==1 and row['model']=='standard'
        v=np.frombuffer(bytes.fromhex(row['fail_bits_hex']),dtype='u1')
        assert len(v)==N and v.max()<=1
        f=int(v.sum())
        assert f==row['failures'] and row['p_block']==f/N and row['wilson95']==interval(f,N)
        alpha=.05/(2*len(records))
        lo=beta.ppf(alpha,f,N-f+1) if f else 0.
        hi=beta.ppf(1-alpha,f+1,N-f) if f<N else 1.
        out.append(dict(code=name,d=d,basis=b,p=p,failures=f,packets=N,rate=f/N,lo=lo,hi=hi,
                        vs_p='below' if hi<p else 'above' if lo>p else 'unresolved'))
    assert not expected
    path=OUT/'finite8.csv'
    if write:
        with open(path,'w',newline='') as fh:
            writer=csv.DictWriter(fh,fieldnames=list(out[0]));writer.writeheader();writer.writerows(out)
    else:
        rows=list(csv.DictReader(open(path)))
        assert len(rows)==len(out)
        for a,b in zip(out,rows):
            for k,v in a.items():
                if isinstance(v,str):assert b[k]==v
                else:assert np.isclose(float(b[k]),float(v),rtol=1e-10,atol=0)
    return out
if __name__=='__main__':
    t=time.monotonic()
    with get_context('fork').Pool(4) as pool,open(OUT/'finite8.jsonl','w') as out:
        for row in pool.imap_unordered(run,JOBS):
            print(json.dumps(row),file=out,flush=True)
            print(row['code'],row['basis'],row['failures'],flush=True)
    limits(True)
    print('seconds',time.monotonic()-t)
