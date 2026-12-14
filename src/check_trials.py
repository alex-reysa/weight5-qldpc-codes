"""Check the stored individual patch outcomes and reconstruct all matched circuits."""
import json, numpy as np
from artifacts import OUT,NAMES
from pathlib import Path
from scipy.stats import beta
from circuits import certify_dem,memory
from bench import instance,surface
from tiles import base,build
from refine import sparse
import planar_trial as pt
import matched as mt

def read(name):
    return json.loads((OUT/'runs'/(name+'.json')).read_text())

def controls():
    for name,d in [('prior288',20),('B4',13),('square13',14),('square14',16),('square15',18),
                   ('square16',19),('check492X',19)]:
        doc=read(name)
        if name in ('prior288','check492X'):
            original=read('reference-'+('288-4-20' if name=='prior288' else '492-18-19'))
            assert all(doc['h'+a.lower()]==original['checks'][a] for a in 'XZ')
        else:
            l=int((doc['n']//2)**.5)
            x,z,_=build(base('B4',l,l))
            assert doc['hx']==sparse(x) and doc['hz']==sparse(z)
        k=4 if name=='prior288' else 18
        assert all(len(doc['witnesses'][a][0])==d for a in 'XZ')
        yield dict(**doc,k=k,symmetry_generators=[],distances={'X':d,'Z':d})

def check_trials():
    for key,name in NAMES.items():
        a=read(key);b=json.loads((OUT/(name+'.json')).read_text())
        assert all(a[k]==b[k] for k in ('n','hx','hz','witnesses'))
        x,z,s=instance(key)
        assert s['total']==b['circuit']['qubits']
    for k in [12,18]:
        records=list(map(json.loads,open(OUT/f'matched{k}.jsonl')))
        jobs=([(a,b,r) for r in [1,20] for a in mt.COPIES for b in 'XZ'] if k==12
              else [(a,b,1) for a,_,b in pt.JOBS])
        assert len(records)==len(jobs)==(12 if k==12 else 32)
        remaining=set(jobs)
        for v in records:
            a,b,r=[v[key] for key in ('code','basis','rounds')];remaining.remove((a,b,r))
            assert v['seed']==(13061801 if k==12 else 714566200)+jobs.index((a,b,r))
            n=v['packets'];m=v['copies']
            assert n==(1024 if k==12 else 1536) and v['logical']==k and v['p']==.001
            assert v['target']==.01 and 0<=v['osd']<=n*m
            raw=np.frombuffer(bytes.fromhex(v['fail_bits_hex']),dtype='u1').reshape(n,(m+7)//8)
            outcomes=np.unpackbits(raw,axis=1,bitorder='little')
            assert not outcomes[:,m:].any()
            f=int(np.count_nonzero(outcomes[:,:m].any(1)))
            lim=float(beta.ppf(1-.05/len(records),f+1,n-f)) if f<n else 1.
            assert v['failures']==f and v['p_block']==f/n and abs(v['upper95_simultaneous']-lim)<1e-13
            assert v['clears']==(lim<v['target'])
            if k==12:
                assert m==mt.COPIES[a]
                if a=='rot20':
                    c=surface(20,b,.001,'standard',r)
                    assert len(c.shortest_graphlike_error())==20 and v['qubits']==m*799
                else:
                    key='groups5_0' if a=='clp360' else a
                    x,z,s=instance(key);c,info=memory(x,z,s,b,r)
                    check,stab,opp=(x,z,'Z') if b=='X' else (z,x,'X')
                    proof=certify_dem(c,info,check,stab,read(key)['witnesses'][opp][0])
                    assert v['qubits']==m*s['total'] and proof['d_circ']==20
                    assert proof==read(f'block_{a}_{b}_{r}')
            else:
                assert v['model']=='si1000' and v['d_circ']==pt.JOBS[jobs.index((a,b,r))][1]
                c,copies,total,depth,proof=pt.circuit(a,v['d_circ'],b)
                assert (m,v['qubits'],v['depth'],v['proof'])==(copies,total,depth,proof)
            assert m*c.num_observables==k
        assert not remaining
        print('Verified all',len(jobs),'matched',k,'logical trial cells and circuit witnesses.',flush=True)
if __name__=='__main__':
    list(controls())
    check_trials()

def check_lifts(solve):
    import lift_trials as lt
    for n,d in [(192,16),(240,18)]:
        doc=lt.original(n,d)
        assert read('prior'+str(n))==doc
        solve(dict(**doc,k=4,distances={'X':d,'Z':d},symmetry_generators=[]))
    records=list(map(json.loads,open(OUT/'matched8.jsonl')))
    assert len(records)==len(lt.JOBS)==24
    remaining=set(lt.JOBS)
    for row in records:
        job=tuple(row[key] for key in ('code','d_circ','basis','rounds'))
        remaining.remove(job)
        name,d,b,r=job
        assert row['seed']==8002553+lt.JOBS.index(job)
        n=row['packets'];m=row['copies']
        assert n==1024 and m==lt.SETS[d][name] and row['model']=='standard' and row['p']==.001
        assert row['target']==.01 and row['logical']==8 and 0<=row['osd']<=n*m
        bits=np.unpackbits(np.frombuffer(bytes.fromhex(row['fail_bits_hex']),dtype='u1').reshape(n,1),axis=1,bitorder='little')
        assert not bits[:,m:].any()
        bad=int(np.count_nonzero(bits[:,:m].any(1)))
        limit=float(beta.ppf(1-.05/len(records),bad+1,n-bad)) if bad<n else 1.
        assert row['failures']==bad and row['p_block']==bad/n
        assert abs(row['upper95_simultaneous']-limit)<1e-13 and row['clears']==(limit<.01)
        c,q,proof=lt.circuit(job)
        assert c.num_observables*m==8 and q==row['qubits'] and proof==row['proof']
    assert not remaining
    print('Verified all 24 eight-logical trial cells, both reference codes and fault witnesses.',flush=True)
