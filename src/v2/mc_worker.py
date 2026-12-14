"""One point holds a balanced set of independent (circuit,basis,channel,p) cells.
Each trial is a full d-cycle Stim memory. No DEM sampling or postselection.
"""
import os,json,base64,zlib,hashlib,sys,re,time,math,platform
from zipfile import ZipFile
from functools import lru_cache
from multiprocessing import get_context
from pathlib import Path
from importlib.metadata import version
import numpy as np
import stim
from bench import surface
from circuits import make
from schedules import build
from decoder_fast import matrices,pack,decode
@lru_cache(None)
def example(name,kind):
    a=json.load(open('/tmp/examples.json'))[name]
    if 'archive' in a:
        with ZipFile('benchmarks/challenge-codes.zip') as f:d=json.loads(f.read('codes/'+a['archive']+'.json'))
        doc=dict(n=d['n'],hx=d['checks']['X'],hz=d['checks']['Z'])
    elif 'file' in a:doc=json.load(open('results/'+a['file']+'.json'))
    elif 'cycle' in a:
        q=a['cycle'];L=q['L'];r=q['a']*L;c=q['b']*L
        x=[[] for _ in range(r)];z=[[] for _ in range(c)]
        for i,j,t in q['edges']:
            for k in range(L):
                u=i*L+(k+t)%L;v=j*L+k;x[u].append(v);z[v].append(c+u)
        for i in range(r):x[i].extend([c+i,c+(i//L)*L+(i-1)%L])
        for i in range(c):z[i].extend([i,(i//L)*L+(i+1)%L])
        doc=dict(n=c+r,hx=x,hz=z)
    else:doc=a['doc']
    x,z,s=make(doc,flagged=kind=='flag')
    assert hashlib.sha256(x.tobytes()+z.tobytes()).hexdigest()==a['hash']
    if kind=='bare':
        for key,j in zip('XZ',a['choice']):
            for b in (0,1):
                g=s['gates'][key,b]
                if len(g)==3:g.insert(2 if b==0 else 0,g.pop(j))
        if 'matching' in a:
            from schedules import choose_cubic_matching
            for k in 'XZ':choose_cubic_matching(x,z,s,k,a['matching'][k])
    return x,z,s
def circuit(job):
    name,kind,b,model,p,d=job[:6]
    if kind=='rot':return surface(d,b,p,model,d)
    return build(*example(name,kind),b,d,p,model,kind)[0]
def outcome_bits(v):return base64.b64encode(np.packbits(v,bitorder='little')).decode()
def shape(dem):
    return hashlib.sha256(re.sub(rb'error\([^()]*\)',b'E',str(dem).encode())).hexdigest()
def worker(job):
    name,kind,b,model,p,d,shots,seed=job
    t=time.monotonic();c=circuit(job);dem=c.detector_error_model();mats=matrices(dem)
    checksum=hashlib.sha256(str(c).encode()).hexdigest()
    numbers=shape(dem)
    sampler=c.compile_detector_sampler(seed=seed)
    batch=256;fails=[];dur=np.zeros(2);fb=0;bp_iter=0
    start=time.monotonic()
    for i in range(0,shots,batch):
        n=min(batch,shots-i)
        det,obs=sampler.sample(n,separate_observables=True)
        pred,it,prefix,s,corr=decode(mats,det)
        dur+=s;fb+=int((it==0).sum());bp_iter+=int(it.sum())
        fails.append(pred!=pack(obs))
    bad=np.concatenate(fails)
    return dict(code=name,schedule=kind,basis=b,model=model,p=p,rounds=d,seed=seed,shots=shots,batch=batch,
        failures=int(bad.sum()),failure_le=outcome_bits(bad),osd=fb,bp_iter=bp_iter,columns=dem.num_errors,
        detectors=c.num_detectors,ticks=c.num_ticks,stim_sha256=checksum,structure=numbers,seconds=time.monotonic()-t,
        build_s=start-t,bp_cpu=dur[0],osd_cpu=dur[1])
if __name__=='__main__':
    d=Path(os.environ['XIPER_RUN_OUT'])
    ident,rows=json.loads(zlib.decompress(base64.b64decode(os.environ['XIPER_POINT'])))
    md={v:version(v) for v in ('stim','numpy','scipy','ldpc')}
    md.update(python=platform.python_version(),arch=platform.machine(),point=ident,source=hashlib.sha256(Path('/tmp/packed_bp.c').read_bytes()).hexdigest())
    print(json.dumps(md))
    with open(d/'env.jsonl','w') as f:print(json.dumps(md),file=f)
    t=time.monotonic()
    with get_context('fork').Pool(4) as pool,open(d/'outcomes.jsonl','w') as out:
        for v in pool.imap_unordered(worker,rows):
            print(json.dumps(v,separators=(',',':')),file=out,flush=True)
            print(*[v[k] for k in ('code','schedule','basis','model','p','shots','failures','seconds')],flush=True)
    print('complete',len(rows),time.monotonic()-t,flush=True)
