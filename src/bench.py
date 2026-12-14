"""Stim circuit noise, sector BP-OSD-0, matched independent surface patches."""
import json,time,sys,math
from pathlib import Path
from functools import lru_cache
from multiprocessing import get_context
import numpy as np
import stim,ldpc
from scipy.sparse import csc_matrix
from circuits import bulk
from circuits import make,memory,events
from tiles import build

def surface(d,basis,p,model,rounds=1):
    # Use Stim's hook-oriented four-CX layout, with native X prep/readout
    # and the same gate, idle, reset and measurement channels as the CSS run.
    template=stim.Circuit.generated('surface_code:rotated_memory_'+basis.lower(),distance=d,rounds=1)
    cx=[];xa=[];allq=[];logical=None
    for op in template:
        v=[u.value for u in op.targets_copy()]
        if op.name=='QUBIT_COORDS':allq+=v
        elif op.name=='H':xa=v
        elif op.name=='CX':cx.append(v)
        elif op.name=='MR':anc=v
        elif op.name in ('M','MX'):data=v
        elif op.name=='OBSERVABLE_INCLUDE':logical=v
    za=sorted(set(anc)-set(xa));checks=xa if basis=='X' else za
    assert len(cx)==4 and len(allq)==2*d*d-1
    neighbors={a:[] for a in anc}
    for layer in cx:
        for u,v in zip(layer[::2],layer[1::2]):
            if u in neighbors:neighbors[u].append(v)
            else:neighbors[v].append(u)
    si=model=='si1000';prep=2*p if si else p;read=5*p if si else p;idle=p/10 if si else p
    c=stim.Circuit();qset=set(allq)
    def tick(qs,mr=False):
        rest=sorted(qset-set(qs))
        if rest:
            bulk(c,'DEPOLARIZE1',rest,idle)
            if si and mr:bulk(c,'DEPOLARIZE1',rest,2*p)
        c.append('TICK')
    def reset(qs,x):
        bulk(c,'RX' if x else 'R',qs);bulk(c,'Z_ERROR' if x else 'X_ERROR',qs,prep)
    def readout(qs,x):
        bulk(c,'Z_ERROR' if x else 'X_ERROR',qs,read);bulk(c,'MX' if x else 'M',qs)
    reset(data,basis=='X');tick(data,True)
    idx={q:i-len(anc) for i,q in enumerate(xa+za)}
    for r in range(rounds):
        reset(xa,True);reset(za,False);tick(anc,True)
        for layer in cx:
            bulk(c,'CX',layer);bulk(c,'DEPOLARIZE2',layer,p);tick(layer)
        readout(xa,True);readout(za,False);tick(anc,True)
        for a in checks:
            c.append('DETECTOR',[stim.target_rec(idx[a])]+([stim.target_rec(idx[a]-len(anc))] if r else []))
    readout(data,basis=='X')
    di={q:i-len(data) for i,q in enumerate(data)}
    for a in checks:
        c.append('DETECTOR',[stim.target_rec(idx[a]-len(data))]+[stim.target_rec(di[u]) for u in neighbors[a]])
    c.append('OBSERVABLE_INCLUDE',[stim.target_rec(i) for i in logical],0)
    return c

def decoder(dem):
    d=[];f=[];o=[];g=[];p=[]
    for j,(ds,ls,pr) in enumerate(events(dem)):
        p.append(pr);d+=ds;f+=[j]*len(ds);o+=ls;g+=[j]*len(ls)
    def sparse(rows,cols,h):
        return csc_matrix((np.ones(len(rows),np.uint8),(rows,cols)),shape=(h,len(p)))
    H=sparse(d,f,dem.num_detectors);L=sparse(o,g,dem.num_observables)
    bp=ldpc.BpOsdDecoder(H,error_channel=p,max_iter=30,bp_method='minimum_sum',ms_scaling_factor=.8,
                         schedule='parallel',omp_thread_count=1,osd_method='OSD_0',osd_order=0)
    return H,L,bp

def sample(c,shots,seed):
    dem=c.detector_error_model()
    H,L,bp=decoder(dem)
    sampler=c.compile_detector_sampler(seed=seed)
    det,obs=sampler.sample(shots,separate_observables=True)
    bad=osd=0;cache={}
    for row,expect in zip(det,obs):
        key=row.tobytes()
        if key not in cache:
            estimate=bp.decode(row.astype(np.uint8))
            assert np.array_equal((H@estimate)&1,row)
            cache[key]=((L@estimate)&1,not bp.converge)
        pred,used=cache[key];osd+=int(used)
        bad+=int(np.any(pred!=expect))
    return bad,osd

def interval(k,n):
    z=1.95996398454;u=k/n;t=1+z*z/n;v=(u+z*z/(2*n))/t
    a=z*math.sqrt(u*(1-u)/n+z*z/(4*n*n))/t
    return [max(0,v-a),min(1,v+a)]

@lru_cache(None)
def instance(f):
    doc=json.load(open('results/runs/'+f+'.json'))
    left=build(json.load(open('results/runs/'+f+'.spec')))[2][:,0]==0 if f.startswith('clean') else None
    return make(doc,left)

def trial(job):
    name,basis,model,p,shots,seed,rounds=job;t=time.monotonic()
    if name.startswith('rot'):
        d=int(name[3:]);c=surface(d,basis,p,model,rounds)
        assert len(c.shortest_graphlike_error())==d
    else:
        x,z,s=instance(name)
        c,_=memory(x,z,s,basis,rounds=rounds,p=p,model=model)
    t1=time.monotonic()
    err,osd=sample(c,shots,seed)
    return dict(code=name,basis=basis,model=model,p=p,shots=shots,rounds=rounds,seed=seed,failures=err,
                osd=osd,p_block=err/shots,wilson95=interval(err,shots),build_s=t1-t,seconds=time.monotonic()-t)

if __name__=='__main__':
    jobs=[]
    names=sys.argv[3:]
    for name in names:
        for b in 'ZX':
            for model,ps in [('standard',[.001,.002,.003,.005]),('si1000',[.0006,.0008,.001,.002,.003,.005])]:
                if model=='si1000' and name in ['bb72','bb144','groups5_0','rot20','lift400','lift8_13','lift9_128','prior192','prior240']:continue
                for p in ps:
                    shots=int(sys.argv[1])*(4 if name.startswith('rot') else 1)
                    jobs.append((name,b,model,p,shots,182335+len(jobs),1))
    t=time.monotonic()
    with get_context('fork').Pool(9) as pool,open(sys.argv[2],'w') as out:
        for row in pool.imap_unordered(trial,jobs):
            print(json.dumps(row),file=out,flush=True)
            print(row['code'],row['basis'],row['model'],row['p'],row['failures'],row['shots'],row['seconds'],flush=True)
    print('seconds',time.monotonic()-t)
