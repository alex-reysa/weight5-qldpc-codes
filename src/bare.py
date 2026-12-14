"""Cost of removing flags. Exact single-cycle circuit distance by hook extension."""
import numpy as np,json,sys,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from circuits import bits,events,memory,make
from artifacts import OUT,NAMES,construct
from refine import sparse
from squares import rust

def extension(s,c,stab,key):
    # Each dangerous ancilla Pauli can propagate to a suffix. A simultaneous
    # data fault on the same CNOT moves its endpoint by at most one site.
    # Complement by the full stabilizer to keep extension rows short.
    n=c.shape[1];order={a:[] for a in s['anc'][key]}
    for phase in (0,1):
        for pairs in s['gates'][key,phase]:
            for a,b in zip(pairs[::2],pairs[1::2]):
                i,q=(a,b) if key=='X' else (b,a)
                order[i].append(q)
    hooks=set()
    for j,qs in enumerate(order.values()):
        assert sorted(qs)==stab[j].nonzero()[0].tolist()
        for k in range(2,len(qs)-1):
            hooks.add(tuple(sorted(qs[:k] if k<=len(qs)//2 else qs[k:])))
    h=np.zeros((len(hooks),n),np.uint8)
    for j,v in enumerate(sorted(hooks)):h[j,list(v)]=1
    ce=np.column_stack((c,c@h.T%2))
    se=np.block([[stab,np.zeros((len(stab),len(h)),np.uint8)],[h,np.eye(len(h),dtype=np.uint8)]])
    return ce,se,h

def prove(circ,info,c,stab,s,key,name,solver=rust):
    ce,se,h=extension(s,c,stab,key)
    he,hz=(se,ce) if key=='X' else (ce,se)
    doc=dict(schema='cssdist.code.v1',name=name,n=ce.shape[1],hx=sparse(he),hz=sparse(hz))
    res=solver(doc,key.lower(),name)
    assert res['witness_verified']
    dist=res['exact_distance']
    logic=info['logical']
    le=np.column_stack((logic,logic@h.T%2))
    m=len(c);te=np.vstack([ce,le]);cols=[bits(col.nonzero()[0]) for col in te.T]
    sig=set(cols)|{0};actual={};blocks=info['blocks'];rows={d:i for layer in blocks for i,d in enumerate(layer)}
    dem=circ.detector_error_model()
    for idx,(ds,ls,_) in enumerate(events(dem)):
        val=bits(rows[d] for d in ds)^(bits(ls)<<m)
        assert val in sig
        actual[bits(ds),bits(ls)]=idx
    w=res['witness']
    assert len(w)==dist and not np.any(ce[:,w].sum(1)%2) and np.any(le[:,w].sum(1)%2)
    for b in blocks:
        chosen=[actual.get((bits(b[j] for j in ce[:,i].nonzero()[0]),cols[i]>>m)) for i in w]
        if None not in chosen:break
    assert None not in chosen and len(set(chosen))==dist
    return dict(distance=dist,extended_n=len(cols),hook_witness=w,fault_witness=chosen,events=len(actual))

def run(f):
    start=time.monotonic()
    doc=json.load(open(OUT/(NAMES[f]+'.json')))
    x,z,pos=construct(doc['spec'])
    left=pos[:,0]==0 if pos is not None else None
    x,z,s=make(doc,left,False);out={}
    for basis,c,stab,key in [('Z',z,x,'X'),('X',x,z,'Z')]:
        circ,info=memory(x,z,s,basis)
        name=f'bare_{f}_{basis}'
        r=prove(circ,info,c,stab,s,key,name)
        circ.to_file(str(OUT/'circuits'/(name+'.stim')))
        out[basis]=r
        print(f,basis,s['total'],s['depth'],r['distance'],time.monotonic()-start,flush=True)
    (OUT/'runs'/('bare_'+f+'.json')).write_text(json.dumps(dict(memory=out,cx=s['depth'],qubits=s['total'])))

if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=3) as p:
        list(p.map(run,sys.argv[1:] or ['groups5_0']))
