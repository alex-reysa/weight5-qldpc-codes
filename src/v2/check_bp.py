from bench import *
import os
from decoder_fast import *
def go(task):
    n,flag,p,seed=task;b='X';d=int(n.split('_')[-1])
    if n.startswith('rot'):c=surface(d,b,p,'standard',d)
    else:
        x,z,s=make(json.load(open('results/'+n+'.json')),flagged=flag)
        c,_=memory(x,z,s,b,rounds=d,p=p,model='standard')
    dem=c.detector_error_model();mats=matrices(dem);H,L,bp=decoder(dem)
    N=128
    det,obs=c.compile_detector_sampler(seed=seed).sample(N,separate_observables=True)
    pred,it,pref,dur,corr=decode(mats,det)
    assert np.array_equal(H@corr.T%2,det.T)
    assert np.array_equal(pack((L@corr.T%2).T),pred)
    y=pack(obs);k=24
    t=time.monotonic();v=[];w=[];g=[]
    for j,r in enumerate(det[:k]):
        e=bp.decode(r.astype(np.uint8))
        assert np.array_equal(H@e%2,r)
        w.append(int(np.array_equal(e,corr[j])));g.append(int(bp.converge))
        v.append(int(pack((L@e%2)[None,:])[0]))
    out=dict(name=n,flag=flag,basis=b,p=p,seed=seed,shots=N,k=k,ref_s=time.monotonic()-t,
        reference=v,exact=w,ref_converged=g,iters=it.tolist(),bp_s=dur[0],osd_s=dur[1],prefix=pref.tolist(),
        truth=y.tolist(),decoded=pred.tolist(),mismatches=int((pred[:k]!=v).sum()),fast_errors=int((pred!=y).sum()))
    print(task,dur/N,np.mean(pref),sum(w),out['mismatches'],out['fast_errors'],flush=True)
    return out
if __name__=='__main__':
    tasks=[(n,f,p,762931+937*j+int(1e6*p)) for j,(n,f) in enumerate([('clp_360_8_18',True),('clp_360_8_18',False),('rot_18',False),('ibm_144_12_12',False)]) for p in [.0008,.003,.005]]
    with get_context('fork').Pool(4) as pool,open(os.environ['XIPER_RUN_OUT']+'/matched.jsonl','w') as out:
        for r in pool.imap_unordered(go,tasks):print(json.dumps(r),file=out,flush=True)
