"""Pilot to measure seconds per Stim memory shot and OSD fallback load."""
from bench import *
import os,resource
def check(job):
 name,flag,b,p=job;d=int(name.split('_')[-1]);t=time.monotonic()
 if name.startswith('rot'):c=surface(d,b,p,'standard',d)
 else:
    doc=json.load(open('results/'+name+'.json'));x,z,s=make(doc,flagged=flag)
    c,_=memory(x,z,s,b,rounds=d,p=p,model='standard')
 dem=c.detector_error_model()
 H,L,bp=decoder(dem);build=time.monotonic()-t
 seed=9286762+sum((i+1)*ord(v) for i,v in enumerate(str(job)))
 k=16
 det,obs=c.compile_detector_sampler(seed=seed).sample(k,separate_observables=True)
 ts=[];bad=[];osds=[];it=[]
 for data,expected in zip(det,obs):
    t=time.monotonic();out=bp.decode(data.astype(np.uint8));ts.append(time.monotonic()-t)
    assert np.array_equal(H@out%2,data);bad.append(int(np.any(L@out%2!=expected)));osds.append(int(not bp.converge));it.append(bp.iter)
 return dict(job=job,seed=seed,build=build,size=H.shape,nnz=H.nnz,seconds=ts,iterations=it,failures=bad,osd=osds,memory=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
if __name__=='__main__':
 jobs=[(n,f,b,p) for n,f in [('clp_360_8_18',True),('clp_360_8_18',False),('rot_18',False),('ibm_144_12_12',False)] for b in 'XZ' for p in [.0008,.005]]
 with get_context('fork').Pool(4) as pool,open(os.environ['XIPER_RUN_OUT']+'/pilot.jsonl','w') as out:
    for r in pool.imap_unordered(check,jobs):
        print(r['job'],r['size'],r['build'],np.mean(r['seconds']),sum(r['failures']),sum(r['osd']),flush=True)
        print(json.dumps(r),file=out,flush=True)
