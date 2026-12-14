"""Paired decoder contrasts. All four see exactly the same syndrome and labels."""
from mc_worker import *
import ctypes as ct
def paired(mats,x,iterations=30):
    H,O,p=mats;m,n=H.shape
    dll=ct.CDLL('/tmp/cs.so')
    dll.decode_cs.argtypes=[ct.c_int]*4+[ct.c_double]+[ct.c_void_p]*8
    a=np.ascontiguousarray(x,dtype=np.uint8)
    assert a.shape[1]==m and len(a)%dll.lanes()==0 and H.indices.dtype==H.indptr.dtype==np.int32
    corr=np.empty((4,len(a),n),np.uint8);iters=np.empty(len(a),np.uint8)
    pref=np.empty(len(a),np.int32);dur=np.empty(2,np.float64)
    e=dll.decode_cs(m,n,len(a),iterations,.8,*(r.ctypes.data for r in [H.indices,H.indptr,p,a,corr,iters,pref,dur]))
    assert e==0
    pred=np.array([[np.bitwise_xor.reduce(O[w.nonzero()[0]]) for w in row] for row in corr],np.uint64)
    return pred,iters,dur,corr
def refcheck(mats,x):
    import ldpc
    H,O,p=mats
    # Deliberately force postprocessing with just two BP iterations.
    a=paired(mats,x,2);q=a[-1]
    result={}
    for j,order in enumerate([0,2,3,4]):
        bp=ldpc.BpOsdDecoder(H,error_channel=p.tolist(),max_iter=2,bp_method='minimum_sum',ms_scaling_factor=.8,
                         schedule='parallel',omp_thread_count=1,osd_method='OSD_CS' if order else 'OSD_0',osd_order=order)
        eq=[];le=[];score=[];weights=np.log(1./p)
        for i,row in enumerate(x):
            e=bp.decode(row.astype(np.uint8))
            assert np.array_equal(H@e%2,row) and np.array_equal(H@q[j,i]%2,row)
            eq.append(int(np.array_equal(e,q[j,i])))
            le.append(int(np.bitwise_xor.reduce(O[e.nonzero()[0]])==a[0][j,i]))
            score.append(int(abs(weights@e-weights@q[j,i])<1e-7))
        result[order]=[sum(eq),sum(le),sum(score),int((a[1]==0).sum())]
    return result
def run_pair(job):
    n,s,b,m,p,d,N,seed=job
    t=time.monotonic();c=circuit(job);dem=c.detector_error_model();mats=matrices(dem)
    sampler=c.compile_detector_sampler(seed=seed);batch=128;fails=[];dur=np.zeros(2);fallback=0;ref={}
    for i in range(0,N,batch):
        det,obs=sampler.sample(min(batch,N-i),separate_observables=True)
        pred,it,timing,corr=paired(mats,det)
        if d<=7:ref=refcheck(mats,det)
        fails.append(pred!=pack(obs)[None,:]);fallback+=int((it==0).sum());dur+=timing
    y=np.concatenate(fails,axis=1)
    return dict(code=n,schedule=s,basis=b,model=m,p=p,rounds=d,shots=N,seed=seed,batch=batch,
        orders=[0,2,3,4],failures=y.sum(1).tolist(),failure_le=[outcome_bits(v) for v in y],osd=fallback,
        structure=shape(dem),stim_sha256=hashlib.sha256(str(c).encode()).hexdigest(),ref=ref,
        bp_cpu=dur[0],osd_cpu=dur[1],seconds=time.monotonic()-t)
if __name__=='__main__':
    d=Path(os.environ['XIPER_RUN_OUT'])
    ident,rows=json.loads(zlib.decompress(base64.b64decode(os.environ['XIPER_POINT'])))
    md={v:version(v) for v in ('stim','numpy','scipy','ldpc')}
    md.update(python=platform.python_version(),arch=platform.machine(),point=ident,source=hashlib.sha256(Path('/tmp/cs.c').read_bytes()).hexdigest())
    with open(d/'env.jsonl','w') as f:print(json.dumps(md),file=f)
    with get_context('fork').Pool(4) as pool,open(d/'outcomes.jsonl','w') as out:
        for v in pool.imap_unordered(run_pair,rows):
            print(json.dumps(v,separators=(',',':')),file=out,flush=True)
            print(*[v[k] for k in ('code','schedule','basis','model','p','shots','failures','seconds','ref')],flush=True)
