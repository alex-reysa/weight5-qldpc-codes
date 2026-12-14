"""Additional repeated-round and short-schedule comparisons for the 360-qubit code."""
from bench import *
from circuits import certify_dem

def run(task):
    kind,rounds,basis,noise,p,shots,seed=task
    start=time.monotonic()
    if kind.startswith('rot'):
        d=int(kind[3:])
        c=surface(d,basis,p,noise,rounds)
        assert len(c.shortest_graphlike_error())==d
    else:
        doc=json.load(open('results/clp_360_6_20.json'))
        x,z,s=make(doc,flagged=(kind=='flag360'))
        c,info=memory(x,z,s,basis,rounds,p,noise)
        if kind=='flag360' and rounds>1:
            a,h,key=(x,z,'Z') if basis=='X' else (z,x,'X')
            certify_dem(c,info,a,h,doc['witnesses'][key][0])
    t=time.monotonic()
    err,osd=sample(c,shots,seed)
    return dict(code=kind,basis=basis,model=noise,p=p,rounds=rounds,shots=shots,seed=seed,
                failures=err,osd=osd,p_block=err/shots,wilson95=interval(err,shots),build_s=t-start,seconds=time.monotonic()-start)

if __name__=='__main__':
    jobs=[]
    rounds,shots=int(sys.argv[1]),int(sys.argv[2])
    for kind in sys.argv[4:]:
        for noise in (['standard','si1000'] if rounds==1 else ['standard']):
            for p in ([.001,.002,.003,.005] if noise=='standard' else [.0008,.001,.002,.003,.005]):
                for a in 'ZX':
                    jobs.append((kind,rounds,a,noise,p,shots*(3 if kind.startswith('rot') else 1),923324+len(jobs)))
    start=time.monotonic()
    with get_context('fork').Pool(5) as pool,open(sys.argv[3],'w') as out:
        for r in pool.imap_unordered(run,jobs):
            print(json.dumps(r),file=out,flush=True)
            print(r['code'],r['p'],r['basis'],r['failures'],r['shots'],r['seconds'],flush=True)
    print('seconds',time.monotonic()-start)
