"""Upper certificates only for rejecting high-rate masks before exact solving."""
from filter_exact import *
from cubic_upper import support
import fast,traceback
def light(c,s,L):
    # Try elimination witnesses first. Every vector in the list has zero
    # check syndrome. Test a nonzero pairing against the opposite kernel.
    U=fast.kernel(c)
    w=U.sum(1);I=np.flatnonzero(w<12)
    if not len(I):return
    I=I[np.argsort(w[I],kind='stable')];V=fast.kernel(s)
    for j in I:
        pos=U[j].nonzero()[0].tolist()
        if (V[:,pos].sum(1)%2).any():return pos
def work(v):
    i,r,n,k,g=v
    try:
        x,z,_=construct(r['spec']);L=r['spec']['L']
        for name,c,s in sectors(x,z):
            pos=light(c,s,L)
            if pos:
                support(c,s,pos)
                return dict(i=i,sector=name,w=pos)
        a=run(v)
        return dict(i=i,result=a)
    except Exception as e:
        return dict(i=i,error=str(e)[:420],where=traceback.format_exc()[-530:])
def study(tag,cores):
    from concurrent.futures import ProcessPoolExecutor
    d=OUT/'search'/tag;todo,_=candidates(tag)
    cert=d/'short.jsonl';path=OUT/'search'/(tag+'-exact.jsonl')
    done={r['index'] for r in map(json.loads,open(path))} if path.exists() else set()
    if cert.exists():done.update(r['i'] for r in map(json.loads,open(cert)) if 'error' not in r)
    todo=[t for t in todo if t[0] not in done]
    t=time.monotonic();stats=collections.Counter()
    print('pending',len(todo),flush=True)
    with open(cert,'a') as out,open(path,'a') as pr,ProcessPoolExecutor(cores) as pool:
        for i,v in enumerate(pool.map(work,todo,chunksize=20)):
            if 'result' in v:
                a=v['result'];print(json.dumps(a),file=pr,flush=True);stats['solves']+=1
                if min(a['ds'])>=a['goal']:print('survivor',a['index'],a['ds'],flush=True)
            else:
                print(json.dumps(v),file=out)
                if 'error' in v:
                    if stats['errors']<4:print(v,flush=True)
                    stats['errors']+=1
                else:stats[len(v['w'])]+=1
            if i%2000==1999:print(i+1,stats,time.monotonic()-t,flush=True);out.flush()
    print(stats,time.monotonic()-t)
if __name__=='__main__':study(sys.argv[1],int(sys.argv[2]))
