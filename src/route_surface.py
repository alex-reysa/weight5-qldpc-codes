"""Rotated surface controls for the nearest-neighbor, d-cycle SI1000 experiment."""
from run_memory import *
if __name__=='__main__':
    t=time.monotonic()
    jobs=[('rot'+str(d),d,b,'si1000',.0008,1152,1367234+10*d+int(b=='X')) for d in (13,14,16,18,19) for b in 'ZX']
    with get_context('fork').Pool(4) as pool,open('results/routed_surface.jsonl','w') as out:
        for v in pool.imap_unordered(run,jobs):
            print(json.dumps(v),file=out,flush=True)
            print(v['code'],v['basis'],v['failures'],v['shots'],v['seconds'],flush=True)
    print('seconds',time.monotonic()-t)
