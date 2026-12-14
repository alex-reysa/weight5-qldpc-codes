from tiles import *
from graft import explore
from exact import exclude
from refine import css
import json,time,sys,subprocess
from pathlib import Path
from multiprocessing import get_context

def sweep(l):
    start=time.monotonic()
    s=base('B4',l,l);x,z,pos=build(s);name=f'square{l}';p=Path('results/runs/'+name+'.json')
    doc=css(x,z,name,1000);p.write_text(json.dumps(doc))
    ds=[]
    for sector in 'xz':
        command=['tools/QEDist/rust/target/release/qedist-cli','certify',str(p),'--protocol','w30-auto','--sector',sector,'--threads','2','--exact','--json']
        res=subprocess.run(command,capture_output=True,timeout=450)
        p.with_suffix('.'+sector+'.json').write_bytes(res.stdout)
        if not res.stdout:print(res.stderr,flush=True);break
        result=json.loads(res.stdout);d=result['exact_distance'];ds.append(d)
        print(l,sector,d,time.monotonic()-start,flush=True)
    if len(ds)<2:return
    d=min(ds)
    for i in range(4):
        a=explore((s,d,8,9777+l*11+i,100))
        Path(f'results/runs/square{l}_{i}.spec').write_text(json.dumps(a))
        print(l,d,a['n'],a['stats'],time.monotonic()-start,flush=True)

if __name__=='__main__':
    with get_context('fork').Pool(4) as pool:pool.map(sweep,[13,14,15,16])
