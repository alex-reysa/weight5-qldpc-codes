"""Pass control DEMs including their explicit fault supports to QEDist."""
import json,subprocess,sys,time
from pathlib import Path
import stim
from circuits import events
from artifacts import OUT,NAMES

def direct(f,a,budget):
    code=json.load(open(OUT/(NAMES[f]+'.json')))
    cert=code['circuit']['memory'][a]
    dem=stim.DetectorErrorModel.from_file(cert['dem']['file'])
    detectors=[[] for _ in range(dem.num_detectors)]
    logicals=[[] for _ in range(dem.num_observables)]
    for i,(ds,ls,_) in enumerate(events(dem)):
        for j in ds:detectors[j].append(i)
        for j in ls:logicals[j].append(i)
    obj=dict(schema='qedist.detector.v1',n_faults=i+1,detector_rows=detectors,observable_rows=logicals,
             neutral_rows=[],witnesses=[cert['witness']])
    name=f'direct_{f}_{a}'
    base=OUT/'runs';path=base/(name+'.json');path.write_text(json.dumps(obj))
    t=time.monotonic()
    p=subprocess.run(['.venv/bin/qedist','certify-circuit',str(path),'--cutoff',str(code['d']-1),'--out',str(base/name),'--seconds',str(budget)],text=True,capture_output=True)
    (base/(name+'.log')).write_text(p.stdout+p.stderr)
    print(f,a,p.returncode,time.monotonic()-t,p.stdout[:450],p.stderr[:200],flush=True)
if __name__=='__main__':
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(lambda p:direct(*p,90),[(f,b) for f in sys.argv[1:] for b in 'XZ']))
