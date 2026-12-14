"""Direct external comparison against the 492- and 474-qubit public reductions."""
import json,sys
from pathlib import Path
from squares import rust
from concurrent.futures import ThreadPoolExecutor
from exact import dense
import numpy as np

def compare(s):
    n=474 if '474' in sys.argv else 492
    d=18 if n==474 else 19
    src=Path(f'results/runs/reference-{n}-18-{d}.json')
    a=json.loads(src.read_text())
    doc=dict(schema='cssdist.code.v1',name=f'reference{n}',n=a['n'],hx=a['checks']['X'],hz=a['checks']['Z'],
             witnesses={b:[a['distance'][b]['witness']] for b in 'XZ'})
    out=rust(doc,s.lower(),f'check{n}'+s)
    Path(f'results/runs/check{n}-{s}.json').write_text(json.dumps(out))
    print(s,out['exact_distance'],out['witness_verified'],out['wall_s'],flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(2) as w:list(w.map(compare,'XZ'))
