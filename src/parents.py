"""Matched-protocol reference controls, with the same native gates and flags."""
import json,time
from pathlib import Path
from bench import *
from tiles import base
from refine import sparse
from exact import dense

def parents():
    r=Path('results/runs')
    obj=json.loads((r/'reference-288-4-20.json').read_text())
    bb=dict(name='prior288',n=obj['n'],hx=obj['checks']['X'],hz=obj['checks']['Z'],
            witnesses={a:[obj['distance'][a]['witness']] for a in 'XZ'})
    cases={'prior288':bb}
    for l in [12,16]:
        x,z,_=build(base('B4',l,l));name='parent'+str(l)
        cases[name]=dict(name=name,n=2*l*l,hx=sparse(x),hz=sparse(z))
    for name,doc in cases.items():
        (r/(name+'.json')).write_text(json.dumps(doc))
        x,z,s=make(doc)
        print(name,s['total'],s['depth'],flush=True)

if __name__=='__main__':parents()
