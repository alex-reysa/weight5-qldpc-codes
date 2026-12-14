import circuits as c,json,sys
from tiles import build
for f in sys.argv[1:]:
    doc=json.load(open('results/runs/'+f+'.json'))
    left=build(json.load(open('results/runs/'+f+'.spec')))[2][:,0]==0 if f.startswith('clean') else None
    x,z,s=c.make(doc,left)
    print(f,s['depth'],s['total'],flush=True)
    for a in 'XZ':
        circ,b=c.memory(x,z,s,a,rounds=1)
        key='Z' if a=='X' else 'X'
        print(a,circ.num_ticks,circ.num_detectors,circ.num_observables,c.certify_dem(circ,b,x if a=='X' else z,z if a=='X' else x,doc['witnesses'][key][0]),flush=True)
