"""Materialize candidate and control matrices, full schedules, and fault witnesses."""
import json,hashlib,sys,time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import stim
from circuits import make,memory,certify_dem
from exact import translations,orbit_reps,tests
from tiles import build
from refine import sparse,group
from css_verify import build_bb_code

OUT=Path('results')
NAMES={'lift400':'clp_320_8_16_small','lift8_13':'clp_320_8_16','lift9_128':'clp_360_8_18','groups5_0':'clp_360_6_20','clean12':'tile_278_18_13','clean13':'tile_333_18_14',
       'clean14':'tile_388_18_16','clean15':'tile_446_18_18','clean16':'tile_496_18_19','clean17':'tile_486_18_19','clean20':'tile_485_18_19',
       'bb72':'ibm_72_12_6','bb144':'ibm_144_12_12'}

def construct(spec):
    if spec['family']=='BB':
        x,z=build_bb_code(spec['ell'],6,[(3,0),(0,1),(0,2)],[(0,3),(1,0),(2,0)])
        return x,z,None
    if spec['family']=='tile':
        return build(spec)
    if spec['family'] in ('cyclic-CLP','two-orbit-CLP'):
        from lifts import pair,matrix,lift
        r=spec['r'];a,b=spec['shifts'];p=spec['p'];q=spec['q']
        A=np.eye(10*r,dtype=np.uint8)^matrix(lift(p,a,r))^matrix(lift(q,b,r))
        x,z=pair(A,lift(range(10),[1]*10,r))
        return x,z,None
    assert spec['family']=='CLP' 
    # C15 x D12 on (i,j) in C15 x C6. H fixes (0,0).
    def perm(t):
        a,b,c=t
        return [6*((i+a)%15)+(b*j+c)%6 for i in range(15) for j in range(6)]
    p,q,u=map(perm,spec['actions'])
    x,z=group(dict(u=u,triple=[p,q],reverse=0))
    return x,z,None

def checksum(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def export(f):
    start=time.monotonic();name=NAMES[f];folder=OUT/'circuits'
    folder.mkdir(exist_ok=True)
    doc=json.loads((OUT/'runs'/(f+'.json')).read_text())
    n=doc['n']
    if f.startswith('clean'):
        spec={'family':'tile',**json.loads((OUT/'runs'/(f+'.spec')).read_text())}
    elif f.startswith('lift'):spec=json.loads((OUT/'runs'/(f+'.spec')).read_text())
    elif f.startswith('bb'):spec={'family':'BB','ell':n//12}
    else:spec=dict(family='CLP',G='C15 x D12 (dihedral order 12)',H='point stabilizer at (0,0)',
                   convention='column (i,j) maps to row (i+a,b*j+c) modulo (15,6)',
                   actions=[[4,1,2],[11,-1,1],[6,1,3]],A='I + P + Q',B=[['I','I'],['I','U']])
    x,z,pos=construct(spec)
    assert (sparse(x),sparse(z))==(doc['hx'],doc['hz'])
    left=pos[:,0]==0 if pos is not None else np.arange(n)<n//2
    x,z,sch=make(doc,left)
    k=len(tests(x,z));w=int(max(x.sum(1).max(),z.sum(1).max()))
    perms=translations() if spec['family']=='CLP' else []
    if spec['family'] in ('cyclic-CLP','two-orbit-CLP'):perms=doc['symmetry_generators']
    roots=orbit_reps(n,perms,x,z)
    dist={s:len(doc['witnesses'][s][0]) for s in 'XZ'}
    d=min(dist.values());paths={}
    for a in 'XZ':
        check,stab,key=(x,z,'Z') if a=='X' else (z,x,'X')
        c,info=memory(x,z,sch,a)
        proof=certify_dem(c,info,check,stab,doc['witnesses'][key][0])
        maps={}
        for suffix,model in [('stim',c),('dem',c.detector_error_model())]:
            path=folder/(name+'_'+a+'.'+suffix)
            model.to_file(str(path))
            maps[suffix]=dict(file=str(path),sha256=checksum(path))
        paths[a]=dict(**maps,**proof,detectors=c.num_detectors,ticks=c.num_ticks,sector=key)
    result=dict(schema='qldpc.frontier.v1',name=name,benchmark_key=f,n=n,k=k,w=w,d=d,distances=dist,Q=k*d*d/n,
                spec=spec,hx=doc['hx'],hz=doc['hz'],witnesses=doc['witnesses'],symmetry_generators=perms,
                check_ranks=None,
                independent_roots=len(roots),coordinates=None if pos is None else pos.tolist(),
                circuit=dict(p=.001,rounds=1,noise='standard',stim_version=stim.__version__,
                    qubits=sch['total'],data=n,checks=len(x)+len(z),flags=sch['total']-n-len(x)-len(z),
                    cx_layers_per_period=sch['depth'],d_circ=min(a['d_circ'] for a in paths.values()),memory=paths))
    from fast import rank
    result['check_ranks']=[rank(x),rank(z)]
    (OUT/(name+'.json')).write_text(json.dumps(result,indent=1)+'\n')
    print(name,sch['total'],sch['depth'],paths['X']['ticks'],dist,time.monotonic()-start,flush=True)

if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=4) as pool:
        list(pool.map(export,sys.argv[1:] or list(NAMES)))
