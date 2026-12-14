"""Independent planar companion. Original qubit indices are always zero-based."""
from codes import *
from concurrent.futures import ThreadPoolExecutor
import time
TILES=OUT/'companion'
def locality(x,z,pos):
    assert len(set(map(tuple,pos)))==x.shape[1] and set(pos[:,0])=={0,1}
    assert (pos>=0).all() and np.array_equal(pos,pos.astype(int))
    dims=[1+np.ptp(pos[row!=0,1:],axis=0) for row in np.vstack((x,z))]
    assert np.max(dims,axis=0).tolist()==[4,4]
    return dict(max_box=[4,4],layers=2,max_occupancy=int(max(np.unique(pos[:,1:],axis=0,return_counts=True)[1])))
def specs():
    for path in sorted((ROOT/'results').glob('tile_*.json')):
        doc=read(path);x,z,_=construct(doc['spec'])
        units={k:single(m) for k,m in [('X',x),('Z',z)]}
        cut=sorted(units['X']+units['Z'])
        assert {i for a in [x,z] for row in a if row.sum()==1 for i in row.nonzero()[0]}==set(cut)
        spec=dict(family='clean_tile',base=doc['spec'],removed=cut)
        xc,zc,pos=construct(spec);st=graph(xc,zc,8);loc=locality(xc,zc,pos)
        assert st['k']==doc['k'] and st['n']==doc['n']-len(cut)
        name='tile_%s_18_%s'%(st['n'],doc['d'])
        yield (name,spec,dict(source=doc['name'],source_sha256=digest(path),trivial=units,**loc,**st))
def check(t):
    name,spec,audit=t;start=time.monotonic()
    path=TILES/(name+'.json')
    doc=certify(spec,name,independent=False);doc['audit']=audit
    assert {doc['d']}==set(doc['distances'].values())=={int(name.split('_')[-1])}
    put(path,doc);print(name,doc['distances'],doc['Q'],time.monotonic()-start,flush=True)
if __name__=='__main__':
    items=list(specs());put(TILES/'audit.json',{name:a for name,_,a in items})
    with ThreadPoolExecutor(3) as pool: list(pool.map(check,items))
