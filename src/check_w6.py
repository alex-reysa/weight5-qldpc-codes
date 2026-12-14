from squares import *
from graft import explore
from tile_search import periodic

def check(b):
    start=time.monotonic()
    a=json.load(open(root/f'w6-{b}.json'))[0]
    f,g=a['f'],a['g'];side=a['lx']
    x,z=periodic(f,g,side,a['bx'],a['by'])
    if b!=33:
        s=dict(f=f[0],g=g[0],lx=side,ly=side,bx=a['bx'],by=a['by'],cuts=[])
        u,v,_=build(s)
        assert np.array_equal(u,x) and np.array_equal(v,z)
    def distances(x,z,name):
        doc=dict(schema='cssdist.code.v1',name=name,n=x.shape[1],hx=sparse(x),hz=sparse(z),witnesses={})
        for sec in 'xz':
            r=rust(doc,sec,name)
            assert r['witness_verified'] and r['exact_distance']==len(r['witness'])
            doc['witnesses'][sec.upper()]=[r['witness']]
            (root/(name+'.'+sec+'.json')).write_text(json.dumps(r))
        (root/(name+'.json')).write_text(json.dumps(doc))
        return [len(v[0]) for v in doc['witnesses'].values()]
    ds=distances(x,z,f'w6top{b}')
    print(b,a['n'],a['k'],ds,time.monotonic()-start,flush=True)
    if b!=33:
        a=explore((s,min(ds),6,329,64))
        x,z,pos=build(a['spec'])
        ds=distances(x,z,f'w6cut{b}')
        (root/f'w6cut{b}.spec').write_text(json.dumps(a))
        print(b,'cuts',a['n'],a['k'],ds,a['stats'],time.monotonic()-start,flush=True)

if __name__=='__main__':
    with get_context('fork').Pool(3) as p:p.map(check,[33,34,44])
