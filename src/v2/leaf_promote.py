"""Recompute the two-logical-qubit envelope of the capped leaf-pair search.
Only a genuinely Pareto-improving code with both solver records is released.
"""
from leaf_records import *
from verify_static import invariant
import ex_cloud
from functools import lru_cache
PATH=D/'candidates'
def convert(row):
    L,g,a,b,c,d=row
    # Gauge the third column if needed for the 62-character alphabet.
    t=next(t for t in range(62)if max((c+t)%L,(d+t)%L)<62)
    p=spec(L,a,b,c,d)
    for e in p['edges']:
        if e[1]==2:e[2]=(e[2]+t)%L
    return p,t
def dual(row):
    L,g,a,b,c,d=row
    x,z,_=construct(spec(L,a,b,c,d));m=3*L
    A=x[:,:m];B=x[:,m:]
    U=shifts(3,3,L,[[0,2,0],[1,0,c],[2,1,d]])
    V=shifts(3,3,L,[[1,0,(-c)%L],[2,1,(-d)%L],[0,2,0]])
    rev=np.array([j*L+(-t)%L for j in range(3)for t in range(L)])
    U=U[:,rev];V=V[rev]
    Z=np.zeros_like(U)
    Q=np.block([[Z,U.T],[V,Z]])
    assert np.all(Q.sum(0)==1) and np.all(Q.sum(1)==1)
    assert np.array_equal(U@A.T@V,A)
    assert np.array_equal(U@z@Q,x)
    assert np.array_equal(V.T@x@Q,z)
    # Check the column gauge sends the complete pair to the table pair.
    p,t=convert(row);s=shifts(3,3,L,[[0,0,0],[1,1,0],[2,2,t]])
    S=np.block([[s,Z],[Z,np.eye(m,dtype=np.uint8)]])
    hx,hz,_=construct(p)
    assert np.array_equal(hx,x@S) and np.array_equal(hz,s.T@z@S)
def winners():
    data=prior();h=collections.defaultdict(list)
    for row,r in data.items():
        a=r['ds']
        if len(a)==2:
            assert a[0]==a[1]>=row[1]
            h[row[0]*6,2,a[0]].append(row)
    out={}
    for key in frontier(h):
        path=PATH/(location(key)+'.json')
        if path.exists():
            row=tuple(read(path)['provenance']['selected']['origin'])
            assert row in h[key]
        else:row=min(h[key],key=lambda row:(convert(row)[1],row))
        out[key]=row
    return out
def location(key):
    n,k,d=key
    return f'qc_{n}_{k}_{d}'
def unit(key,row):
    n,k,d=key
    p,t=convert(row)
    return dict(spec=p,origin=list(row),gauge=t,n=n,k=k,label='leaf pair',goal=row[1])
def certify_one(key,row):
    n,k,d=key
    source=unit(key,row)
    basename=location(key)
    out=PATH/(basename+'.json')
    dual(row)
    if out.exists():
        doc=read(out)
        assert doc['spec']==source['spec']
    else:
        doc=certify(source['spec'],basename,independent=d<20,workers=3)
        doc['provenance']=dict(search='leaf2-exact',selected=source)
        assert doc['distances']==dict(X=d,Z=d)and doc['k']==2
        put(out,doc)
    invariant(doc)
    print('solver receipts',key,[r.get('nodes') for r in doc['certification'].values()],flush=True)
    return out
def batch(lo,hi,tag=None):
    w=winners()
    if tag:
        assert lo>=20
        (OUT/'codes').mkdir(exist_ok=True)
    todo=[]
    for key,row in w.items():
        if not lo<=key[2]<=hi:continue
        p=certify_one(key,row);doc=read(p)
        if tag and 'nodes'not in doc['certification']['X']:
            todo.append(p)
    if tag:ex_cloud.launch(tag,todo)
def release(save=False):
    w=winners();text=''
    for key,row in w.items():
        n,k,d=key;name=location(key)
        doc=read(PATH/(name+'.json'));proof=doc['certification']
        assert doc['name']==name and doc['n']==n and doc['k']==2 and doc['d']==d
        assert doc['provenance']==dict(search='leaf2-exact',selected=unit(key,row))
        assert all(q['nodes']>0 and q['excluded_through']==d-1 for q in proof.values())
        dual(row)
        out=OUT/'codes'/(name+'.json')
        if save:put(out,doc)
        assert doc==read(out)
        text+=json.dumps(dict(input=unit(key,row),n=n,k=k,ds=[d,d],goal=row[1],Qcap=2*d*d/n))+'\n'
    log=OUT/'search/leaf2-exact.jsonl'
    if save:log.write_text(text)
    assert log.read_text()==text
    print('PASS leaf-pair frontier',len(w),list(w),flush=True)
if __name__=='__main__':
    if 'batch'in sys.argv:batch(int(sys.argv[2]),int(sys.argv[3]),*sys.argv[4:])
    elif 'view'in sys.argv:
        for k,q in winners().items():
            dual(q)
            print(k,q,graph(*construct(convert(q)[0])[:2])['k'])
    else:release('save'in sys.argv)
