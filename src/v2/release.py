"""One algebraic convention for the released products, including both V1 actions."""
from frontier import *
from hook_scan import load_doc
from zipfile import ZipFile
from pathlib import Path
from collections import Counter
V1=['clp_320_8_16_small','clp_360_8_18','clp_360_6_20']
COMP=['tile_278_18_13','tile_482_18_19']
def normalize(doc):
    x,z,_=construct(doc['spec']);m=len(x);n=2*m
    assert x.shape==z.shape==(m,n)
    if doc['spec']['family']=='cycle':
        spec=doc['spec']
        L=spec['L'];P=Q=np.arange(m)
    else:
        assert doc['spec']['family'] in ('CLP','two-orbit-CLP','cyclic-CLP')
        h=m//2;C=np.roll(np.arange(m),h)
        assert np.array_equal(x[:,:m][C][:,C],x[:,:m])
        T=x[:,m+C]^np.eye(m,dtype=np.uint8)
        assert np.all(T.sum(0)==1) and np.all(T.sum(1)==1)
        orbit=[];seen=set();U=T.argmax(0)
        for j in range(m):
            if j in seen:continue
            v=[];q=j
            while q not in seen:seen.add(q);v.append(int(q));q=U[q]
            assert q==j;orbit.append(v)
        L=len(orbit[0]);assert all(len(v)==L for v in orbit)
        P=np.array(orbit).ravel();Q=C[P]
    a=m//L;cols=np.r_[P,m+Q]
    A=x[P][:,P]
    assert m==a*L and np.array_equal(A.T,z[Q][:,m+Q])
    edges=[[int(i)//L,j,int(i)%L] for j in range(a) for i in np.flatnonzero(A[:,j*L])]
    assert len({(i,j,d) for i,j,d in edges})==len(edges)==3*a
    assert all(sum(edge[axis]==r for edge in edges)==3 for axis in range(2) for r in range(a))
    sp=dict(family='cycle',a=a,b=a,L=L,edges=edges)
    u,v,_=construct(sp)
    assert np.array_equal(u,x[P][:,cols]) and np.array_equal(v,z[Q][:,cols])
    return sp,cols.tolist(),P.tolist(),Q.tolist()
def codekey(doc):return doc['n'],doc['k'],doc['d']
def slug(doc):return '-'.join(map(str,codekey(doc)))
def short(doc):return '[[%d,%d,%d]]'%codekey(doc)
def products():
    active={}
    for name in V1:
        d=load_doc(name);active[codekey(d)]=d
    for p in sorted((OUT/'codes').glob('*.json')):
        d=read(p)
        if any('nodes' not in v for v in d['certification'].values()):continue
        active.setdefault(codekey(d),d)
    archive=set(census())
    return [active[t] for t in frontier(archive|set(active)) if t not in archive]
def compressed(doc):
    if doc['spec']['family']in ('masked','exchange'):return doc['spec']
    s,cols,X,Z=normalize(doc)
    a,L=s['a'],s['L']
    jof=lambda j:[[i,t] for i,k,t in s['edges'] if k==j]
    return dict(L=L,s=a,columns=[jof(j) for j in range(a)])
def from_compact(r):
    if 'columns' not in r:return r
    return dict(family='cycle',a=r['s'],b=r['s'],L=r['L'],edges=[[i,j,t] for j,c in enumerate(r['columns']) for i,t in c])
def distribution(save=False):
    docs=products()
    f={}
    for d in docs:
        key=d['name'];spec=compressed(d);x,z,_=construct(from_compact(spec))
        if d['spec']['family']=='exchange':
            import exchange
            exchange.check(spec)
            assert sparse(x)==d['hx']and sparse(z)==d['hz']
        elif d['spec']['family']=='masked':
            from validate_mask import audit_mask
            audit_mask(d)
            assert sparse(x)==d['hx'] and sparse(z)==d['hz']
        else:
            assert graph(x,z)['k']==d['k']
            _,cols,P,Q=normalize(d)
            assert sparse(x)==sparse(dense(d['hx'],d['n'])[P][:,cols])
            assert sparse(z)==sparse(dense(d['hz'],d['n'])[Q][:,cols])
        f[key]=dict(n=d['n'],k=d['k'],dx=d['distances']['X'],dz=d['distances']['Z'],compact=spec)
    file=OUT/'generators.json'
    if save:put(file,f)
    else:assert f==read(file)
    return f
if __name__=='__main__':
    for n,d in distribution(True).items():
        p=d['compact'];print(n,p.get('s'),p['L'])
