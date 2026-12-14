"""Cross-check two descriptions of a nonuniform lift: a matching shear
and a masked pair partition over the residual translation group.
"""
from endpoint_learn import *
from validate_mask import audit_mask
from verify_static import invariant
from mask_structure import forms

def description(s,L,v,M):
    sites=(M.argmax(0)//L).reshape(s,L)
    a=next(i for i in range(1,L+1)if L%i==0 and np.array_equal(sites,np.roll(sites,i,axis=1)))
    return dict(s=s,L=L,shifts=v,period=a,marks=[''.join(str(x)for x in row[:a])for row in sites])
def convert(p):
    s,L,a,t=p['s'],p['L'],p['period'],p['shifts']
    x,z=make(s,L,t);m=s*L
    M=np.zeros((m,m),np.uint8)
    assert L%a==0 and len(p['marks'])==s
    for j,w in enumerate(p['marks']):
        assert len(w)==a
        for i in range(L):
            row=int(w[i%a]);u,=np.flatnonzero(x[row*L:(row+1)*L,j*L+i])
            M[row*L+u,j*L+i]=1
    assert (M.sum(1)==1).all() and (M.sum(0)==1).all()
    X,Z=update(x,z,M)
    assert description(s,L,t,M)==p
    # Keep the two halves separate and sort by fibre, residue, quotient.
    q=L//a
    R=np.arange(m).reshape(s,q,a).transpose(0,2,1).ravel()
    H=np.r_[R,m+R];xx=X[R][:,H];zz=Z[R][:,H]
    def edges(mat):
        out=[]
        for j in range(2*a*s):
            for i in np.flatnonzero(mat[:,j*q]):
                out.append([int(i//q),j,int(i%q)])
        return sorted(out)
    sp=dict(family='masked',L=q,mx=s*a,mz=s*a,cols=2*s*a,ex=edges(xx),ez=edges(zz))
    x1,z1,_=construct(sp)
    assert np.array_equal(xx,x1)and np.array_equal(zz,z1)
    return sp
def pick(source,i):
    d=json.loads((D/(source+'.jsonl')).read_text().splitlines()[i]);assert d['status']=='candidate'
    key,sign,g,*_=d['job']
    s,L,t=signs(key,sign)
    bits=np.zeros(1+3*s*L,np.uint8);bits[d['model']]=1
    return description(s,L,t,bits[labels(s,L,t)]),g
def chosen(save=False):
    out=[]
    for source,i in [('firstFano',68)]:
        p,g=pick(source,i);spec=convert(p)
        n=2*p['s']*p['L'];k=6 if p['s']==7 else 8
        name=f'mask_{n}_{k}_{g}'
        rec=dict(spec=spec,n=n,k=k,label='periodic',goal=g,origin=[source,i],generator=p)
        path=OUT/'codes'/(name+'.json')
        if save:
            doc=certify(spec,name,workers=5)
            assert doc['distances']==dict(X=g,Z=g)
            doc['provenance']=dict(search='periodic-exact',selected=rec)
            put(path,doc)
        doc=read(path)
        assert doc['name']==name and doc['spec']==spec and doc['k']==k and doc['n']==n
        assert doc['provenance']['selected']==rec and doc['distances']==dict(X=g,Z=g)
        x,z,roots=invariant(doc)
        groups,bins,form=audit_mask(doc)
        assert form['reason']=='blocks'and forms(z,x)['reason']=='blocks'
        assert form['cycles']==[[p['L']]*p['s']]*2
        print(name,p,bins,form,len(roots),[doc['certification'][t]['nodes'] for t in 'XZ'],flush=True)
        out.append(dict(index=i,input=rec,n=n,k=k,ds=[g,g],goal=g,Qcap=doc['Q']))
    f=OUT/'search/periodic-exact.jsonl'
    if save:f.write_text(''.join(json.dumps(v)+'\n'for v in out))
    assert out==list(map(json.loads,f.open()))
if __name__=='__main__':chosen('save'in sys.argv)
