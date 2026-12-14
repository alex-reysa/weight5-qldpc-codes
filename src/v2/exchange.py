"""Endpoint changes in a 3x3 array of translations, selected by a matching.

The stored word gives the selected row for each column in time order.
The shear is its own inverse over F2 and preserves the CSS pairing.
"""
from codes import *
from collections import Counter
import itertools
D=OUT/'search/shear3'
def base(v,L):
    a,b,c,d=v
    return dict(family='cycle',a=3,b=3,L=L,edges=[[q//3,q%3,int(t)]for q,t in enumerate([0,0,0,0,a,b,0,c,d])])
def matrix(spec):
    L=spec['L'];m=3*L
    x,z,_=construct(base(spec['voltage'],L))
    M=np.zeros((m,m),np.uint8)
    w=spec['marks']
    assert len(w)==3 and all(len(t)==L and set(t)<={'0','1','2'}for t in w)
    for j,c in enumerate(''.join(w)):
        u,=np.flatnonzero(x[int(c)*L:(int(c)+1)*L,j])
        M[int(c)*L+u,j]=1
    assert np.all(M.sum(1)==1)and np.all(M.sum(0)==1)and np.all(M<=x[:,:m])
    return x,z,M
def build(spec):
    x,z,M=matrix(spec);m=len(x)
    x[:,:m]^=x[:,m:]@M%2
    z[:,m:]^=z[:,:m]@M.T%2
    return x,z,None
def source(file,i):
    rec=json.loads((D/file).read_text().splitlines()[i])
    assert rec['status']=='candidate'
    u,g,T,_=file.split('_');L=int(u[5:]);T=int(T)
    W=np.zeros((3,3,T),int)
    for b in rec['chosen']:
        r,t=divmod(b-1,T);W[r//3,r%3,t]=1
    assert np.all(W.sum(0)==1)
    words=[''.join(map(str,k.tolist()))*(L//T)for k in W.argmax(0)]
    return dict(family='exchange',L=L,voltage=rec['v'],marks=words)
def check(spec):
    from mask_structure import forms
    a,b,M=matrix(spec);x,z,_=build(spec);D=graph(x,z)
    assert D['k']==4 and D['degrees']==D['weights']=={'5':D['n']}
    assert forms(x,z)['reason']=='blocks'and forms(z,x)['reason']=='blocks'
    for H in x,z:assert np.triu(H@H.T,1).max()==1
    m=len(x)
    for mat in (x[:,:m],z[:,m:]):
        assert len(np.unique(mat,axis=0))==len(np.unique(mat.T,axis=0))==m
        A=mat.reshape((3,m//3,3,m//3))
        assert np.all(A.sum(1)==1)
        counts=A.sum(3).transpose(0,2,1)
        assert np.array_equal(np.ptp(counts,axis=2),2*(1-np.eye(3,dtype=int)))
        assert all(set(counts[i,j])=={0,1,2}for i in range(3)for j in range(3)if i!=j)
    U=np.eye(2*m,dtype=np.uint8);U[m:,:m]=M
    assert np.array_equal(a@U%2,x)and np.array_equal(b@U.T%2,z)and np.array_equal(U@U%2,np.eye(2*m))
    return D
SELECT=[('learn27_14_27_near.jsonl',294)]
def chosen(save=False):
    tests=[]
    for file,i in SELECT:
        spec=source(file,i)
        st=check(spec);L=spec['L'];g=int(file.split('_')[1])
        name=f"exchange_{6*L}_4_{g}"
        pt=dict(spec=spec,n=6*L,k=4,label='matching',goal=g,origin=[file,i])
        path=OUT/'codes'/(name+'.json')
        if save:
            doc=certify(spec,name,workers=6)
            doc['provenance']=dict(search='endpoint-exact',selected=pt)
            assert doc['distances']==dict(X=g,Z=g)
            put(path,doc)
        doc=read(path)
        assert doc['provenance']['selected']==pt and all(doc[k]==v for k,v in st.items())
        assert spec==doc['spec'] and doc['distances']==dict(X=g,Z=g)
        tests.append(dict(index=i,input=pt,n=6*L,k=4,ds=[g,g],goal=g,Qcap=doc['Q']))
        print(name,doc['spec'],doc['distances'],[r['nodes']for r in doc['certification'].values()],flush=True)
    trace=OUT/'search/endpoint-exact.jsonl'
    if save:trace.write_text(''.join(json.dumps(t)+'\n'for t in tests))
    assert list(map(json.loads,trace.open()))==tests
if __name__=='__main__':chosen('save'in sys.argv)
