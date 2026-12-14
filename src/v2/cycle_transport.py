"""Read degree-one cycle maps directly from arbitrary binary check matrices."""
from mask_structure import cycles
from codes import *
from collections import Counter
def recover(x,z):
    n=x.shape[1];m=n//2
    assert x.shape==z.shape==(m,n)
    assert np.all(x.sum(1)==5) and np.all(z.sum(1)==5)
    assert np.all(x.sum(0)+z.sum(0)==5)
    assert not np.any((x@z.T)%2)
    h=np.flatnonzero(x.sum(0)==3);v=np.flatnonzero(x.sum(0)==2)
    assert len(h)==len(v)==m
    B,E=x[:,v],z[:,h].T
    A,C=x[:,h],z[:,v].T
    for a in (A,C):assert (a.sum(0)==3).all() and (a.sum(1)==3).all()
    rows,cols=cycles(B),cycles(E)
    r,c=len(rows),len(cols)
    U=np.empty((r,c),np.uint8);V=np.empty_like(U);blocks={}
    for i,(ui,ei)in enumerate(rows):
        for j,(vj,ej)in enumerate(cols):
            a=A[np.ix_(ui,vj)];b=C[np.ix_(ei,ej)]
            blocks[i,j]=a,b
            pc=a.sum(0)%2;pr=b.sum(1)%2
            assert np.all(pc==pc[0])and np.all(pr==pr[0])
            U[i,j]=pc[0];V[i,j]=pr[0]
    k=r+c-gf2_rank(U)-gf2_rank(V)
    assert k==n-gf2_rank(x)-gf2_rank(z)
    freq=[list(map(int,a))for a in [U.sum(0),V.sum(1)]]
    lens=[list(map(lambda q:len(q[0]),parts))for parts in [rows,cols]]
    result=dict(k=k,sizes=lens,counts=freq)
    if min(lens[0]+lens[1])<4 or min(freq[0]+freq[1])<3:return result
    assert np.array_equal(U,V) and r==c and len(set(lens[0]+lens[1]))==1
    L=lens[0][0]
    records=[];changes=Counter()
    for (i,j),(a,b) in blocks.items():
        if not U[i,j]:
            assert not a.any()and not b.any();continue
        assert np.all(a.sum(0)==1) and np.all(b.sum(1)==1)
        f=a.argmax(0);steps=b.sum(0).astype(int)
        assert steps.sum()==L and max(steps)<=3
        def matches(sign):
            if not np.array_equal((f+sign*steps)%L,np.roll(f,-1)):return False
            w=np.zeros_like(b)
            for t in range(L):
                for u in range(steps[t]):
                    pos=f[t]+(u if sign>0 else -u-1)
                    w[pos%L,t]=1
            return np.array_equal(w,b)
        sign,=[s for s in (1,-1)if matches(s)]
        records.append([i,j,sign,int(f[0]),''.join(map(str,steps))])
        changes.update(map(int,steps))
    assert len(records)==3*r
    ab=A@E;bc=B@C
    assert int((ab==2).sum())==changes[0]==int((bc==2).sum())
    result.update(steps=[changes[i]for i in range(4)],maps=records)
    if changes[0]:
        # Specific to the four masked examples. Recover a scalar matrix
        # plus a matching without using the generator tables.
        edges=[];M=np.zeros_like(A)
        for i,j,sign,f,word in records:
            assert sign==1
            heights=np.cumsum([0]+[int(w)-1 for w in word])[:-1]
            shift=int((f+heights.min())%L);p=heights-heights.min()
            assert max(p)<=1
            edges.append([i,j,shift])
            for t,b in enumerate(p):M[i*L+(shift+t)%L,j*L+t]=b
        assert np.all(M.sum(1)==1)and np.all(M.sum(0)==1)
        P=shifts(r,c,L,edges)
        assert (M<=P).all()
        D=np.eye(m,dtype=np.uint8)^shifts(r,c,L,[[i,i,1]for i in range(r)])
        hx=np.hstack([P^(D@M%2),D]);hz=np.hstack([D.T,P.T^(D.T@M.T%2)])
        R1,R2=[np.array([v for a in rows for v in a[w]])for w in (0,1)]
        T1,T2=[np.array([v for a in cols for v in a[w]])for w in (0,1)]
        sites=np.r_[h[T1],v[R2]]
        assert np.array_equal(x[R1][:,sites],hx)and np.array_equal(z[T2][:,sites],hz)
        marks=(M.argmax(0)//L).reshape(c,L)
        period=next(p for p in range(1,L+1)if L%p==0 and np.array_equal(marks,np.roll(marks,p,axis=1)))
        result['matching']=dict(edges=edges,period=period,marks=[''.join(map(str,a[:period])) for a in marks],
                               rows_X=R1.tolist(),rows_Z=T2.tolist(),data=sites.tolist())
    return result
def verify(save=False):
    data={}
    for name in ['mask_126_4_12','mask_144_4_13','exchange_162_4_14','mask_252_6_16',
                 'qc_300_8_15','qc_378_6_21','qc_396_6_22','qc_400_8_19']:
        d=read(OUT/f'codes/{name}.json')
        x,z,_=construct(d['spec'])
        result=recover(x,z)
        assert result['k']==d['k']
        data[name]=result
        print(name,{k:v for k,v in result.items()if k in ('sizes','steps')},flush=True)
    assert [v['matching']['period'] for v in data.values()if 'matching'in v]==[3,6,27,3]
    assert [v['steps'][0]for v in data.values()]==[42,24,24,126,0,0,0,0]
    target=OUT/'search/cycle_maps.json'
    if save:put(target,data)
    assert data==read(target)
if __name__=='__main__':verify('save'in sys.argv)
