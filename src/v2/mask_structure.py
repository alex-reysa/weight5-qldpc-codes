"""Recognize the displayed cycle-product form up to permutations of columns,
X rows and Z rows (and interchange). Never excludes other stabilizer bases."""
from codes import *
from itertools import product
def cycles(B):
    assert (B.sum(0)==2).all() and (B.sum(1)==2).all()
    seen=set();res=[]
    for i in range(B.shape[0]):
        if i in seen:continue
        v=i;old=-1;seq=[];edges=[]
        while v not in seen:
            seen.add(v);seq.append(int(v))
            a,b=np.flatnonzero(B[v]);e=b if old==a else a
            edges.append(int(e));old=e
            a,b=np.flatnonzero(B[:,e]);v=b if v==a else a
        assert v==i
        res.append((seq,edges))
    return res
def forms(x,z):
    n=x.shape[1]
    if x.shape!=z.shape or n!=2*len(x) or set(x.sum(0))!={2,3}:return dict(reason='degrees')
    H=np.flatnonzero(x.sum(0)==3);V=np.flatnonzero(x.sum(0)==2)
    B=x[:,V];D=z[:,H].T
    if not all((u.sum(axis)==2).all() for u in [B,D]for axis in [0,1]):return dict(reason='degrees')
    left=cycles(B);right=cycles(D)
    size=[[len(v)for v,e in u]for u in [left,right]]
    if len(set(size[0]+size[1]))!=1:return dict(reason='unequal',cycles=size)
    a=len(left);L=size[0][0]
    A=x[:,H];C=z[:,V].T
    nr=0;mat=[]
    for vi,ei in left:
        row=[]
        for vj,ej in right:
            m=A[np.ix_(vi,vj)];w=C[np.ix_(ei,ej)]
            opt=[]
            for p,q in product(range(2),repeat=2):
                t=m[::1-2*p,::1-2*q]
                if np.array_equal(t,np.roll(t,(1,1),(0,1))) and np.array_equal(m,np.roll(w,(p,q),(0,1))):opt.append([p,q])
            row.append(opt)
            if not opt:nr+=1
        mat.append(row)
    if nr:return dict(reason='blocks',cycles=size,no_orient=nr)
    for p in product(range(2),repeat=a):
        sol=[]
        for j in range(a):
            ok=[q for q in [0,1] if all([p[i],q] in mat[i][j] for i in range(a))]
            if not ok:break
            sol.append(ok[0])
        if len(sol)!=a:continue
        def reorder(array,orient):
            seq=[];edges=[]
            for (u,v),t in zip(array,orient):
                seq+=u[::-1] if t else u
                edges+=np.roll(v,t)[::-1].tolist() if t else v
            return np.array(seq),np.array(edges)
        rx,v=reorder(left,p);h,rz=reorder(right,sol)
        a0=A[rx][:,h];edges=[[int(i)//L,j,int(i)%L]for j in range(a)for i in np.flatnonzero(a0[:,j*L])]
        spec=dict(family='cycle',a=a,b=a,L=L,edges=edges)
        xx,zz,_=construct(spec)
        assert np.array_equal(xx,x[rx][:,np.r_[H[h],V[v]]]) and np.array_equal(zz,z[rz][:,np.r_[H[h],V[v]]])
        return dict(reason='product',cycles=size,spec=spec)
    return dict(reason='orientation',cycles=size)
if __name__=='__main__':
    for tag in sys.argv[1:]:
        for q in map(json.loads,open(OUT/'search'/(tag+'-exact.jsonl'))):
            if min(q['ds'])>=q['goal']:
                x,z,_=construct(q['input']['spec']);f=forms(x,z)
                print(tag,q['index'],q['n'],q['k'],q['ds'],f,flush=True)
