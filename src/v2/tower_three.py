"""All transitive noncyclic three-sheet Tanner covers of the short weight-five mask.

Every permutation of three letters is affine on F_3. A matched pair a,b
from an X,Z overlap demands Z_a X_a^{-1} = Z_b X_b^{-1}, as permutations
of the three X-check replicas. With two shared qubits this condition is
necessary and sufficient for the lifted commutator to vanish. Tree
transport sets every tree edge to the identity. A simultaneous conjugacy
kills the intercept on the first chord of negative sign and allows
scaling by a nonzero field element on the remaining solution. Nonzero
solutions then generate S3, as there are two distinct reflections, or a
reflection and a nontrivial translation. The cyclic part is in tower_masks.
"""
from tower_masks import *
def families():
    q,=[q for q in seeds() if q[0]=='mask_126_4_12']
    h,=systems(q[-2],q[-1])
    assert all(len(set(x)&set(z))in (0,2)for x in q[-2]for z in q[-1])
    B=basis(h,2)
    assert B['nv']==5
    for s in projective(2,B['nv']):
        e=np.array(B['edges'],int)
        sign=1-2*(e[:,2:]@s%2)
        alpha={a:int(u)for a,u in zip(h['e'],sign)}
        assert all(alpha[a]==1 for a in h['e'] if a not in h['free'])
        t=next(f for a,f in h['free'].items() if alpha[a]<0)
        rows=[[(t,1)]]
        for i,j,a,b in h['pairs']:
            j+=h['nx'];rho=alpha[i,a]*alpha[j,a]
            assert rho==alpha[i,b]*alpha[j,b]
            rows.append([(h['free'][o],m)for o,m in [((j,a),1),((i,a),-rho),((j,b),-1),((i,b),rho)] if o in h['free']])
        z=basis(dict(h,rows=rows),3)
        yield s,sign,z
def instances():
    for s,sign,z in families():
        if z is None:continue
        e=np.array(z['edges'],int)
        for v in projective(3,z['nv']):
            yield [*s,*v],(sign,e[:,:2],e[:,2:]@v%3)
def arrays(params):
    sign,e,offset=params
    h=np.zeros((378,378),np.uint8)
    s=np.arange(3)
    h[3*e[:,0,None]+(offset[:,None]+sign[:,None]*s)%3,3*e[:,1,None]+s]=1
    return h[:189],h[189:]
def run(job):
    label,p=job
    x,z=arrays(p)
    a=solve(x,z,'X')
    w=[sorted(a['witness'])]
    if len(w[0])>=12:w.append(sorted(solve(x,z,'Z')['witness']))
    return label,a['k'],w
def verify(save=False):
    tasks=list(instances())
    f=D/'three.jsonl'
    if save:
        with ThreadPoolExecutor(4)as pool,open(f,'w')as fp:
            for ans in pool.map(run,tasks): print(json.dumps(ans),file=fp,flush=True)
    r=[];stats=Counter();mx=Counter()
    for (s,p),(t,k,w) in zip(tasks,map(json.loads,open(f)),strict=True):
        x,z=arrays(p)
        assert s==t and k==graph(x,z)['k'] and 1<=len(w)<=2
        for (_,c,stab),u in zip(sectors(x,z),w):support(c,stab,u)
        d=min(map(len,w));stats[k]+=1;mx[k]=max(mx[k],d)
        r.append((378,k,d))
    old=set(census())|set(map(release.codekey,release.products()))
    new=[p for p in frontier(set(r)|old)if p not in old and p[2]>=12]
    print('noncyclic covers',len(tasks),stats,mx,new,flush=True)
    assert not new
if __name__=='__main__':
    print('intercept dim',Counter(0 if z is None else z['nv']for s,sign,z in families()),flush=True)
    if 'info' not in sys.argv:verify('save'in sys.argv)
