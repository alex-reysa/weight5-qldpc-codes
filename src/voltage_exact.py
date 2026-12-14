from voltage import *
from exact import dense
from squares import rust
from sympy.combinatorics import Permutation,PermutationGroup
from concurrent.futures import ThreadPoolExecutor

def spec(v):
    r=v['r'];a,b=v['shifts']
    g,h=map(lambda x:Permutation([int(i) for i in x]),[lift(p,a,r),lift(q,b,r)])
    G=PermutationGroup(g,h)
    return dict(family='cyclic-CLP',r=r,shifts=v['shifts'],p=p,q=q,order=int(G.order()),
                H=int(G.stabilizer(0).order()),transitive=bool(G.is_transitive()),A='I+P+Q',B=[['I','I'],['I','U']])

def exact(v):
    t=time.monotonic()
    x,z,u=construct(v);n=v['n'];r=v['r']
    label='lift'+str(r)+'_'+str(v['i']);s=spec(v)
    assert s['transitive'] and s['order']==len(u)*s['H'] and s['H']>1
    print(label,s,flush=True)
    perms=[[j*len(u)+int(y) for j in range(4) for y in u]]
    roots=orbit_reps(n,perms,x,z);w={}
    for key,h,stab,start in [('X',z,x,0),('Z',x,z,2)]:
        for i in range(10):
            v0=np.zeros(n,dtype=np.uint8)
            for block in [start,start+1]:v0[block*10*r+i*r:block*10*r+i*r+r]=1
            if not (h@v0%2).any() and fast.rank(np.vstack([stab,v0]))>fast.rank(stab):
                w[key]=[v0.nonzero()[0].tolist()];break
        assert key in w
    doc=dict(schema='cssdist.code.v1',name=label,n=n,hx=sparse(x),hz=sparse(z),symmetry_generators=perms,witnesses=w)
    (out/(label+'.json')).write_text(json.dumps(doc));(out/(label+'.spec')).write_text(json.dumps(s))
    for key in 'xz':
        res=rust(doc,key,label)
        print(label,key,res['exact_distance'],res['witness_verified'],res['wall_s'],flush=True)
        (out/(label+'.'+key+'.json')).write_text(json.dumps(res))
    print('elapsed',time.monotonic()-t,flush=True)

if __name__=='__main__':
    values=list(map(json.loads,open(out/'voltage.jsonl')))
    selected=[v for v in values if v['r']==9][:2]+[v for v in values if v['r']==10][:1]
    selected+=sorted(map(json.loads,open(out/'max.jsonl')),key=lambda v:v['i'])
    with ThreadPoolExecutor(3) as workers:list(workers.map(exact,selected))
