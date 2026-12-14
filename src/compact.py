"""Small permutation hosts for a two-block lift over ten fibres."""
import time,json
import numpy as np
from small_actions import cycle,P,Q,construct,out,base
from actions import closure
from lifts import pair,matrix
from exact import tests,dense
from squares import rust
from refine import sparse
from fast import rank
def define(r,a,b,c):
    i,j,u=construct(r,a,b,c)
    generators=[np.ascontiguousarray(t,dtype=np.int32) for t in (i,j)]
    G=closure(generators)
    assert len({e[0] for e in G})==10*r and len(G)>10*r
    H=[e for e in G if e[0]==0]
    assert len(G)==10*r*len(H) and all(e[u[0]]==u[0] for e in H)
    assert all(np.array_equal(e[u],u[e]) for e in G)
    return dict(family='two-orbit-CLP',p=P,q=Q,r=r,order=len(G),H=len(H),transitive=True,parameters=[a,b,c],
                shifts=[[a*(cycle.index(v)%2) for v in base],[[b,c][cycle.index(v)%2] for v in base]],
                A='I+P+Q',B=[['I','I'],['I','U']])

def create(v,label):
    start=time.monotonic()
    r=v['r'];a,b,c=v['shifts'];spec=define(r,a,b,c)
    i,j,u=construct(r,a,b,c)
    x,z=pair(np.eye(10*r,dtype=np.uint8)^matrix(i)^matrix(j),u)
    n=40*r
    assert n-rank(x)-rank(z)==8
    witness={}
    for key,h,st,block in [('X',z,x,0),('Z',x,z,2)]:
        for m in range(10):
            w=[(l*10+m)*r+h for l in [block,block+1] for h in range(r)]
            if not np.any(h[:,w].sum(1)%2) and np.any(tests(h,st)[:,w].sum(1)%2):
                witness[key]=[w];break
    assert len(witness)==2
    doc=dict(schema='cssdist.code.v1',name=label,n=n,hx=sparse(x),hz=sparse(z),witnesses=witness,
             symmetry_generators=[[l*len(u)+int(y) for l in range(4) for y in u]])
    (out/(label+'.spec')).write_text(json.dumps(spec))
    for key in 'xz':
        result=rust(doc,key,label)
        assert result['witness_verified'] and result['exact_distance']==2*r
        (out/(label+'.'+key+'.json')).write_text(json.dumps(result))
        print(label,key,result['k'],result['exact_distance'],result['wall_s'],flush=True)
    print(label,spec,time.monotonic()-start)
if __name__=='__main__':
    for v in map(json.loads,open(out/'small_actions.jsonl')):
        if v['order']==400 and v['shifts']==[1,2,2]:create(v,'lift400')
