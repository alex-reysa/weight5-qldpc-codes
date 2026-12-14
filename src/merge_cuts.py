"""Combine distant individually valid deletions and repair exact counterexamples."""
import json,sys,time
from squares import *
def run():
    t=time.monotonic()
    label=sys.argv[1]
    options=[]
    for line in (root/'last_cuts.log').read_text().splitlines()[:int(sys.argv[2])]:
        if ' True ' in line:
            a,q=line.split()[:2];options.append((a,int(q)))
    # One choice per site. Spread the changes along each boundary.
    def xy(q):return divmod(q%256,16)
    def gap(a,q):
        i,j=xy(q)
        return min((abs(i-xy(p)[0])+abs(j-xy(p)[1])+(b!=a)*4 for b,p in selected),default=99)
    selected=[]
    while options:
        a,q=max(options,key=lambda v:gap(*v))
        if gap(a,q)<int(sys.argv[3]):break
        selected.append((a,q));options=[v for v in options if v[1]!=q]
    print('initial',selected,flush=True)
    spec=json.loads((root/'clean16.spec').read_text());initial=spec['cuts'][:]
    while True:
        spec['cuts']=initial[:];x,z,pos=build(spec);labels=list(range(512))
        for a,q in initial:labels.remove(q)
        steps=[]
        for a,q in selected:
            j=labels.index(q);out=shorten(x,z,pos,j,a,4,4,8)
            if out is None:continue
            C=x if a=='X' else z;pivot=C[np.flatnonzero(C[:,j])[0]]
            steps.append((a,q,j,pivot))
            spec['cuts'].append([a,q]);labels.pop(j);pos=np.delete(pos,j,axis=0);x,z=out
        n=len(pos);assert n-fast.rank(x)-fast.rank(z)==18
        doc=dict(schema='cssdist.code.v1',name=label,n=n,hx=sparse(x),hz=sparse(z))
        for sector in 'xz':
            res=rust(doc,sector,label,18)
            if (res.get('distance_lower_bound') or 0)>=19:continue
            assert res['witness_verified'];v=np.zeros(n,np.uint8);v[res['witness']]=1
            for a,q,j,pivot in reversed(steps):
                v=np.insert(v,j,0)
                if a.lower()!=sector and pivot@v%2:
                    selected.remove((a,q));break
            else:raise ValueError()
            print(label,n,sector,len(res['witness']),a,q,time.monotonic()-t,flush=True)
            break
        else:break
    print('passed',label,n,spec['cuts'][len(initial):],time.monotonic()-t,flush=True)
    (root/(label+'.spec')).write_text(json.dumps(spec))
    doc['witnesses']={}
    for sector in 'xz':
        ans=rust(doc,sector,label)
        assert ans['witness_verified'] and ans['exact_distance']>=19
        doc['witnesses'][sector.upper()]=[ans['witness']]
        (root/f'{label}.{sector}.json').write_text(json.dumps(ans))
    (root/f'{label}.json').write_text(json.dumps(doc))
    print('FINAL',label,n,{s:len(v[0]) for s,v in doc['witnesses'].items()},time.monotonic()-t)
if __name__=='__main__':run()
