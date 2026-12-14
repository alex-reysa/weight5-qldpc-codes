"""Transport explicit low-cost extended words across orderings which contain
their two-qubit hooks. This can reject an ordering before running a solver."""
from matching import *
from cubic_upper import support
from collections import Counter

def schedule(name,key,choice):
    doc=load_doc(name);x,z,s=bare_lr(doc)
    choose_cubic_matching(x,z,s,key,choice)
    c,S=(z,x) if key=='X' else (x,z)
    ce,se,h=bare.extension(s,c,S,key)
    return ce,se,[tuple(v.nonzero()[0].tolist())for v in h]
def transfer(name,key,save=False,verify=False):
    doc=load_doc(name);n=doc['n'];L=doc['spec']['L']
    choices=matchings(doc,key);p=SCAN/name
    bounds=[doc['d']]*len(choices);words=[None]*len(choices)
    def generate():
        for file in sorted(p.glob(f'lr_*_{key}.json'))+sorted((p/'match').glob(key+'_*.json')):
            r=read(file)
            if r['d']>=doc['d']:continue
            if file.parent.name=='match':
                ce,se,h=schedule(name,key,r['choice'])
            else:
                x,z,s=bare_lr(doc,r['choice']);c,st=(z,x)if key=='X' else(x,z)
                ce,se,H=bare.extension(s,c,st,key);h=[tuple(w.nonzero()[0].tolist())for w in H]
            w=r['proof']['witness'];support(ce,se,w)
            yield [i for i in w if i<n],[h[i-n]for i in w if i>=n]
    def path():return p/f'cover_{key}.json'
    saved=read(path()) if verify else None
    if not verify:
        x,z,s=bare_lr(doc);H=(x if key=='X'else z)
        maprows={}
        for i,row in enumerate(H):
            cols=[j//L for j in np.flatnonzero(row)if (j<n//2)==(key=='X')]
            assert len(cols)==3
            for j,k in itertools.combinations(cols,2):
                a=min(j,k);b=max(j,k)
                # A row pair may share two column fibres, so key by the
                # actual pair of sites and retain all possible matches.
                left=[int(u)for u in np.flatnonzero(row)if u//L==a][0]
                right=[int(u)for u in np.flatnonzero(row)if u//L==b][0]
                oth=next(q for q in cols if q not in (a,b))%(n//(2*L))
                maprows.setdefault((left,right),set()).add((i//L,oth))
        for d,h in generate():
            need=[maprows[t]for t in h if t in maprows]
            left=len(d)+len(h)
            for j,M in enumerate(choices):
                if left>=bounds[j] or not all(any(M[p]==q for p,q in group) for group in need):continue
                bounds[j]=left;words[j]=d,h
    else:words=saved['witnesses']
    for j,v in enumerate(words):
        if v is None:continue
        d,h=v;ce,se,fields=schedule(name,key,choices[j]);ind={p:i+n for i,p in enumerate(fields)}
        w=list(d)+[ind[tuple(p)] for p in h];support(ce,se,w)
        bounds[j]=len(w)
    out=dict(name=name,key=key,choices=choices,upper=bounds,witnesses=words)
    if save:put(path(),out)
    if verify:assert out==saved
    print(name,key,len(choices),Counter(bounds),'open',[j for j,u in enumerate(bounds)if u==doc['d']],flush=True)
    return bounds
if __name__=='__main__':
    for name in sys.argv[1:]:
        for key in 'XZ':transfer(name,key,True)
