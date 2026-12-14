"""Move hook witnesses between orders via checked isomorphisms.
Every transported word is verified again on physical coordinates.
"""
from hybrid_select import *
from voltage_iso import lifts
import os,math
@lru_cache(8)
def permute(name):
    d,C,S,L,m,sets,Ms=case(name,'X');s=m//L
    H={'X':S,'Z':C}
    perms=[]
    for phi,flip,sign,delta in lifts(d['spec'],d['spec']):
        def move(u,t,edge):
            return (delta[u]+sign*t+(int(flip)+(sign-1)//2)*edge)%L
        sites=np.arange(m*2)
        for a in range(2*s):
            u=(a+s)%(2*s);v=phi[u]
            for t in range(L):
                sites[a*L+t]=(v+s)%(2*s)*L+move(u,t,int(a>=s))
        assert sorted(sites.tolist())==list(range(m*2))
        for key in 'XZ':
            b=int(key=='Z');target='XZ'[b^flip]
            rows=[phi[b*s+i]%s*L+move(b*s+i,t,b)for i in range(s)for t in range(L)]
            assert np.array_equal(H[target][rows][:,sites],H[key])
        perms.append((flip,sites))
    return perms
def selected(name,key):
    # Seed words from files with a QEDist proof or an audited bare order.
    p=SCAN/name
    for rec in read(p/f'cover_{key}.json')['witnesses']:
        if rec:yield rec
    for f in sorted((DIR/name/key).glob('*.json')):
        if f.name.startswith('iso-'):continue
        u=read(f)
        if u['d']<load_doc(name)['d']:yield u['support'],u['hooks']
def bankwords(name):
    d=load_doc(name);n=d['n'];out={}
    for key in 'XZ':
        d,C,S,L,m,sets,Ms=case(name,key)
        terms={tuple(v):(i//L,j)for i,o in enumerate(sets)for j,v in o.items()}
        found={}
        for source in 'XZ':
            words={json.dumps(rec)for rec in selected(name,source)}
            for flip,perm in permute(name):
                if (source!=key)!=flip:continue
                for txt in sorted(words):
                    a,h=json.loads(txt)
                    w=sorted(int(perm[t])for t in a)
                    links=[sorted([int(perm[i]),int(perm[j])])for i,j in h]
                    labels=sorted(terms[tuple(v)]for v in links)
                    label=(len(w),tuple(labels));p=set(w)
                    if label in found:continue
                    for q in links:p.symmetric_difference_update(q)
                    support(C,S,sorted(p))
                    found[label]=dict(name=name,key=key,d=len(w)+len(links),support=w,hooks=links,needed=labels)
        out[key]=list(found.values())
    return out
def transfer_all(name):
    for key,v in bankwords(name).items():
        p=DIR/name/key;added=0
        d,C,S,L,m,sets,Ms=case(name,key)
        terms={tuple(v):(i//L,j)for i,o in enumerate(sets)for j,v in o.items()}
        for u in v:
            assert u['d']<d['d']
            w=set(u['support'])
            for pair in u['hooks']:w.symmetric_difference_update(pair)
            used=sum(t in terms for t in combinations(sorted(w),2))
            if math.comb(used,len(w)-d['d']+1)>60000:continue
            h=hashlib.sha256(json.dumps([len(u['support']),u['needed']]).encode()).hexdigest()[:15]
            path=p/('iso-'+h+'.json')
            if not path.exists():
                tmp=path.with_suffix('.tmp')
                put(tmp,u);tmp.replace(path);added+=1
        print(name,key,'types',len(v),'added',added,flush=True)
        print(recommend(name,key,True)[:1],flush=True)
if __name__=='__main__':
    for name in (PEAK,NEXT):transfer_all(name)
