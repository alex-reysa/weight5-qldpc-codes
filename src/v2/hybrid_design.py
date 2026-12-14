"""Combine full-distance sector schedules using checked CSS symmetries."""
from hybrid_orbit import *
from hybrid_clock import cp
import math,time
def solved(name):
    for k in 'XZ':
        for file in (DIR/name/k).glob('*.json'):
            if file.name.startswith(('iso-','cut')):continue
            obj=read(file)
            if -1 not in obj['choice']and obj['d']==load_doc(name)['d']:
                yield k,obj
def options(name):
    d,C,S,L,m,sets,Ms=case(name,'X')
    status={'X':set(),'Z':set()}
    for key,rec in solved(name):
        c0,s0,hs0,_=extension(name,key,rec['choice'])
        for flip,sites in permute(name):
            target='XZ'['XZ'.index(key)^flip]
            H={tuple(sorted([int(sites[t])for t in q]))for q in hs0}
            d,C,S,L,m,sets,Ms=case(name,target)
            opt=[]
            for t in range(0,m,L):
                use=[v for v,q in sets[t].items()if q in H]
                if not use:opt.append(-2)
                else:
                    assert len(use)==2 and -1 in use
                    opt.append(max(use))
            assert any(all(v==-2 or b==v for b,v in zip(W,opt))for W in Ms)
            c,s,h,_=extension(name,target,opt)
            assert set(h)==H
            status[target].add(tuple(opt))
    return {k:list(map(list,sorted(v)))for k,v in status.items()}
def synth(name,save=False,maxdepth=0,limit=6):
    pairs=options(name);print(name,pairs,flush=True)
    if not pairs['X']:return
    items=[dict(X=a,Z=b) for a,b in product(pairs['X'],pairs['Z'])]
    items.sort(key=lambda v:sum(row.count(-2)for row in v.values()))
    b=len(items[0]['X'])
    lower=math.ceil((14*b+9*sum(row.count(-2)for row in items[0].values()))/(2*b+maxdepth))
    for t in range(lower,17):
        rec=[]
        for opts in items:
            d=cp(name,opts,t,limit,maxdepth,True)
            if d is not None:
                length=max(g['t']+7+2*g['flag']for a in d['clock'].values()for g in a)
                rec.append((length,d))
                if length<=13:break
        if not rec:continue
        span,ans=min(rec,key=lambda a:a[0])
        print('chosen',t,span,ans['choice'],flush=True)
        if save:
            dest=DIR/name/'design.json'
            if dest.exists():assert read(dest)==ans
            else:put(dest,ans)
            for k in 'XZ':
                if 'skip'in sys.argv:continue
                row=exercise(name,k,ans['choice'][k])
                assert row['d']==load_doc(name)['d']
        return ans
if __name__=='__main__':synth(sys.argv[1],'save'in sys.argv)
