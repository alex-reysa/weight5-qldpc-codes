"""Derive the search accounting from archived worker outputs (no remote access).
A draw, a support assignment and a last-level DFS visit have different units.
"""
from collections import Counter,defaultdict
from itertools import chain
import sys,json
from stats import XDIR,OUT,read,csvout
from paper_assets import enc,line,put
S=OUT/'search'
def integers(path):
    with path.open()as f:
        for x in f:yield list(map(int,x.split()))
def budget(t):return XDIR/t/'out/budget.txt'
def hits(t):return XDIR/t/'out/hits.txt'
def count(p):
    with p.open('rb')as f:return sum(1 for _ in f)
def verify(save=False,trial=False):
    rows=[]
    def add(tag,group,unit,n,screen,y,kept):
        assert n>=y>=kept>=0,(tag,n,y,kept)
        print(tag,group,n,y,kept,flush=True)
        rows.append(dict(run=tag,search=group,unit=unit,inputs=n,filter=screen,passed=y,retained=kept))
    for t in ('q1','q2'):
        cases=set();n=w=0
        for v in budget(t).read_text().splitlines():
            a={k:int(m)for k,m in (u.split('=')for u in v.split())}
            q=tuple(a[k]for k in ('s','L','step','target','seed','thread'))
            assert q not in cases and 0<=q[-1]<4
            cases.add(q);n+=a['draws'];w+=sum(r for k,r in a.items() if k[0]=='d'and k[1:].isdigit())
        assert len(cases)==64
        add(t,'quartets '+t[1],'draws',n,'quartets',w,count(XDIR/t/'out/hits.jsonl'))
    label={'A1':'cyclic multi-root','A2':'bivariate','A3':'square','rect':'rectangular',
           'A4':'short cycles','A5':'multiple edges','A6':'irregular'}
    for t in ('multi','regular','broad','irregL'):
        tasks=read(S/t/'tasks.json');q=defaultdict(Counter);seen=set();keep=Counter()
        for v in budget(t).read_text().splitlines():
            i,h,n,r,*bins=v.split();i,h,n,r=map(int,(i,h,n,r))
            task=tasks[i];assert n==task['draws'] and r>=0 and (i,h)not in seen
            seen.add((i,h));s=task['label'].split('_')[0];q[s]['n']+=n
            for b in bins:
                d,m=map(int,b.split(':'));assert task['goal']<=d<=task['L']
                q[s].update(w=m,k=min(m,task['cap']))
        assert seen=={(i,h) for i in range(len(tasks))for h in range(4)}
        for v in hits(t).read_text().splitlines():keep[tasks[int(v.split()[0])]['label'].split('_')[0]]+=1
        for s,b in sorted(q.items()):
            assert keep[s]==b['k']
            add(t,label[s],'draws',b['n'],'completion',b['w'],b['k'])
    t='mask1';tasks=read(S/'masks'/t/'tasks.json');seen=set();q=defaultdict(Counter)
    for i,h,n,g,w,k in integers(budget(t)):
        task=tasks[i]
        assert (i,h)not in seen and n==(task['budget']+3-h)//4 and 0<=k<=w<=g<=n
        seen.add((i,h));q[task['tag']].update(draws=n,connected=g,pass4=w,saved=k)
    assert seen=={(i,h) for i in range(len(tasks))for h in range(4)}
    assert sum(r['saved'] for r in q.values())==count(hits(t))
    ref=read(S/t/'stats.json')
    for s,b in sorted(q.items()):
        assert all(ref[s][k]==v for k,v in b.items())
        add(t,'mask, '+s,'draws',b['draws'],'joined, no fours',b['pass4'],b['saved'])
    t='coverL';r=[sum(v)for v in zip(*integers(budget(t)))]
    b=Counter()
    for s in read(S/t/'stats.json').values():b.update(s)
    assert r[2:]==[b[k]for k in ('draws','connected','no4','saved')] and count(hits(t))==b['saved']
    add(t,'prime lifts','draws',r[2],'joined, no fours',r[4],r[5])
    if not trial or (S/'ringB/stats.json').exists():
        t='ringB';a=read(S/t/'stats.json');b=a['summary']
        sums=Counter()
        for u in (S/t/'budget.txt').read_text().splitlines():
            _,_,n,w,c,*bins=u.split();n,w,c=map(int,(n,w,c))
            assert sum(int(p.split(':')[1]) for p in bins)==c<=w<=n
            sums.update(draws=n,no4=w,connected=c)
        assert all(b[k]==v for k,v in sums.items()) and count(S/t/'hits.txt')==b['samples']
        add(t+'+patch','Smith lifts','draws',b['draws'],'joined, no fours',b['connected'],b['samples'])
    for t in ('cover5a','irregular','shape'):
        cols=[sum(z)for z in zip(*integers(budget(t)))]
        if t=='cover5a':
            b=read(S/t/'summary.json')['totals']
            assert cols[4:]==[b[k]for k in ('valid','configured','joined','covers','saved')]
            add(t,'mask generation','assignments',cols[4],'covers',cols[7],cols[8])
        else:
            assert len(cols)==7
            if t=='shape':
                add(t,'row bases','graphs',cols[3],'viable bases',cols[5],cols[6])
            else:
                assert count(hits(t))==cols[6]
                add(t,'low degrees','graphs',cols[3]+cols[5],'simple + doubled attempts',cols[4]+cols[5],cols[6])
    t='lowdegree'
    agg=[sum(v) for v in zip(*integers(budget(t)))]
    assert agg[3:]==[23379,21905,232716,232408,5871]and count(hits(t))==300
    add(t,'simple irregular','completions',agg[5],'irregular',agg[6],agg[7])
    t='leaf2'
    if not trial or budget(t).exists():
        import leaf_pair
        rows2=leaf_pair.parse()
        cols=[sum(q)for q in zip(*integers(budget(t)))]
        assert cols[3]==44286084 and cols[7]==len(rows2)
        add(t,'two doubled edges','assignments',cols[3],'arc test',cols[6],cols[7])
    for t in ('csp1','anti1','six10','parallelA','parallelB','four_lower'):
        tags=[t]+{'csp1':['csp1_3'],'four_lower':['four_patch','four_last']}.get(t,[])
        if trial and not all(budget(batch).exists() for batch in tags):continue
        a=list(chain.from_iterable(integers(budget(tag))for tag in tags))
        n=sum(count(hits(tag))for tag in tags)
        if t.startswith('parallel') or t=='four_lower':
            assert all(len(z)==9+z[1]-z[2]for z in a)
            add('+'.join(tags),'four lower'if t=='four_lower'else t,'last-level visits',sum(z[4] for z in a),'six-site test',sum(sum(z[8:])for z in a),n)
        else:
            keys=[tuple(z[:5]) for z in a]
            assert len(set(keys))==len(a)==64*len(set(q[:3]for q in keys))
            add('+'.join(tags),t,'last-level visits',sum(z[6]for z in a),'quartets',sum(z[7]for z in a),n)
    a=Counter()
    for b in rows:
        if b['unit']=='draws':a['B'if b['run'].split('+')[0] in ('ringB','mask1','coverL')else 'A']+=b['inputs']
    print('draw counts',dict(a))
    if trial:return
    csvout(OUT/'search_summary.csv',rows,save)
    blocks=[];last=''
    for b in rows:
        if last!=b['unit']:
            if last:blocks.append(r'\addlinespace[2pt]'+'\n')
            last=b['unit']
        blocks.append(line(b['search'],last,*[enc(b[k])for k in ('inputs','passed','retained')]))
    put('generated/budgets.tex',''.join(blocks),save)
    return a
if __name__=='__main__':verify('save'in sys.argv,'trial'in sys.argv)
