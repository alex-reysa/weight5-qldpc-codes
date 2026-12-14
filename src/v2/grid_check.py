"""A simultaneous sensitivity check for every tested physical error probability.

Use the 3,556 single-block cells once each. Derived contrasts may share
an arbitrary number of cells. No extra independent observations are implied.
"""
from collections import Counter,defaultdict
from itertools import product
import sys
from audit_rates import data,key,bisect_exact
from memory_results import risk
from paper_assets import put,line
from stats import csvout,MC,MODELS,PGRID

LABELS={'reference':'Prior weight five','gross':'Gross','patch':'Rotated',
        'mask':'Mask vs. other codes','dedicated':'Dedicated 9',
        'shared':'Shared 14','recycled':'Recycled 16','selective':'Selective'}
CLASSES={'reference':7,'gross':1,'patch':11,'mask':3,'dedicated':6,
         'shared':6,'recycled':6,'selective':3}
MASK='mask_252_6_16'
HEAD=('qc_300_8_15','clp_360_8_18','clp_360_6_20','qc_378_6_21','qc_396_6_22',MASK)


def pairs():
    """Select clocks by cost and certificates, before reading any counts."""
    main=data('hardware')+data('residue_hardware')
    mask=data('marks_hardware')
    samples={(v['code'],v['schedule']):v for v in main+mask if v['code']==MASK or v['target']!=MASK}
    assert len(samples)==127
    def first(rows):
        by_code=defaultdict(list)
        for v in rows:
            if v['d_circ']==v['rounds']:by_code[v['code']].append(v)
        return {n:min(q,key=lambda v:(int(v['ticks']),int(v['hardware']),v['schedule'])) for n,q in by_code.items()}
    a,b=first(main),first(mask)
    assert len(a)==30 and len(b)==4
    plan=[]
    for n,v in a.items():
        if v['code']==v['target']:continue
        family='patch' if n.startswith('rot') else 'gross' if n.startswith('ibm') else 'reference'
        plan.append((family,a[v['target']],v,int(v['K'])))
    assert (b[MASK]['schedule'],b['prior192']['schedule'],b['clp_320_8_16_small']['schedule'])==('free7','flag9','bare7')
    for n,v in b.items():
        if n!=MASK:plan.append(('mask',b[MASK],v,24))
    for n in HEAD:
        x=b[n] if n==MASK else a[n]
        assert x['schedule'] in ('bare7','free7','full21','full22')
        for family,id0 in [('dedicated','flag9'),('shared','shared14'),
                           ('recycled','recycled16'),('selective','cycle11'if n==MASK else 'selective10')]:
            if (n,id0) in samples:plan.append((family,x,samples[n,id0],int(x['k'])))
    assert Counter(group for group,*_ in plan)==CLASSES
    assert len({(v['code'],v['schedule'],q['code'],q['schedule'])for g,v,q,K in plan})==43
    for g,x,y,K in plan:
        assert x['d_circ']==y['d_circ']==x['rounds']==y['rounds']
        if x['code']==y['code']:
            assert int(x['physical'])<=int(y['physical']) and int(x['ticks'])<int(y['ticks'])
        else:assert x['K']==y['K']==str(K)
    return plan


def report(tests,save):
    rows=[]
    for g,label in LABELS.items():
        if g=='dedicated':rows.append(r'\midrule'+'\n')
        chunks=[]
        for m in MODELS:
            v=Counter(t['separation']for t in tests if t['model']==m and t['family']==g)
            n=sum(v.values())
            assert n==CLASSES[g]*14
            chunks.extend(v[a]for a in ('below','overlap','above'))
        rows.append(line(label,n,*chunks))
    put('generated/grid.tex',''.join(rows),save)
    print(''.join(rows),flush=True)


def check_text(tests,lookup,limits,save):
    """Recompute the post-hoc equal-clock example and check the directions
    quoted in the manuscript. The example uses the original global bands.
    It adds no shots to the design and is outside the 43-pair tabulation.
    """
    rows=[]
    for b,m in product('XZ',MODELS):
        def fixed(code,schedule):
            a=lookup[code,schedule,b,m,.003,14]
            assert int(a['d_circ'])==14 and int(a['k'])==8
            h,n=int(a['failures']),int(a['shots'])
            lo,hi=limits[h,n]
            def per_round(x):return 1-(1-x)**(1/14)
            return dict(code=code,schedule=schedule,ticks=int(a['ticks']),failures=h,shots=n,
                        p_L=per_round(h/n),low=per_round(lo),high=per_round(hi))
        x=fixed('qc_280_8_14','bare')
        y=fixed('prior300','bare')
        z=fixed('prior300','bare7')
        assert x['ticks']==y['ticks']==129 and z['ticks']==101
        assert x['low']<=y['high'] and y['low']<=x['high'] and z['high']<x['low']
        if b=='X' and m=='standard':
            assert [(a['failures'],a['shots'])for a in (x,y,z)]==[(759,32768),(714,32768),(7,8192)]
        rows.append(dict(model=m,basis=b,K=8,p=.003,d_circ=14,**x,
                    **{'prior_'+k:v for k,v in y.items()},**{'short_'+k:v for k,v in z.items()},
                    equal_time_low=x['low']-y['high'],equal_time_high=x['high']-y['low'],
                    shortest_low=x['low']-z['high'],shortest_high=x['high']-z['low']))
    csvout(MC/'distance14_timing.csv',rows,save)
    selected=data('contrasts')
    for q in selected:
        d=int(q['d'])
        if q['family']=='reference':assert q['separation']==('above' if d==14 else 'below')
        if q['family']=='patch':assert (q['separation']=='above')==(d in (12,13,14,17))
        if q['family']=='gross':assert q['separation']=='below'
        if q['family']=='mask':
            expected=('above' if q['model']=='si1000' else 'overlap') if q['control_schedule']=='bare7' else 'below'
            assert q['separation']==expected
    for q in data('fixed_comparison'):
        if q['rounds']!='22' or q['series']!='new':continue
        count=3 if q['model']=='standard' else {'X':370,'Z':424}[q['basis']]
        assert int(q['failures'])==count and int(q['shots'])==32768 and int(q['K'])==12
    one=[q for q in tests if q['code']==q['control_code']]
    prior=[q for q in tests if q['family']=='reference']
    assert Counter(q['separation']for q in one)==dict(below=306,overlap=282)
    assert Counter(q['separation']for q in prior)==dict(below=84,overlap=95,above=17)
    assert {int(q['d_circ'])for q in prior if q['separation']=='above'}=={14}
    print('PASS equal-clock sensitivity at distance 14 and manuscript comparisons',flush=True)


def verify(save=False):
    design=pairs()
    raw=data('rates')
    assert len(raw)==len(set(map(key,raw)))==3556
    alpha=.05/len(raw)
    def counts(v):return int(v['failures']),int(v['shots'])
    limits=bisect_exact(sorted(set(map(counts,raw))),alpha)
    lookup={}
    envelope=[]
    for v in raw:
        h,n=counts(v)
        h0,l,u=risk(h,n,1,1,alpha)
        aa,bb=limits[h,n]
        assert abs(l-aa)<1e-12 and abs(u-bb)<1e-12
        lookup[key(v)]=v
        envelope.append(dict(**{j:v[j]for j in ('code','schedule','rounds','model','basis','p','failures','shots')},
                P_block=h0,global_block_low=l,global_block_high=u))
    csvout(MC/'grid_intervals.csv',envelope,save)
    def summarize(w,K,b,m,p):
        d=int(w['rounds'])
        h0=lookup[w['code'],w['schedule'],b,m,p,d]
        assert all(h0[t]==w[t] for t in ('physical','ticks','d_circ','k'))
        c,rem=divmod(K,int(h0['k']))
        assert not rem
        h,n=counts(h0)
        R,lo,hi=risk(h,n,d,c,alpha)
        return dict(code=w['code'],schedule=w['schedule'],copies=c,
                    qubits=c*int(w['physical']),ticks=int(w['ticks']),
                    failures=h,shots=n,p_L=R,low=lo,high=hi)
    tests=[]
    for g,a,z,K in design:
        for b,m,p in product('XZ',MODELS,PGRID):
            u,v=[summarize(w,K,b,m,p)for w in (a,z)]
            lo,hi=u['low']-v['high'],u['high']-v['low']
            diff=u['p_L']-v['p_L']
            assert lo<=diff<=hi
            sep='below' if hi<0 else 'above' if lo>0 else 'overlap'
            tests.append(dict(family=g,d_circ=a['d_circ'],K=K,model=m,basis=b,p=p,**u,
                              **{'control_'+t:w for t,w in v.items()},
                              difference=diff,global_low=lo,global_high=hi,separation=sep))
    assert len(tests)==1204
    # At p=.003, the same comparisons use the same observations. Expanding
    # the confidence family can only widen the previously published bounds.
    def address(t):return tuple(t[k]for k in ('code','schedule','control','control_schedule','basis','model'))
    old={address(t):t for t in data('contrasts') if t['control']!=MASK}
    assert len(old)==88
    for t in tests:
        if t['p']==.003 and t['code']!=t['control_code']:
            v=old.pop(address(dict(t,control=t['control_code'])))
            assert v['family']==t['family'] and int(v['K'])==t['K']
            assert abs(float(v['difference'])-t['difference'])<1.e-12
            assert t['global_low']<=float(v['simultaneous_low'])+1.e-12
            assert t['global_high']>=float(v['simultaneous_high'])-1.e-12
    assert not old
    csvout(MC/'grid_contrasts.csv',tests,save)
    report(tests,save)
    check_text(tests,lookup,limits,save)
    print('PASS simultaneous checks over 3556 production cells,',len(tests),'matched contrasts',flush=True)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    if 'design'in sys.argv:print('PASS matched clock pairs',len(pairs()))
    else:verify('save'in sys.argv)
