"""Matched statistics and compact tables, derived from the verified trial counts."""
from paper_assets import MC,enc,line,table,put
from stats import rates,csvout,MODELS,PGRID
from scipy.special import betaincinv
from scipy.stats import binomtest
from collections import defaultdict,Counter
from itertools import product
import sys,math,json

DW=tuple(range(12,23))
REFERENCE={12,14,15,16,18,19,20,22}
WINDOWS=[(.002,.004),(.0015,.003),(.0008,.005)]
def risk(h,n,d,c,alpha=.05):
    l=0.0 if h==0 else float(betaincinv(h,n-h+1,alpha*.5))
    u=1.0 if h==n else float(betaincinv(h+1,n-h,1.-alpha*.5))
    def lift(p):return -math.expm1(math.log1p(-p)*c/d)if p<1 else 1.0
    return lift(h/n),lift(l),lift(u)
def finite(data,save,filename='slopes',num_config=115):
    curves=defaultdict(dict)
    for row in data:
        d,b,m=int(row['rounds']),row['basis'],row['model']
        a=row['code'],row['schedule'],d,int(row['d_circ']),int(row['K']),int(row['copies']),b,m
        k=float(row['p']);assert k not in curves[a]
        curves[a][k]=int(row['block_failures']),int(row['block_shots'])
    out=[]
    for (name,s,d,dc,K,c,b,m),q in curves.items():
        assert sorted(q)==list(PGRID)
        for scale,blocks in [('block',1),('matched',c)]:
            for low,high in WINDOWS:
                e=[risk(*q[p],d,blocks,.025) for p in (low,high)]
                den=math.log(high/low)
                def sl(a,b):
                    if a==0:return '-inf'
                    if b==0:return '+inf'
                    return math.log(a/b)/den
                counts=[q[p][0]for p in (low,high)]
                signal='zero' if min(counts)==0 else 'saturated' if any(h==n for h,n in (q[low],q[high])) else 'interior'
                out.append(dict(code=name,schedule=s,rounds=d,d_circ=dc,basis=b,model=m,normalization=scale,
                    logical_bits=K*blocks//c,copies=blocks,p_low=low,p_high=high,fail_low=q[low][0],
                    total_low=q[low][1],fail_high=q[high][0],total_high=q[high][1],risk_low=e[0][0],
                    risk_high=e[1][0],status=signal,slope=sl(e[1][0],e[0][0])if signal=='interior' else '',
                    lower=sl(e[1][1],e[0][2]),upper=sl(e[1][2],e[0][1])))
    assert len(out)==num_config*4*6
    csvout(MC/(filename+'.csv'),out,save)
    return out

def shortest(raw):
    # Select the shortest full-distance schedule at each code using the
    # certified clocks only. A footprint tie is resolved by schedule name.
    names={}
    for v in table(MC/'hardware.csv')+table(MC/'residue_hardware.csv'):
        if int(v['matched_dc'])!=1:continue
        name=v['code']
        at=int(v['ticks']),int(v['hardware']),v['schedule']
        names[name]=min(at,names.get(name,at))
    ans=[]
    for x in raw:
        if x['schedule']!=names[x['code']][2]:continue
        assert int(x['d_circ'])==int(x['rounds'])
        ans.append(x)
    assert len(ans)==len(names)*28 and len(names)==30
    return ans

def anchor(data):
    groups=defaultdict(dict)
    for v in data:
        if float(v['p'])!=.003:continue
        name=v['code'];d=int(v['rounds'])
        flag='new' if name==v['target'] else 'patch'if name.startswith('rot')else 'reference'
        groups[d,flag][v['basis'],v['model']]=v
    return groups

def value(v,fac=1e3):
    h,n=int(v['block_failures']),int(v['block_shots'])
    if not h:return '$<'+format(float(v['high'])*fac,'.3g')+'$'
    if h==n:return r'$1000^{*}$'
    return format(float(v['p_L'])*fac,'.3g')
def idlabel(v):
    q=v['code'];s=v['schedule']
    if q.startswith('rot'):return 'Rotated'
    if q.startswith('ibm'):prefix='Gross'
    elif q.startswith('prior'):prefix='Prior '+q[5:]
    else:prefix='LP '+q.split('_')[1]
    return prefix
def summary(g,save):
    lines=[]
    for d in DW:
        if lines:lines.append(r'\addlinespace[3pt]'+'\n')
        for j,kind in enumerate(('new','reference','patch')):
            if kind=='reference' and d not in REFERENCE:continue
            z=g[d,kind];v=z['Z','standard']
            K=v['K'];s=v['schedule']
            clock={'full21':'Refined 7','full22':'Refined 7','selective10':'Selective 10','bare7':'Bare 7','flag9':'Flag 9','rot':'Patch','flag':'Flag','bare':'Bare'}[s]
            vals=[value(z[b,m])for m in ('standard','si1000')for b in 'XZ']
            assert all('e'not in t for t in vals)
            lines.append(line(d if j==0 else '',K if j==0 else '',idlabel(v),clock,enc(int(v['hardware'])),v['ticks'],*vals))
    put('generated/shortest.tex',''.join(lines),save)
    return lines

def intervals(g,save):
    # Include every code in the main design, including the patch-only controls.
    assert set(g)=={(d,t) for d in DW for t in ('new','patch')}|{(d,'reference') for d in REFERENCE}
    tests=len(g)*4
    assert tests==120
    out=[]
    for d,kind in sorted(g):
        for b,m in product('XZ',('standard','si1000')):
            row=g[d,kind][b,m];a,n=int(row['block_failures']),int(row['block_shots'])
            R,lo,hi=risk(a,n,d,int(row['copies']),.05/tests)
            assert abs(R-float(row['p_L']))<1e-12
            out.append(dict(rounds=d,basis=b,model=m,series=kind,code=row['code'],schedule=row['schedule'],
                   p=.003,K=int(row['K']),hardware=int(row['hardware']),ticks=int(row['ticks']),
                   failures=a,shots=n,p_L=R,point_low=float(row['low']),point_high=float(row['high']),
                   simultaneous_low=lo,simultaneous_high=hi))
    csvout(MC/'fixed_comparison.csv',out,save)
    idx={(v['rounds'],v['basis'],v['model'],v['series']):v for v in out}
    counts=Counter()
    for d,b,m in product(DW,'XZ',('standard','si1000')):
        a=idx[d,b,m,'new']
        for k in ('patch','reference'):
            if k=='reference' and d not in REFERENCE:continue
            r=idx[d,b,m,k]
            assert a['K']==r['K']
            label='below' if a['simultaneous_high']<r['simultaneous_low']else 'above' if a['simultaneous_low']>r['simultaneous_high']else 'overlap'
            counts[k,label]+=1
    print('120 simultaneous intervals at 0.003',counts,flush=True)
    return out
def slopes_table(data,short,save):
    # Secant through two interior estimates only. Report infinite confidence
    # limits in the source table even where an estimate is absent.
    index={(v['code'],v['schedule'],v['basis'],v['model']):v for v in data
        if v['normalization']=='matched' and v['p_low']==.002}
    def fmt(v):
        if v['status']!='interior':return '--'
        s,l,u=[v[k]for k in ('slope','lower','upper')]
        return f'{s:.2f} [{l:.2f}, {u:.2f}]'
    lines=[]
    for d in DW:
        z=short[d,'new']['Z','standard'];name=z['code'],z['schedule']
        lines.append(line(d,idlabel(z),*(fmt(index[(*name,b,m)]) for m in ('standard','si1000') for b in 'XZ')))
    put('generated/slopes.tex',''.join(lines),save)
def paired(save):
    # Two-sided exact McNemar test per contrast. All 384 null hypotheses
    # belong to the same Holm family, including zero discordances.
    records=table(MC/'osd_paired.csv');assert len(records)==512
    keys=['code','schedule','basis','model','p','rounds','seed']
    idx={(tuple(v[k]for k in keys),int(v['order'])):v for v in records}
    tests=[]
    for (key,j),v in sorted(idx.items()):
        if not j:continue
        u=idx[key,0];a,b=int(v['rescued']),int(v['spoiled']);n=int(v['shots'])
        assert int(v['failures'])-int(u['failures'])==b-a and n==4096
        p=float(binomtest(a,a+b).pvalue)if a+b else 1.
        assert abs(float(v['paired_p'])-p)<1e-12
        tests.append(dict(zip(keys,key),order=j,shots=n,baseline=int(u['failures']),failures=int(v['failures']),
            rescued=a,spoiled=b,delta=(b-a)/n,paired_p=p))
    assert len(tests)==384
    step=0.
    for i,r in enumerate(sorted(tests,key=lambda w:w['paired_p'])):
        step=max(step,min(1.,(len(tests)-i)*r['paired_p']))
        r['holm_p']=step
    # Check the concrete sensitivity examples in the paper.
    peak=max((v for v in tests if v['order']==2),key=lambda v:abs(v['delta']))
    assert [peak[k]for k in ['code','schedule','basis','model','p','baseline','failures']]==['qc_400_8_19','flag','X','standard','0.003',2264,1120]
    ranking=defaultdict(dict)
    for (key,order),v in idx.items():
        if v['code'] in ('clp_360_6_20','prior288')and v['schedule']=='flag':
            nc=2 if v['code']=='clp_360_6_20'else 3
            ranking[v['p'],v['model'],v['basis'],order][nc]=1-(1-int(v['failures'])/4096)**(nc/20)
    assert len(ranking)==32 and all(c[2]<c[3] for k,c in ranking.items()if k[0]=='0.003')
    assert sorted(k for k,c in ranking.items()if c[2]>c[3])==[('0.005','si1000','Z',0)]+[('0.005','standard','X',j) for j in [2,3,4]]
    csvout(MC/'osd_contrasts.csv',tests,save)
    lines=[]
    for j in (2,3,4):
        a=[v for v in tests if v['order']==j]
        assert len(a)==128
        lo=sum(v['holm_p']<=.05 and v['delta']<0 for v in a)
        hi=sum(v['holm_p']<=.05 and v['delta']>0 for v in a)
        sums=[enc(sum(v[k]for v in a))for k in ('baseline','failures','rescued','spoiled')]
        peak=max(abs(v['delta']) for v in a)
        lines.append(line(j,*sums,lo,hi,f'{100*peak:.2f}'))
    put('generated/cs.tex',''.join(lines),save)
    print(''.join(lines))
    return tests
def mask_panel(save):
    # Secondary analysis. Reuse all distance-16 controls and their original
    # one-block counts. This family is separate from the 120 primary intervals.
    from marks_mc import NAME
    raw=table(MC/'marks_matched.csv')
    assert len(raw)==644 and {int(v['K'])for v in raw}=={24}
    slopes=finite(raw,save,'marks_slopes',23)
    label={(NAME,'free7'):'Mask 7',(NAME,'cycle11'):'Cycle 11',(NAME,'flag9'):'Mask flag 9',
           ('clp_320_8_16_small','bare7'):'LP 320',('prior192','flag9'):'Prior 192',('rot16','rot'):'Rotated'}
    groups=defaultdict(dict)
    cases=[]
    for q in raw:
        j=q['code'],q['schedule']
        if j not in label or float(q['p'])!=.003:continue
        assert int(q['d_circ'])==int(q['rounds'])==16
        b,m=q['basis'],q['model']
        groups[j][b,m]=q
        h,n,c=map(int,(q['block_failures'],q['block_shots'],q['copies']))
        R,lo,hi=risk(h,n,16,c,.05/24)
        assert abs(R-float(q['p_L']))<1e-12
        cases.append(dict(q,simultaneous_low=lo,simultaneous_high=hi))
    assert len(cases)==len(label)*4==24
    csvout(MC/'marks_comparison.csv',cases,save)
    lines=[]
    for j,name in label.items():
        z=groups[j]
        v=z['Z','standard']
        lines.append(line(name,v['copies'],enc(int(v['hardware'])),v['ticks'],enc(int(v['qubit_ticks'])),
                     *(value(z[b,m]) for m in ('standard','si1000')for b in 'XZ')))
    put('generated/mask-comparison.tex',''.join(lines),save)
    print('mask slopes',Counter(v['status']for v in slopes),flush=True)
    return cases

def coverage(rows,save):
    """Check the exact 1- and d-round certificates behind every sampled clock."""
    sets=defaultdict(dict)
    for row in table(MC.parent/'circuit/schedule_summary.csv'):
        key=row['code'],row['schedule']
        r=int(row['rounds'])
        assert r not in sets[key]
        sets[key][r]=row
    counts=defaultdict(list)
    for row in rows:
        counts[row['code'],row['schedule']].append(row)
    assert set(counts)<=set(sets)
    out=[]
    for key,certs in sorted(sets.items()):
        a=certs[1];d=int(a['d']);assert set(certs)=={1,d}
        b=certs[d]
        for field in ('n','k','d','qubits','d_Xmem','d_Zmem'):
            assert a[field]==b[field]
        dc=min(int(b['d_Xmem']),int(b['d_Zmem']))
        v=counts.get(key,[])
        if v:
            assert len(v)==28
            assert {(r['basis'],r['model'],float(r['p']))for r in v}==set(product('XZ',MODELS,PGRID))
        for r in v:
            assert (int(r['d_circ']),int(r['rounds']))==(dc,d)
            assert r['physical']==b['qubits'] and r['ticks']==b['ticks'] and r['k']==b['k']
        out.append(dict(code=key[0],schedule=key[1],n=b['n'],k=b['k'],d=d,d_circ=dc,
                        full=int(d==dc),physical=b['qubits'],one_ticks=a['ticks'],ticks=b['ticks'],
                        cells=len(v),trials=sum(int(r['block_shots'])for r in v)))
    assert len(out)==137 and len(counts)==127
    assert sum(r['trials']for r in out)==276692992
    csvout(MC/'coverage.csv',out,save)
    return dict(certified=len(out),preserving=sum(r['full']for r in out),
                testedfull=sum(r['full']for r in out if r['cells']))

def accounting(main,comparisons,maskcases,save):
    """Report unique cells once, even when a second comparison reuses a control."""
    from marks_mc import NAME
    from codes import read,put as put_json
    mask=[v for v in table(MC/'marks_matched.csv') if v['code']==NAME]
    rows=main+mask
    keys=[(v['code'],v['schedule'],v['basis'],v['model'],float(v['p']))for v in rows]
    assert len(set(keys))==len(keys)==3556
    assert len({k[:2]for k in keys})==127
    counts=[(int(v['block_failures']),int(v['block_shots'])) for v in rows]
    shots=sum(n for h,n in counts)
    assert shots==276692992 and all(0<=h<=n for h,n in counts)
    out=dict(configurations=127,cells=len(keys),trials=shots,zero=sum(h==0 for h,n in counts),
             saturated=sum(h==n for h,n in counts),minimum=min(n for h,n in counts),
             maximum=max(n for h,n in counts))
    out.update(coverage(rows,save))
    index={(r['rounds'],r['model'],r['basis'],r['series']):r for r in comparisons}
    contrasts=[]
    def compare(family,x,y):
        lo=x['simultaneous_low']-y['simultaneous_high']
        hi=x['simultaneous_high']-y['simultaneous_low']
        diff=float(x['p_L'])-float(y['p_L'])
        assert lo<=diff<=hi
        contrasts.append(dict(family=family,d=int(x['rounds']),model=x['model'],basis=x['basis'],
            K=int(x['K']),p=.003,code=x['code'],schedule=x['schedule'],control=y['code'],
            control_schedule=y['schedule'],difference=diff,simultaneous_low=lo,simultaneous_high=hi,
            separation='below'if hi<0 else 'above' if lo>0 else 'overlap'))
    for d,m,b in product(DW,MODELS,'XZ'):
        for case in ('patch','reference'):
            if case=='reference' and d not in REFERENCE:continue
            family='gross' if case=='reference' and d==12 else case
            compare(family,index[d,m,b,'new'],index[d,m,b,case])
    for m,b in product(MODELS,'XZ'):
        candidates=[r for r in maskcases if r['model']==m and r['basis']==b]
        best,=[r for r in candidates if r['schedule']=='free7']
        for v in candidates:
            if v is not best:compare('mask',best,v)
    assert Counter(v['family']for v in contrasts)==dict(reference=28,gross=4,patch=44,mask=20)
    csvout(MC/'contrasts.csv',contrasts,save)
    for family in ('reference','gross','patch','mask'):
        q=Counter(v['separation'] for v in contrasts if v['family']==family)
        out[family]={k:q[k] for k in ('below','above','overlap')}
    dest=MC/'accounting.json'
    if save:put_json(dest,out)
    assert read(dest)==out
    values={k:enc(v)for k,v in out.items()if isinstance(v,int)}
    for fam in ('reference','gross','patch'):
        for k,v in out[fam].items():values[fam+k]=str(v)
    put('generated/study.tex',''.join(r'\newcommand{\study'+k+'}{'+v+'}\n'for k,v in values.items()),save)
    print('Unique sampling and simultaneous comparisons',out,flush=True)

def verify(save=False):
    data=table(MC/'all_matched.csv')
    assert len(data)==3220 and sum(int(x['block_shots']) for x in data)==252116992
    extra=table(MC/'residue_matched.csv')
    assert len(extra)==84 and sum(int(x['block_shots'])for x in extra)==4718592
    data=data+extra
    selected=shortest(data)
    # CSV input is already decimal-normalized by expanded_stats.
    csvout(MC/'shortest.csv',selected,save)
    g=anchor(selected)
    summary(g,save);comparisons=intervals(g,save)
    slopes=finite(data,save,num_config=118)
    slopes_table(slopes,g,save)
    paired(save)
    maskcases=mask_panel(save)
    accounting(data,comparisons,maskcases,save)
    print('slopes',Counter(v['status']for v in slopes),flush=True)
    print('PASS tables of rates, finite-window slopes and paired sensitivity',flush=True)
if __name__=='__main__':verify('save'in sys.argv)
