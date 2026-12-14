"""Tables, vector figures and integrity checks for the research paper."""
import csv, json, math, sys, collections, string, io, hashlib
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator,FuncFormatter,LogLocator,NullFormatter,NullLocator
from matplotlib.patches import Rectangle,Patch

ROOT=Path(__file__).resolve().parents[2]
DIR=ROOT/'results/v2'
PAPER=ROOT/'paper'
MC=DIR/'mc'
ABC=string.digits+string.ascii_lowercase+string.ascii_uppercase
COLORS={2:'#685F1B',4:'#9158A2',6:'#006E79',8:'#2359B2',10:'#CA5A04',12:'#9D334F'}
INK='#16283F';GREY='#798492';PLAIN='#CDD3DB';ORANGE='#BF5000';BLUE=COLORS[8];TEAL=COLORS[6]
mpl.rcParams.update({'font.size':8.4,'font.family':'DejaVu Sans','pdf.fonttype':42,
   'axes.titlesize':9.1,'axes.titleweight':'bold','axes.titlelocation':'left',
   'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#919DAC',
   'axes.labelcolor':INK,'text.color':INK,'xtick.color':INK,'ytick.color':INK,
   'xtick.labelsize':7.6,'ytick.labelsize':7.6,'xtick.major.size':2.8,'ytick.major.size':2.8,
   'legend.fontsize':7.5,'legend.frameon':False,'axes.linewidth':.65,'lines.linewidth':1.3,
   'grid.color':'#E1E5EA','grid.linewidth':.55,'axes.axisbelow':True})
def table(f):
    with f.open() as fp:return list(csv.DictReader(fp))
def read(f):return json.loads(f.read_text())
def enc(n):return format(n,',').replace(',',r'\,')
def line(*args):return ' & '.join(map(str,args))+r' \\'+'\n'
def tt(s):return r'\texttt{'+s+'}'
def file(s):return (PAPER/s)
def put(path,data,save):
    f=file(path)
    if isinstance(data,str):data=data.encode()
    if save:f.parent.mkdir(exist_ok=True,parents=True);f.write_bytes(data)
    else:assert f.read_bytes()==data,path
def pdf(name,fig,save):
    out=io.BytesIO()
    fig.savefig(out,format='pdf',metadata={'CreationDate':None,'ModDate':None,'Creator':'qldpc-frontier'})
    plt.close(fig)
    put('figures/'+name+'.pdf',out.getvalue(),save)
def check_columns(P,E,L):
    p=P.split();t=E.split()
    assert len(p)==len(t) and all(len(r)==len(q)==3 for r,q in zip(p,t))
    cols=[[[ord(a)-65, ABC.index(v)]for a,v in zip(r,q)]for r,q in zip(p,t)]
    assert all(0<=i<len(cols) and v<L for c in cols for i,v in c)
    return dict(L=L,s=len(cols),columns=cols)
def generators(save):
    data=read(DIR/'generators.json');projs={};rows=[];S='';T=''
    from release import compressed,load_doc
    source=dict(data)
    for name in ('qc_252_6_15','qc_280_6_16'):
        doc=load_doc(name);assert name not in source
        source[name]=dict(n=doc['n'],k=doc['k'],dx=doc['distances']['X'],dz=doc['distances']['Z'],compact=compressed(doc))
    for name,q in source.items():
        p=q['compact'];L=p['L']
        if 'columns'not in p:continue
        pat=' '.join(''.join(chr(65+i) for i,t in c)for c in p['columns'])
        shifts=' '.join(''.join(ABC[t]for i,t in c)for c in p['columns'])
        assert check_columns(pat,shifts,L)==p
        ind=projs.setdefault(pat,len(projs)+1)
        assert q['n']==2*p['s']*L and q['dx']==q['dz']
        rows.append((q['k'],q['dx'],q['n'],L,ind,shifts))
    for proj,j in projs.items():S+=line(j,len(proj.split()),tt(proj))
    old=None
    for k,d,n,L,i,txt in sorted(rows):
        if old!=k and old:T+=r'\addlinespace[3pt]'+'\n'
        old=k;T+=line(n,k,d,f'{k*d*d/n:.3f}',L,i,tt(txt))
    report=read(DIR/'catalog.json')
    vals={'nfront':len(data),'nprior':len(report['prior']),'ncombined':len(report['combined']),
          'ndrop':len(report['removed']),'nproducts':sum('columns'in w['compact']for w in data.values()),'nscalar':len(rows),'nmasks':sum(v['compact'].get('family')=='masked'for v in data.values()),'nexchange':sum(v['compact'].get('family')=='exchange'for v in data.values())}
    assert len(data)==report['contributed'] and len(rows)==vals['nproducts']+2
    assert set(r[4]for r in rows)==set(range(1,len(projs)+1))
    assert rows and len(rows)==len({r[:3]for r in rows})
    put('generated/totals.tex',''.join(r'\newcommand{'+chr(92)+k+'}{'+str(v)+'}\n'for k,v in vals.items()),save)
    masks=''
    for i,(name,q) in enumerate((t for t in data.items()if t[1]['compact'].get('family')=='masked' and t[0]!='mask_252_6_16')):
        p=q['compact'];assert p['family']=='masked'
        if i:masks+=r'\addlinespace[4pt]'+'\n'
        for j,(key,m) in enumerate([('ex',p['mx']),('ez',p['mz'])]):
            table=[['.']*p['cols']for _ in range(m)]
            for a,b,c in p[key]:
                assert table[a][b]=='.' and 0<=c<p['L']
                table[a][b]=ABC[c]
            tokens=' '.join(''.join(r)for r in table)
            assert [[a,b,ABC.index(c)]for a,row in enumerate(tokens.split()) for b,c in enumerate(row)if c!='.']==sorted(p[key])
            masks+=line(q['n']if not j else '',q['k']if not j else '',q['dx']if not j else '',p['L']if not j else '',
                        '$H_'+('X'if not j else 'Z')+'$',tt(tokens))
    put('generated/masks.tex',masks,save)
    changes=''
    for q in data.values():
        p=q['compact']
        if p.get('family')!='exchange':continue
        for j,word in enumerate(p['marks']):
            assert len(word)==p['L']and set(word)<=set('012')
            changes+=line(q['n']if not j else '',q['dx']if not j else '',p['L']if not j else '',
                          ' '.join(map(str,p['voltage']))if not j else '',j,tt(word))
    put('generated/changes.tex',changes,save)
    put('generated/supports.tex',S,save)
    put('generated/shifts.tex',T,save)
    A=collections.defaultdict(collections.Counter)
    for v in read(DIR/'search/cubic/parallel.json'):
        A[v['projection']].update(v['counts'])
    U=''
    for v,tag in [('a6_5','$s=6$'),('a9_28','$s=9$')]:
        U+=line(tag,*[enc(A[v][k])for k in ['final_level','fours','canonical','sixes']])
    put('generated/parallel.tex',U,save)
def data():
    raw=table(ROOT/'results/public_census.csv')
    assert len(raw)==4996
    def cases(lst):
        return [(int(i['n']),int(i['k']),int(i['d']),float(i['Q']))for i in lst]
    prior=cases([r for r in raw if int(r['max_check'])<=5])
    old=[u for u in prior if u[2]>=12 and 100<=u[0]<=420]
    assert len(prior)==953 and len(old)==49
    new=cases(table(DIR/'frontier.csv'));assert len(new)==read(DIR/'catalog.json')['contributed']
    return prior,old,new
def census(save):
    """Keep the full length and distance distribution visible before filtering."""
    prior,focus,entries=data()
    raw=table(ROOT/'results/public_census.csv')
    others=[(int(t['n']),int(t['k']),int(t['d']),float(t['Q'])) for t in raw if int(t['max_check'])>5]
    remainder=[w for w in prior if w not in focus]
    assert len(others)==4043 and len(remainder)==904
    assert all(3<=n<=1000 and 1<=d<=106 for n,k,d,q in others+prior)
    assert all(1<=d<=39 and 0<q<=13 and abs(k*d*d/n-q)<1.e-6 for n,k,d,q in prior+entries)
    assert (900,182,8)==max(prior,key=lambda t:t[3])[:3]
    assert max(t[3]for t in prior if t[2]>=12)==50/9
    fig,(a,b)=plt.subplots(1,2,figsize=(6.66,2.90))
    fig.subplots_adjust(left=.080,right=.987,bottom=.255,top=.867,wspace=.267)
    a.set_xscale('log')
    a.set_yscale('log')
    a.set_xlim(2.55,1180)
    a.set_ylim(.83,130)
    a.set_title('(a)  Full archive',pad=7)
    a.set_xlabel('Data qubits $n$',labelpad=2.)
    a.set_ylabel('Distance $d$',labelpad=2.)
    for axis,v in [(a.xaxis,[3,10,30,100,300,1000]),(a.yaxis,[1,2,4,8,16,32,64,100])]:
        axis.set_major_locator(FixedLocator(v))
        axis.set_major_formatter(FuncFormatter(lambda x,_:str(int(x))))
        axis.set_minor_locator(NullLocator())
    a.grid()
    a.add_patch(Rectangle((100,12),320,116,color=TEAL,alpha=.08,lw=0,zorder=1))
    a.add_patch(Rectangle((100,12),320,116,fill=False,color=TEAL,lw=.74,ls=(0,(4,2)),zorder=3))
    b.set_xlim(-.35,40.35)
    b.set_ylim(-.3,14)
    b.set_xticks([1,6,12,18,24,30,36])
    b.set_yticks(range(0,15,2))
    b.grid(axis='y')
    b.set_title('(b)  Check weight at most five',pad=7)
    b.set_xlabel('Distance $d$',labelpad=2.)
    b.set_ylabel('$Q=kd^2/n$',labelpad=1.5)
    b.axvline(12,color=TEAL,lw=.73,ls=(0,(4,2)))
    b.hlines(50/9,12,40.35,color=GREY,lw=.78,linestyle='--')
    legend=[]
    for cases,c,mark,size,tag in [
          (others,'#BDC6D0','o',4.7,'Weight > 5'),
          (remainder,'#5379A4','o',6.0,'Other weight ≤ 5'),
          (focus,TEAL,'s',9.0,'In scope'),
          (entries,'#B14F13','+',21.0,'This work')]:
        for i,ax in enumerate([a,b]):
            if i and cases is others:continue
            ax.scatter([t[2*i]for t in cases],[t[2+i]for t in cases],s=size,marker=mark,
                       c=c,lw=.82 if mark=='+'else 0,zorder=2+len(legend))
        legend.append(Line2D([],[],label=tag,color=c,marker=mark,markersize=5 if mark=='+'else 4,lw=0))
    for x,y,pos,txt,c in [(8,12.9422222,(15,12.25),'900, 182, 8','#405F83'),
                          (22,22/3,(26.4,9.05),'396, 6, 22','#994010')]:
        b.annotate(txt,xy=(x,y),xytext=pos,color=c,fontsize=7.35,
                   arrowprops=dict(arrowstyle='-',lw=.65,color=c,shrinkB=3,shrinkA=1))
    fig.legend(handles=legend,loc='lower center',bbox_to_anchor=(.50,-.006),ncol=4,
               columnspacing=1.75,handlelength=1.05,handletextpad=.45)
    pdf('census',fig,save)

def frontier(save):
    prior,old,new=data()
    fig,(a,b)=plt.subplots(1,2,figsize=(6.66,2.81))
    fig.subplots_adjust(left=.068,right=.985,bottom=.245,top=.866,wspace=.265)
    for ax in (a,b):
        ax.grid(axis='y');ax.set_xlim(94,430);ax.set_xticks([100,180,260,340,420])
        ax.set_xlabel('Data qubits $n$',labelpad=2.0)
    a.set_ylim(.38,8.5);a.set_yticks([1,2,3,4,5,6,7,8])
    a.set_ylabel('$Q=kd^2/n$',labelpad=1.5)
    a.set_title('(a)  Scores at $d$ ≥ 12',pad=7)
    a.scatter([x[0]for x in old],[x[3]for x in old],s=13,marker='o',facecolor='white',lw=.8,edgecolor=GREY,zorder=2)
    a.axhline(50/9,lw=.7,ls=(0,(2,2)),c=GREY)
    for k,m in zip([k for k in COLORS if k in {e[1] for e in new}],['P','o','s','^','v','D'][-len({e[1] for e in new}):]):
        sub=[v for v in new if v[1]==k]
        a.scatter([x[0]for x in sub],[x[3]for x in sub],marker=m,s=18,lw=.35,
                  facecolor=COLORS[k],edgecolor='white',label=str(k),zorder=4 if k==6 else 3)
    for n,y,txt,pos,c in [(252,128/21,'252, 6, 16',(121,6.96),TEAL),(396,22/3,'396, 6, 22',(235,7.87),TEAL)]:
        a.annotate(txt,(n,y),pos,va='center',ha='left',fontsize=7.5,color=c,weight='bold',
           arrowprops=dict(arrowstyle='-',lw=.65,color=c,shrinkA=1.2,shrinkB=2.5))
    b.set_ylim(9.5,23.5);b.set_yticks(range(10,23,2));b.set_ylabel('Best distance',labelpad=2)
    b.set_title('(b)  Distance at a qubit budget',pad=7)
    for k in (6,8):
        for cases,style in [(prior,'--'),(new,'-')]:
            xs=np.arange(94,431);vals=[]
            for x in xs:
                h=[d for n,u,d,q in cases if n<=x and (u>=k if style=='--'else u==k)]
                vals.append(max(h) if h else np.nan)
            b.step(xs,vals,where='post',lw=1.35,c=COLORS[k],ls=style)
        subset=[q for q in new if q[1]==k]
        b.scatter([v[0]for v in subset],[v[2]for v in subset],s=10,color=COLORS[k],marker='s' if k==6 else '^',zorder=5)
    H,L=a.get_legend_handles_labels()
    H+=[Line2D([],[],marker='o',color=GREY,lw=0,markerfacecolor='white',markersize=4.2),
        Line2D([],[],ls='-',color=INK),Line2D([],[],ls='--',color=INK)]
    fig.legend(H,['$k='+L[0]+'$']+L[1:]+['Archive','Fixed $k$','Archive $k$ or more'],
               ncol=len(H),loc='lower center',bbox_to_anchor=(.502,-.003),columnspacing=.95,
               handlelength=1.65,handletextpad=.38,borderaxespad=.08)
    pdf('frontier',fig,save)
def lengths(save):
    """At fixed requirements, show the smallest known n in each finite list."""
    prior,_,new=data()
    lengths={(int(v['min_k']),int(v['min_d'])):v for v in table(DIR/'minimum_length.csv')}
    assert len(lengths)==180
    fig,axes=plt.subplots(1,2,figsize=(6.56,2.72),sharey=True)
    fig.subplots_adjust(left=.092,right=.982,top=.862,bottom=.254,wspace=.112)
    for i,k in enumerate((2,4)):
        ax=axes[i];ax.grid(axis='y')
        ax.set_title('('+chr(97+i)+r')  At least $'+str(k)+'$ logical qubits',pad=6)
        ax.set_xlim(11.45,26.55);ax.set_xticks(range(12,27,2))
        ax.set_ylim(87,435);ax.set_yticks([100,180,260,340,420])
        ax.set_xlabel('Required distance',labelpad=2.2)
        if i==0:ax.set_ylabel('Fewest data qubits',labelpad=2)
        for d in range(12,27):
            def best(rows):
                return min((n for n,u,t,q in rows if n<=420 and u>=k and t>=d),default=None)
            a,b=best(prior),best(prior+new)
            assert [str(e or '') for e in (a,b)]==[lengths[k,d][f] for f in ('archive_n','combined_n')]
            if b is None:continue
            if a is not None:
                assert a>=b
                if a>b:ax.plot([d,d],[b,a],color='#A8B0BB',lw=1.15,zorder=2)
                ax.scatter(d,a,color='white',edgecolor=GREY,marker='o',lw=1,s=30,zorder=3)
            ax.scatter(d,b,color=COLORS[k],marker='s',lw=0,s=8 if b==a else 17,zorder=4)
    proxy=[Line2D([],[],marker='o',color=GREY,lw=0,markerfacecolor='white',markersize=5)]
    proxy+=[Line2D([],[],marker='s',color=COLORS[k],lw=0,markersize=4) for k in (2,4)]
    fig.legend(proxy,['Archive','Combined, $k$ ≥ 2','Combined, $k$ ≥ 4'],loc='lower center',
               ncol=3,bbox_to_anchor=(.525,-.008),columnspacing=2.3,handletextpad=.2)
    pdf('lengths',fig,save)
def hardware(save):
    data=table(MC/'hardware.csv')+table(MC/'residue_hardware.csv')
    lookup={(r['target'],r['code'],r['schedule']):r for r in data}
    tags=['qc_300_8_15','clp_320_8_16_small','clp_360_8_18','qc_400_8_19','clp_360_6_20','qc_396_6_22']
    prior=['prior180','prior192','prior240','prior264','prior288','prior420']
    colors=[TEAL,BLUE,ORANGE,GREY]
    fig,(a,b)=plt.subplots(1,2,figsize=(6.66,2.75))
    fig.subplots_adjust(left=.105,right=.974,bottom=.255,top=.848,wspace=.185)
    rows='';refs=[]
    for i,(t,o) in enumerate(zip(tags,prior)):
        s='full22' if t.endswith('_22') else 'bare7'
        x=lookup[t,t,s];d=x['rounds'];K=x['K']
        alt=min([lookup[t,o,z]for z in ('flag9','recycled16')],key=lambda v:int(v['qubit_ticks']))
        values=[x,lookup[t,t,'flag9'],alt,lookup[t,'rot'+d,'rot']]
        assert all(v['matched_dc']=='1' and v['K']==K for v in values)
        r=lookup[t,o,'recycled16']
        rows+=line(d,K,x['hardware'],x['ticks'],enc(int(x['qubit_ticks'])),
                   r['hardware'],r['ticks'],enc(int(r['qubit_ticks'])),values[-1]['hardware'])
        for j,(ax,key) in enumerate(((a,'hardware'),(b,'qubit_ticks'))):
            for k,(v,c) in enumerate(zip(values,colors)):
                amount=int(v[key])/int(K)/(1000 if j else 1)
                ax.barh(5-i+(.273-.182*k),amount,height=.163,color=c,zorder=3)
        refs.append(d)
    for ax,xlim,step,title,xlab in [(a,1000,200,'(a)  Physical footprint','Qubits per logical qubit'),
                                 (b,140,35,'(b)  Memory volume','Thousands of qubit-ticks per logical qubit')]:
        ax.set_xlim(0,xlim);ax.set_xticks(np.arange(0,xlim+1,step));ax.grid(axis='x')
        ax.set_ylim(-.51,5.51);ax.set_yticks(range(6),labels=refs[::-1] if ax is a else ['']*6)
        ax.set_title(title,pad=7);ax.set_xlabel(xlab,labelpad=2,fontsize=8.0)
        ax.tick_params(axis='y',length=0,pad=4)
    a.set_ylabel('Circuit distance',labelpad=5)
    fig.legend([Patch(facecolor=c)for c in colors],
        ['Bare, full','Dedicated 9','Prior, dedicated 9','Rotated'],
        loc='lower center',bbox_to_anchor=(.508,-.006),ncol=4,handlelength=1,handletextpad=.5,columnspacing=1.6)
    assert all(int(lookup[t,o,'flag9']['qubit_ticks'])<int(lookup[t,o,'recycled16']['qubit_ticks']) for t,o in zip(tags,prior))
    pdf('hardware',fig,save)
    put('generated/footprint.tex',rows,save)
def circuits(save):
    data=table(DIR/'circuit/schedule_summary.csv')
    cells={(u['code'],u['schedule'],int(u['rounds'])):u for u in data}
    def origin(n):return 1 if n.startswith('prior') else 2 if n.startswith('ibm')else 0
    def order(a):return origin(a['code']),int(a['k']),int(a['d'])
    vals=sorted([x for x in data if x['schedule']=='bare'and x['rounds']==x['d']],key=order)
    assert len(vals)==21
    text='';lst=None
    for v in vals:
        t=v['code'];n,k,d=map(int,(v['n'],v['k'],v['d']));cat=origin(t)
        assert int(v['qubits'])==2*n
        if lst!=cat and lst is not None:text+=r'\midrule'+'\n'
        lst=cat
        def proof(s,dist):
            a=cells[t,s,d]
            for h in (a,cells[t,s,1]):
                assert h['d_Xmem']==h['d_Zmem']==str(dist) and h['qubits']==a['qubits']
            return a['qubits']
        key=[r'\code{%s}{%s}{%s}'%(n,k,d),'Prior '+str(n),'Gross'][cat]
        shared=proof('shared',d) if cat==0 else '--'
        bare=proof('bare',v['d_Xmem'])
        text+=line('$'+key+'$'if not cat else key,d,v['d_Xmem'],bare,shared,proof('flag',d))
    put('generated/circuits.tex',text,save)
def locations(save):
    counts=table(DIR/'circuit/resource_counts.csv')
    proof=table(DIR/'circuit/schedule_summary.csv')
    def block(v):return v['code']=='qc_396_6_22' and v['rounds']=='22'
    records={row['schedule']:row for row in counts if block(row)}
    dc={v['schedule']:min(int(v['d_Xmem']),int(v['d_Zmem'])) for v in proof if block(v)}
    text=''
    for key,label in [('bare7','Bare 7'),('seven21','Bare, 21'),('full22','Bare, full'),
                      ('flag9','Dedicated 9'),('selective10','Selective 10'),
                      ('shared14','Shared 14'),('recycled16','Recycled 16')]:
        row=records[key]
        assert int(row['data_cx'])==43560
        values=[enc(int(row[k])) for k in ('qubits','ticks','flag_cx','data_idle',
                 'data_idle_with_mr','live_ancilla_idle','live_ancilla_idle_with_mr')]
        text+=line(label,dc[key],*values)
    put('generated/locations.tex',text,save)

def static(save):
    generators(save);frontier(save);census(save);lengths(save);hardware(save);circuits(save);locations(save)
    import clock_assets
    clock_assets.run(save)
if __name__=='__main__':static('save'in sys.argv)
