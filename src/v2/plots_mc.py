"""Vector decoding plots and a data-driven atlas of all 127 configurations.
The offline replay regenerates the PDFs from freshly checked counts.
"""
from paper_assets import *
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import LogFormatterMathtext
from stats import rates,PGRID,MODELS
from scipy.special import betaincinv

META={'Creator':'qldpc-frontier','CreationDate':None,'ModDate':None,'Title':'Full-duration memory experiments at weight five'}
DARK='#252D3D'
SERIES={'bare':(BLUE,'o','-','Bare'),'shared':('#BB5016','^','-','Shared'),
        'flag':('#783F91','s','-','Dedicated'),'priorbare':('#925825','x','--','Prior bare'),
        'priorflag':('#148271','D','--','Prior dedicated'),'rot':(DARK,'P',':','Rotated'),
        'free7':('#157960','o','-','Mask 7'),'cycle11':('#AC3E37','v','-','Cycle 11'),
        'lp320':(BLUE,'s','--','LP 320'),'prior192':('#783F91','D','--','Prior 192'),
        'refined':('#08766D','^','-','Bare, full'), 'seven21':('#AD5719','s','-','Bare, 21'),
        'selective10':('#B02E4B','v','-','Selective 10'),
        'bare7':(BLUE,'o','-','Bare 7'),'shared14':('#BB5016','^','-','Shared 14'),
        'flag9':('#783F91','s','-','Dedicated 9'),'recycled16':('#00806D','D','-','Recycled 16')}
SETTINGS={'direct':['bare','flag','shared','priorbare','priorflag','rot'],
          'timed':['bare7','flag9','shared14','recycled16','selective10','rot']}
REFER={12:'Gross',13:'',14:'Prior 300',15:'Prior 180',16:'Prior 192',17:'',18:'Prior 240',19:'Prior 264',20:'Prior 288',21:'',22:'Prior 420'}
LABELS={'standard':'Standard','si1000':'SI1000 adaptation'}
PROD={12:(240,8),13:(260,8),14:(280,8),15:(300,8),16:(320,8),17:(340,8),18:(360,8),19:(400,8),20:(360,6),21:(378,6),22:(396,6)}
def load_data(partial=False):
    foot=table(MC/'hardware.csv')
    values={}
    if not partial:
        for v in table(MC/'all_matched.csv'):
            k=(v['code'],v['schedule'],v['basis'],v['model'],float(v['p']))
            assert k not in values
            values[k]=(int(v['block_failures']),int(v['block_shots']))
        assert len(values)==3220
    else:
        # Figure layout check, confined to the local review folder.
        from stats import check_tag,summary,TAGS
        from secure import valid
        seen=set();by=collections.defaultdict(list);book={}
        for tag in TAGS:
            if valid(tag):check_tag(tag,seen,book,by)
        for v in summary(by):
            values[v['code'],v['schedule'],v['basis'],v['model'],v['p']]=v['failures'],v['shots']
    panels=collections.defaultdict(dict);used=set()
    for row in foot:
        n,s,d=row['code'],row['schedule'],int(row['rounds']);prod=n==row['target']
        typ=('clock' if prod else 'control') if s in SETTINGS['timed'] and s!='rot'else 'direct'
        key=s if prod or typ=='control' or s=='rot' else 'prior'+s
        if not partial:
            if prod:assert n.startswith(('clp_','qc_')) and PROD[d]==(int(n.split('_')[1]),int(row['k']))
            assert int(row['k'])*int(row['copies'])==int(row['K'])
        results={}
        for b in 'XZ':
            for m in MODELS:
                for p in PGRID:
                    k=(n,s,b,m,p)
                    if k not in values:
                        assert partial
                        continue
                    h,N=values[k];used.add(k)
                    results[b,m,p]=dict(h=h,n=N,**rates(h,N,d,int(row['copies'])))
        if results:panels[d,typ][key]=(row,results)
    assert set(values)==used
    for (d,typ),r in panels.items():
        if typ!='direct':r['rot']=panels[d,'direct']['rot']
    groups={}
    for d in sorted(PROD):
        for typ in ('direct','clock','control'):
            w=panels[d,typ]
            if w and set(w)!={'rot'}:
                order=SETTINGS['direct' if typ=='direct' else 'timed']
                groups[d,typ]={k:w[k]for k in order if k in w}
                assert set(groups[d,typ])==set(w)
    if not partial:
        assert len(groups)==24 and sum(len(r)-1 for r in groups.values())+len(PROD)==115
        extra=mask_views(values)
        groups.update(extra)
        assert len(values)==3472 and len(groups)==27
        covered={(r['code'],r['schedule'])for q in groups.values()for r,w in q.values()}
        assert len(covered)==124
        residue_views(groups,values)
        assert len(values)==3556 and len(groups)==29
        assert {(n,s)for n,s,b,m,p in values}=={(r['code'],r['schedule'])for q in groups.values()for r,w in q.values()}
    return groups

def residue_views(groups,old):
    data=collections.defaultdict(dict)
    for v in table(MC/'residue_matched.csv'):
        n,s,b,m,p=v['code'],v['schedule'],v['basis'],v['model'],float(v['p'])
        d=int(v['rounds']);k=n,s,b,m,p
        h,N=int(v['block_failures']),int(v['block_shots'])
        assert k not in old
        old[k]=(h,N)
        r=rates(h,N,d,int(v['copies']))
        assert all(abs(r[u]-float(v[u]))<1e-12 for u in ('p_L','low','high'))
        data[n,s][b,m,p]=dict(h=h,n=N,**r)
    assert len(data)==3 and all(len(a)==28 for a in data.values())
    for v in table(MC/'residue_hardware.csv'):
        d=int(v['rounds']);s=v['schedule']
        controls=groups[d,'clock']
        assert int(v['K'])==int(controls['rot'][0]['K'])
        assert (int(v['d_circ']),int(v['ticks']))=={'full21':(21,151),'seven21':(21,157),'full22':(22,158)}[s]
        rows=groups.setdefault((d,'refined'),{k:controls[k]for k in ('bare7','flag9','selective10','rot')})
        rows['seven21'if s=='seven21'else 'refined']=(v,data[v['code'],s])


def mask_views(old):
    import marks_mc as a
    ref='clp_320_8_16_small'
    data=collections.defaultdict(dict)
    for v in table(MC/'marks_matched.csv'):
        u,s,b,m,p=v['code'],v['schedule'],v['basis'],v['model'],float(v['p'])
        assert int(v['K'])==24
        x=(u,s,b,m,p)
        h,N=int(v['block_failures']),int(v['block_shots'])
        assert (x in old)==(u!=a.NAME)
        assert old.setdefault(x,(h,N))==(h,N)
        R=rates(h,N,16,int(v['copies']))
        assert all(abs(R[k]-float(v[k]))<1e-12 for k in ('p_L','low','high'))
        data[u,s][b,m,p]=dict(h=h,n=N,**R)
    assert len(data)==23 and all(len(d)==28 for d in data.values())
    records={(v['code'],v['schedule']):v for v in table(MC/'marks_hardware.csv')}
    def lookup(k):
        n,s={'lp320':(ref,'bare7'),'prior192':('prior192','flag9'),
             'priorbare':('prior192','bare'),'priorflag':('prior192','flag'),
             'rot':('rot16','rot')}.get(k,(a.NAME,k))
        return records[n,s],data[n,s]
    menus={'maskdirect':SETTINGS['direct'],
           'maskclock':['bare7','free7','flag9','shared14','recycled16','rot'],
           'maskmatched':['free7','cycle11','lp320','prior192','rot']}
    return {(16,t):{k:lookup(k)for k in menu}for t,menu in menus.items()}

def mask_panel(grid,save):
    series=grid[16,'maskmatched']
    assert all(int(q['d_circ'])==16 and int(q['K'])==24 for q,r in series.values())
    fig,axes=plt.subplots(2,2,figsize=(6.56,4.91))
    fig.subplots_adjust(left=.101,bottom=.147,right=.985,top=.925,hspace=.295,wspace=.118)
    ys=lower([series])
    for i,b in enumerate('XZ'):
        for j,m in enumerate(MODELS):
            h=f'({chr(97+2*i+j)})  {b} memory    {LABELS[m]}'
            chart(axes[i,j],series,b,m,h,j==0,i==1,ys)
    fig.legend(handles=handles(list(series)),loc='lower center',ncol=len(series),
        bbox_to_anchor=(.52,.005),borderaxespad=.08,handlelength=2,
        handletextpad=.36,columnspacing=1.22,fontsize=7.55)
    pdf('mask-16',fig,save)

def handles(keys):
    r=[]
    for k in keys:
        c,v,ls,l=SERIES[k]
        r.append(Line2D([],[],marker=v,markersize=4.1,lw=1.28,markeredgewidth=.82,
                     mfc=c if v in 'Px' else 'white',color=c,ls=ls,label=l))
    return r
def chart(ax,rows,b,m,title,left,bottom,ys=(1e-7,1.5),full=True):
    ax.set_xscale('log');ax.set_yscale('log')
    ax.set_xlim(.716,5.59);ax.set_ylim(*ys)
    ax.xaxis.set_major_locator(FixedLocator([.8,1,1.5,2,3,4,5]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda p,_:f'{p:g}'))
    ax.yaxis.set_major_locator(FixedLocator(10.**np.arange(int(math.ceil(math.log10(ys[0]))),1)))
    ax.yaxis.set_major_formatter(LogFormatterMathtext())
    ax.xaxis.set_minor_locator(FixedLocator([]));ax.yaxis.set_minor_locator(FixedLocator([]))
    ax.grid(axis='y');ax.grid(axis='x',alpha=.6,linewidth=.4)
    ax.set_axisbelow(True);ax.tick_params(labelleft=left,labelbottom=bottom,pad=2.1)
    if left:ax.set_ylabel(r'Failure per round  $p_L$',labelpad=2.2,fontsize=8.2)
    if bottom:ax.set_xlabel(r'Physical error  $p$  ($10^{-3}$)',labelpad=2.3,fontsize=8.2)
    ax.set_title(title,loc='left',pad=5,fontsize=8.8)
    for i,(k,(row,data)) in enumerate(rows.items()):
        c,v,ls,l=SERIES[k]
        w=[data.get((b,m,p))for p in PGRID]
        x=np.array(PGRID)*1e3
        y=np.array([u['p_L']if u and u['h']>0 else np.nan for u in w])
        ax.plot(x,y,color=c,lw=1.25,ls=ls,zorder=3,alpha=.98)
        for xx,yy,a in zip(x,y,w):
            if not a:
                assert not full
                continue
            lo=a['low'];hi=a['high']
            if a['h']==0:
                # Identical N and zero failures give coincident bounds. Fan
                # just the arrows in series order, keeping the centre free
                # for positive estimates and every line at its true p.
                assert hi>ys[0]*2.1 and 1<=len(rows)<=6
                offset=(-3,-2,-1,1,2,3)[(6-len(rows))//2+i]
                # 0.078 < log(1.25)/2, so each limit is nearest its own tick.
                xx*=math.exp(.026*offset)
                ax.plot([xx],[hi],marker='_',ms=2.1,mew=.77,color=c,zorder=6)
                ax.annotate('',(xx,hi*.48),(xx,hi),arrowprops=dict(color=c,arrowstyle='-|>',shrinkA=0,shrinkB=0,lw=.77,mutation_scale=4.97),zorder=6)
            else:
                assert yy>=ys[0] and hi>=yy>=lo>0
                ax.plot([xx,xx],[lo,hi],color=c,lw=.75,marker='_',ms=3.1,mew=.66,zorder=4)
                ax.plot(xx,yy,color=c,ms=3.5,mew=.87,mfc='white' if v not in 'Px'else c,marker=v,zorder=5)
                if lo<ys[0]:ax.plot(xx,ys[0]*1.04,color=c,marker='v',ms=2.8,clip_on=False)
def lower(panels):
    ymin=min((v['low'] if v['h'] else v['high']*.45)for rs in panels for row,data in rs.values()for v in data.values())
    return 10.**min(-6,math.floor(math.log10(ymin))),1.48
def panel(grid,ds,classes,b,name,save,partial=False):
    sets=[grid[d,t] for d,t in zip(ds,classes)]
    keys=list(dict.fromkeys(k for row in sets for k in row))
    # A combination panel may add an extra control on its second row.
    sets=[{k:row[k] for k in keys if k in row} for row in sets]
    fig,axes=plt.subplots(2,2,figsize=(6.56,4.91))
    fig.subplots_adjust(left=.101,bottom=.147,right=.985,top=.925,hspace=.295,wspace=.118)
    ys=lower(sets)
    for i,(d,rs)in enumerate(zip(ds,sets)):
        K=rs['rot'][0]['K']
        for j,m in enumerate(MODELS):
            h=f'({chr(97+2*i+j)})  $d={d}$, $K={K}$    {LABELS[m]}'
            chart(axes[i,j],rs,b,m,h,j==0,i==1,ys,not partial)
    leg=handles(keys)
    fig.legend(handles=leg,loc='lower center',ncol=len(keys),bbox_to_anchor=(.52,.005),borderaxespad=.08,
               handlelength=2,handletextpad=.36,columnspacing=.83,fontsize=7.35)
    if partial:
        fig.savefig(ROOT/'results/runs/paper-review/preview.pdf')
        plt.close(fig)
    else:pdf(name,fig,save)
def fmt(r):
    if r['h']==0:return '<'+format(r['high'],'.2g')
    if r['h']==r['n']:return '1*'
    return format(r['p_L'],'.3g')
def atlas_page(d,typ,rows,page,total,trial=False):
    fig,axes=plt.subplots(2,2,figsize=(8.25,9.36))
    n,k=(252,6)if typ.startswith('mask')else PROD[d];K=rows['rot'][0]['K']
    desc={'refined':'Bare schedules with position-dependent hook orders','maskdirect':'Masked CPM, conventional schedules','maskclock':'Masked CPM, overlapped operations',
          'maskmatched':'Masked CPM, matched circuit distance','direct':'Conventional schedules','clock':'Overlapped operations','control':'Overlapped operations, control'}[typ]
    title=(f'{n} data qubits  ·  {k} logical qubits' if typ!='control' else REFER[d]+'  ·  comparison code')
    fig.text(.075,.962,'WEIGHT-FIVE QUANTUM MEMORIES     /     DECODING DATA',color=TEAL,weight='bold',size=8.7)
    fig.text(.945,.962,f'{page:02d}    /    {total:02d}',color=GREY,ha='right',size=8.7)
    fig.text(.075,.918,title,size=16.2,weight='bold')
    fig.text(.075,.888,desc+f'     |     {d} rounds     |     $K = {K}$ logical qubits'
       +(f'     |     {REFER[d]}' if typ in ('direct','maskdirect') and REFER[d]else''),size=9.6)
    fig.legend(handles=handles(list(rows)),loc='center left',bbox_to_anchor=(.066,.848),
               ncol=len(rows),columnspacing=1.10,handlelength=1.85,handletextpad=.54,fontsize=8.2)
    fig.subplots_adjust(left=.116,right=.945,bottom=.333,top=.788,hspace=.28,wspace=.14)
    for i,b in enumerate('XZ'):
        for j,m in enumerate(MODELS):
            chart(axes[i,j],rows,b,m,f'{b} memory    /    {LABELS[m]}',j==0,i==1,lower([rows]),not trial)
    fig.text(.075,.257,'Per-round failure probability at $p=0.003$',weight='bold',fontsize=10.5)
    items=[['Schedule','Copies','Qubits','Ticks','$d_{\\rm circ}$','Std. X','Std. Z','SI X','SI Z']]
    for key,(v,a) in rows.items():
        items.append([SERIES[key][3],*[f'{int(v[p]):,}'for p in ('copies','hardware','ticks','d_circ')],
                      *[fmt(a[b,m,.003]) for m in MODELS for b in 'XZ']])
    xx=[.076,.305,.394,.465,.55,.646,.746,.845,.944]
    for i,items0 in enumerate(items):
        y=.229-i*.0212
        if i>0 and i%2==1:fig.add_artist(Rectangle((.07,y-.009),.882,.0207,facecolor='#F2F5F8',lw=0,transform=fig.transFigure,zorder=-1))
        for j,v in enumerate(items0):
            fig.text(xx[j],y,v,ha='right'if j else 'left',va='center',fontsize=8.45,
               weight='bold'if not i else 'normal',color=INK if j or not i else SERIES[list(rows)[i-1]][0])
    fig.text(.075,.060,'Qubits include all copies. $d_{\\mathrm{circ}}$ is the smaller certified memory distance. Error bars are pointwise 95% exact intervals.',fontsize=7.9)
    fig.text(.075,.042,'Arrows and < mark upper limits at zero failures. Only arrows are spread horizontally, in legend order.',fontsize=7.9)
    csvname='marks_matched' if typ.startswith('mask')else 'all_matched'
    if typ=='refined':csvname='residue_matched + all_matched'
    text='Sources in results/v2/mc/     residue_matched.csv and all_matched.csv' if typ=='refined' else f'Data and trial counts     results/v2/mc/{csvname}.csv'
    fig.text(.075,.024,text+'      ·      Independent copies, direct gates.',fontsize=7.9,color=TEAL)
    return fig
def atlas(grid,save):
    out=io.BytesIO()
    with PdfPages(out,metadata=META) as book:
        for j,((d,t),vals) in enumerate(grid.items(),1):
            fig=atlas_page(d,t,vals,j,len(grid))
            book.savefig(fig);plt.close(fig)
    put('curves.pdf',out.getvalue(),save)
def figures(save=False):
    grid=load_data()
    panel(grid,(15,22),('direct','direct'),'Z','memory-z',save)
    panel(grid,(18,20),('direct','direct'),'X','memory-x',save)
    panel(grid,(21,22),('refined','refined'),'Z','period-z',save)
    mask_panel(grid,save)
    atlas(grid,save)
def trial():
    grid=load_data(True)
    panel(grid,(15,20),('direct','direct'),'Z','preview',True,True)
    q=atlas_page(15,'direct',grid[15,'direct'],1,24,True)
    q.savefig(ROOT/'results/runs/paper-review/atlas.pdf');plt.close(q)
if __name__=='__main__':
    if 'trial'in sys.argv:trial()
    else:figures('save'in sys.argv)
