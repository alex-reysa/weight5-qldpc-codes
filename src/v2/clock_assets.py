"""Display the physical period-ten extraction clocks and their generator strings."""
from paper_assets import *
from matplotlib.patches import Patch

def read_clock(L):
    name=f'qc_{18*L}_6_{L}'
    y=read(DIR/'circuit/selective'/name/'design.json')
    assert y['period']==10 and y['capacity']==18
    return y['clock']
def codes(save):
    out=''
    for a in (21,22):
        for j,k in enumerate('ZX'):
            entries=[]
            for v in read_clock(a)[k]:
                item=str(v['t'])+'/'+''.join(map(str,v['A']))
                if v['flag']:item+='*'
                entries.append(tt(item))
            out+=line(a if j==0 else '','$'+k+'$',*entries)
    put('generated/clocks.tex',out,save)
def figure(save):
    data=read_clock(22)
    fig,axs=plt.subplots(1,2,figsize=(6.52,2.51))
    fig.subplots_adjust(left=.045,right=.993,wspace=.172,top=.869,bottom=.282)
    colors={'B':'#007277','A':'#245E9B','F':'#A44322','R':'#E0E6ED','M':'#E0E6ED'}
    for k,ax in zip('ZX',axs):
        for i,setting in enumerate(data[k]):
            a=setting['t'];y=8-i
            q=['B','B'];r=list(map(str,setting['A']))
            seq=q+r if k=='Z'else r+q
            if setting['flag']:seq=[seq[0],'F',*seq[1:4],'F',seq[-1]]
            for j,v in enumerate(['R',*seq,'M']):
                typ=v if v in colors else 'A'
                color=colors[typ]
                ax.add_patch(Rectangle((a+j+.036,y+.046),.93,.91,facecolor=color,lw=0))
                ax.text(a+j+.5,y+.46,v,va='center',ha='center',weight='bold',fontsize=6.5,color=INK if typ in 'RM'else 'white')
        ax.axvline(10,lw=.92,color='#811B3F',ls=(0,(2,2)))
        ax.set_xticks(np.arange(15)+.5,labels=[str(t)for t in range(15)])
        ax.set_yticks(np.arange(9)+.5,labels=[k+str(i)for i in reversed(range(9))])
        ax.set_xlim(0,15);ax.set_ylim(0,9)
        ax.tick_params(length=0,labelsize=7.15,pad=2.6)
        for v in ax.spines.values():v.set_visible(False)
        ax.set_title('Measured '+k+' checks',loc='left',pad=5,fontsize=8.5)
    keys=['R','B','A','F']
    fig.legend(handles=[Patch(facecolor=colors[t])for t in keys],
               labels=['Reset / readout','Cycle CX','Cubic CX, by column','Flag CX'],
               loc='lower center',bbox_to_anchor=(.508,.012),ncol=4,
               handlelength=1.1,handletextpad=.5,columnspacing=1.4,fontsize=8.1)
    pdf('clock',fig,save)
def mask_codes(save):
    record=''
    for T,name in [(7,'free7'),(11,'cycle11')]:
        d=read(DIR/'circuit/selective/mask_252_6_16'/name/'design.json')
        assert d['period']==T
        if T==11:record+=r'\midrule'+'\n'
        for k in 'ZX':
            rows=d['clock'][k]
            assert len(rows)==21
            for first in range(0,21,7):
                chars=[]
                for q in rows[first:first+7]:
                    a=''.join(map(str,q['A']))
                    assert sorted(a)==list('01234') and 0<=q['t']<=8
                    chars.append(tt(str(q['t'])+'/'+a+('*' if q['flag'] else '')))
                record+=line(T if first==0 else '',('$'+k+'$')if first==0 else '',first,*chars)
    put('generated/mask-clocks.tex',record,save)
def parity_clock(save,kind='seven21'):
    d=read(DIR/'circuit/selective/qc_396_6_22/refine'/kind/'design.json')
    assert d['period']==7 and d['refine']==2
    record=''
    for k in 'ZX':
        rows=d['clock'][k]
        assert len(rows)==18
        for i in range(0,18,6):
            items=[]
            for q in rows[i:i+6]:
                assert not q['flag'] and 0<=q['t']<=3
                if kind=='seven21':assert q['t']==(2 if k=='X'else 0)
                items.append(tt(str(q['t'])+'/'+''.join(map(str,q['A']))))
            record+=line('$'+k+'$'if not i else '',i,*items)
    file='parity-clock' if kind=='seven21'else 'full-clock'
    put(f'generated/{file}.tex',record,save)
def ternary_clock(save):
    d=read(DIR/'circuit/selective/qc_378_6_21/refine/full21/design.json')
    assert d['period']==7 and d['refine']==3
    record=''
    for k in 'ZX':
        rows=d['clock'][k]
        assert len(rows)==27
        for i in range(0,27,9):
            items=[]
            for q in rows[i:i+9]:
                assert not q['flag'] and 0<=q['t']<=3
                items.append(tt(str(q['t'])+'/'+''.join(map(str,q['A']))))
            record+=line('$'+k+'$'if not i else '',i,*items)
    put('generated/ternary-clock.tex',record,save)
def run(save=False):
    parity_clock(save);parity_clock(save,'full22');ternary_clock(save)
    codes(save);mask_codes(save);figure(save)
if __name__=='__main__':run('save'in sys.argv)
