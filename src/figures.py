"""Recreate the results figure exclusively from the saved matrices and trial records."""
import csv,json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
P=Path('results')
blue='#006a95';green='#007969';orange='#bc5014';gray='#8798a7';ink='#162d40'
def read(f):return json.loads((P/(f+'.json')).read_text())
def rows(f):return list(map(json.loads,open(P/(f+'.jsonl'))))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':10,'axes.labelcolor':ink,
 'text.color':ink,'xtick.color':ink,'ytick.color':ink,'axes.edgecolor':'#a9b8c2','axes.spines.top':False,
 'axes.spines.right':False,'legend.frameon':False,'svg.fonttype':'none','svg.hashsalt':'qldpc'})
fig,axs=plt.subplots(2,2,figsize=(11,8),gridspec_kw={'wspace':.26,'hspace':.47})
fig.subplots_adjust(left=.085,right=.974,bottom=.086,top=.937)
def label(ax,txt):
    ax.set_title(txt,loc='left',weight='bold',fontsize=11,pad=14)
    ax.set_axisbelow(True);ax.grid(axis='y',lw=.6,color='#e0e6ea')
a,b,c,d=axs.ravel()
label(a,'a    Check weight at most five')
points=[r for r in csv.DictReader(open(P/'public_census.csv')) if int(r['max_check'])<=5 and int(r['d'])>=12]
assert len(points)==88
a.scatter([int(r['d']) for r in points],[float(r['Q']) for r in points],s=16,alpha=.7,color=gray,edgecolors='none')
a.axhline(50/9,color=gray,ls='--',lw=1)
a.text(39.8,5.7,'Snapshot maximum  5.56',ha='right',va='bottom',color='#516679',fontsize=8)
for i,name in enumerate(['clp_320_8_16_small','clp_360_8_18','clp_360_6_20']):
    obj=read(name);x=obj['d'];y=obj['Q']
    a.scatter([x],[y],s=48,marker='D',color=blue,zorder=4)
    a.annotate(f"{obj['n']}, {obj['k']}, {x}",(x,y),xytext=[(-7,-2),(0,9),(8,-2)][i],
               ha=['right','center','left'][i],textcoords='offset points',color=blue,fontsize=8.7,weight='bold')
a.set(xlabel='Distance, reported or certified',ylabel=r'$Q = kd^2/n$',xlim=(10,40.5),ylim=(0,8.4),xticks=[12,16,20,24,28,32,36,40])
a.text(39.8,.4,'88 public entries',color='#516679',ha='right')
label(b,'b    Eight logicals, one cycle at p = 0.5%')
s=rows('stress8')
for i,(de,bas) in enumerate([(16,'X'),(16,'Z'),(18,'X'),(18,'Z')]):
    group=[r for r in s if r['d_circ']==de and r['basis']==bas]
    for j,(prefix,color,marker,title) in enumerate([('lift',blue,'D','Lift'),('prior',orange,'o','Prior'),('rot',green,'s','Rotated')]):
        r=next(r for r in group if r['code'].startswith(prefix));u=r['p_block']*100
        lo,hi=np.array(r['wilson95'])*100
        b.errorbar(i+.21*(j-1),u,yerr=[[max(0,u-lo)],[max(0,hi-u)]],color=color,fmt=marker,ms=5,lw=1.5,capsize=2.8,label=title if i==0 else None)
b.set(xticks=range(4),xticklabels=['16 X','16 Z','18 X','18 Z'],xlim=(-.58,3.58),ylim=(-.25,7.35),ylabel='Packet failures (%)',xlabel='Circuit distance and memory basis')
b.legend(loc='upper right',ncol=1,borderpad=.1)
label(c,'c    Boundary cuts and a weight-19 X logical')
doc=read('tile_485_18_19');cuts=dict((u,t) for t,u in doc['spec']['cuts'])
wit={tuple(doc['coordinates'][q]) for q in doc['witnesses']['X'][0]}
c.grid(False)
for o in range(2):
    for i in range(16):
        for j in range(16):
            u=o*256+16*i+j
            x,y=i+.5*(1-o),j+.5*o
            if u in cuts:
                c.plot(x,y,'x',color=orange,ms=4,mew=1.4)
            else:
                logical=(o,i,j) in wit
                c.plot(x,y,'|' if o else '_',color=blue if logical else '#9babb6',ms=7 if logical else 5,mew=2.7 if logical else .9)
c.set_aspect('equal',adjustable='box',anchor='W')
c.set(xticks=[0,5,10,15],yticks=[0,5,10,15],xlim=(-.8,16.1),ylim=(-.8,16.1),xlabel='Grid coordinate i',ylabel='Grid coordinate j')
c.legend(handles=[Line2D([0],[0],ls='',marker=m,color=color,mew=w,ms=7,label=txt) for m,color,w,txt in [('_',gray,1.5,'Remaining edge'),('x',orange,1.5,'27 removed edges'),('_',blue,3,'X witness')]],loc='center left',bbox_to_anchor=(1.02,.53),handlelength=1)
label(d,'d    SI1000 at p = 0.08%, one cycle')
for i,key in enumerate(['clean12','clean13','clean14','clean15','clean20']):
    for j,(raw,col,mark,title) in enumerate([(rows('routed'),orange,'o','Routed'),(rows('benchmarks')+rows('shortest_benchmarks'),blue,'D','Direct')]):
        values=[r for r in raw if r['code']==key and r['p']==.0008]
        for r in values:
            u=r['p_block']*100;lo,hi=np.array(r['wilson95'])*100
            d.errorbar(i+(-.085 if r['basis']=='X' else .085),u,yerr=[[max(0,u-lo)],[max(0,hi-u)]],color=col,fmt=mark,ms=5,
                       mfc=col if r['basis']=='X' else 'white',mew=1.2,capsize=2,lw=1.3,label=title if i==0 and r['basis']=='X' else None)
d.set(xticks=range(5),xticklabels=[278,333,388,446,485],xlim=(-.45,4.45),ylim=(-5,105),ylabel='Block failures (%)',xlabel='Data qubits in the grafted tile')
d.legend(loc='center left',borderpad=.2)
d.text(4.17,50,'Filled marks    X\nOpen marks    Z',va='center',ha='right',fontsize=8.5)
fig.savefig(P/'frontier.svg',metadata={'Date':None})
fig.savefig(P/'frontier.png',dpi=165)
