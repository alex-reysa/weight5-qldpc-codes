"""Fixed independent sizes by channel, schedule and p. No failure stopping."""
from supplement import *
from collections import Counter
# Each entry is multiples of 16384 shots. The two pilot sweeps do not enter estimates.
N={
    'standard':{'bare':[16,24,24,12,2,1,1], 'flag':[12,12,8,2,1,1,1],
                'shared':[8,4,1,1,1,1,1], 'rot':[64,64,64,64,32,8,2]},
    'si1000':{'bare':[16,12,4,2,1,1,1], 'flag':[12,8,4,2,1,1,1],
                'shared':[4,1,1,1,1,1,1], 'rot':[64,64,32,16,4,2,1]}}
def design(name,s,d,b,m,p):
    return N[m][s][PGRID.index(p)]*16384
def group(s,m,p):
    j=PGRID.index(p)
    if j>=4:return 'high'
    if j==3:return 'mid'
    if s=='rot':return 'patch'+str(j)
    return ('std' if m=='standard' else 'si')+str(j)
def campaign(tag):
    for row in jobs(tag,allgrid(),design):
        name,s,b,m,p,d,n,t=row
        if tag!='fixed_'+group(s,m,p):continue
        cap=131072 if s=='rot' else 65536
        for i in range(0,n,cap):
            yield row[:6]+[min(cap,n-i),seed(tag,*row[:6],i//cap)]
TAGS=['fixed_'+k for k in ('high','mid','si2','std2','patch2','si1','std1','patch1','std0','si0','patch0')]
if __name__=='__main__':
    if sys.argv[1]=='design':
        total=0
        for tag in TAGS:
            rr=list(campaign(tag));total+=sum(r[-2] for r in rr);points(tag,rr)
        print(total)
    else:
        for tag in sys.argv[1:]:
            assert tag in TAGS
            launch(tag,'bp64b',list(campaign(tag)),minutes=180,mem=4)
