"""Cubic support graphs, including girth four. Explore outside the symmetric designs."""
from run_gauge import *
def alljobs():
    maps=json.loads((OUT/'projections.json').read_text())
    for name in ('a6_5','a6_3','a7_10','a8_4','a9_28','a3_0'):
        v=maps[name];a=v['shape'][0]
        for L in range(max(12,18 if a==3 else 12),min(62,420//(2*a))+1):
            n=L*2*a;k=v['k'];m=base(v)
            goal=next((d for d in range(12,28) if k*d*d/n>4.2),28)
            goal=min(goal,L)
            if min(v['minimum'])==2:goal=min(goal,2+2*L//3)
            if goal<12:continue
            for step in (1,2,3,4,5):
                if L%step:continue
                if a==3 and step!=1:continue
                draws=min(10000000 if a in [6,9] else 2000000,((L//step)**(a+1)+1)//2)
                if a==3:draws=min(draws,1000000)
                # score-specific truncation retains the full high end of the distribution
                yield record(m,L,step,goal,draws,8,'A4_'+name)
    for name,v in maps.items():
        if name[0]!='a' or v['k']<6 or min(v['minimum'])!=2 or v['shape'][0]<9:continue
        a=v['shape'][0];k=v['k'];L=420//(2*a);m=base(v)
        for l in [L-1,L,18]:
            if l*2*a<100 or l*2*a>420:continue
            goal=max(12,2+2*l//3-1)
            yield record(m,l,1,goal,200000,2,'A4_'+name)
if __name__=='__main__':launch('broad',alljobs())
