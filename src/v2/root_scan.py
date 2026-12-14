"""Enumerate connected height-g cyclic covers of projected square bases modulo tree shifts."""
from bases import *
def projected(s,g,edges,delta):
    m=np.zeros((s*g,s*g),np.uint8)
    for (i,j),d in zip(edges,delta):
        for b in range(g):m[i*g+(b+d)%g,j*g+b]=1
    return m
def generate():
    summary=Counter();out=[]
    for s in range(3,9):
        for ix,a in enumerate(bases('a'+str(s))):
            for g in (2,3,4):
                if s*g>17:continue
                e,v=edge_ids(a)
                for z in product(range(g),repeat=len(v)):
                    if gcd(g,*z)>1:continue
                    delta=[0]*len(e)
                    for i,t in zip(v,z):delta[i]=t
                    m=projected(s,g,e,delta)
                    k,(d,f)=info(m);summary[s,g,k,min(d,f)]+=1
                    if k>=6 and (min(d,f)>=4 or s*g<=10 or k>=8):
                        out.append(dict(s=s,g=g,ix=ix,edges=e,delta=delta,v=v,k=k,dist=[d,f]))
    with open('results/v2/search/multi.json','w') as t:json.dump(out,t)
    print('kept',len(out),'out of',sum(summary.values()))
    print(Counter((i['s'],i['g'],i['k'],tuple(i['dist'])) for i in out))
    Path('results/v2/search/multi_counts.json').write_text(json.dumps([[*k,v] for k,v in sorted(summary.items())]))
if __name__=='__main__':generate()
