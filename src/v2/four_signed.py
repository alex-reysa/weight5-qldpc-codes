"""Dihedral voltage candidates for the four-logical curve."""
from dihedral_six import *
from four_lower import need
from four_static import BASE
def jobs(names):
    for name in names:
        m,E,V,A=di.profile(name);s=len(m)
        for v,num in di.signreps(name):
            t=di.linear(name,v)
            for L in range(max(12,math.ceil(100/(2*s))),210//s+1):
                g=need(2*s*L)
                if g>L:continue
                if any(int(di.bound(key,L).max())<g for key,H in t):continue
                print(name,''.join(map(str,v)),L,g,flush=True,end=' ')
                h,visits=solve(name,v,L,g)
                print(len(h),max(visits),flush=True)
                yield name,list(v),L,g,h
        di.metric.cache_clear();di.unitmetric.cache_clear();di.bound.cache_clear()
        project.cache_clear()
if __name__=='__main__':
    for t in sys.argv[1:]:
        rows=list(jobs([t]))
        (BASE/(t+'-signed.json')).write_text(json.dumps(rows))
        print(t,len(rows),sum(len(row[-1])for row in rows),flush=True)
