"""Check whether further cyclic covers lift the masks and eligible public seeds."""
from codes import *
from masks import equations,basis,mask,elems
from zipfile import ZipFile
from collections import Counter
import csv,itertools
D=OUT/'search/towers'
def seeds():
    for p in sorted((OUT/'codes').glob('*.json')):
        v=read(p)
        if v['n']<=210:yield v['name'],v['n'],v['k'],v['d'],v['hx'],v['hz']
    with ZipFile(ROOT/'benchmarks/challenge-codes.zip')as a:
        for row in csv.DictReader(open(ROOT/'results/public_census.csv')):
            if row['kind']!='CSS' or max(int(row[k])for k in ('max_degree','max_check'))>5:continue
            n,k,d=map(int,(row['n'],row['k'],row['d']))
            if n>210 or n<30 or k<2 or d<6:continue
            rec=json.loads(a.read(row['path']))
            if min(len(check)for f in 'XZ'for check in rec['checks'][f])<2:continue
            yield row['path'][6:-5],n,k,d,rec['checks']['X'],rec['checks']['Z']
def systems(u,v):
    x,z=tuple(map(mask,u)),tuple(map(mask,v))
    opts=[(i,j,elems(a&b)) for i,a in enumerate(x) for j,b in enumerate(z)if a&b]
    amb=sum(len(o)>2 for i,j,o in opts)
    if amb>2:return
    def choice(i,j,o):
        for b in o[1:]:
            t=tuple(r for r in o[1:]if r!=b)
            yield [(i,j,o[0],b)]+([(i,j,*t)]if t else [])
    for pairs in itertools.product(*(choice(*q)for q in opts)):
        sys=equations(x,z,tuple(sum(pairs,[])))
        if sys:
            sys['bad']=[]
            yield sys
def spaces(label,n,k,d,u,v):
    for idx,h in enumerate(systems(u,v)):
        for p in [2,3,5,7,11,13]:
            if p*n>420:break
            if p*n<100 or p*d<12:continue
            b=basis(h,p)
            if b:yield (label,idx,n,k,d,p,b['nv'],sum(map(len,u+v))==5*n),b
def preview():
    D.mkdir(exist_ok=True)
    r=[];total=0
    for seed in seeds():
        total+=1
        for row,b in spaces(*seed):
            if seed[0].startswith(('mask','qc')):print(*row,flush=True)
            r.append(row)
    print('seeds',total,'systems',len(r),'free',Counter((v[-1],v[-2])for v in r),flush=True)
    put(D/'profile.json',r)
if __name__=='__main__':preview()
