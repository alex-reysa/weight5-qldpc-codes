"""Prepare masks and short-cycle linear forms for the C voltage sweep."""
from masks import *
import zlib,base64
from cloud import start,zipped
OUT=Path('results/v2/search/masks')
from mask_expand import cycles
def tasks():
    rng=random.Random(403816)
    data=json.loads((OUT/'templates.json').read_text())
    groups=defaultdict(list)
    for t,v in enumerate(data):groups[v['tag'],v['n'],v['k0'],v['nv']].append((t,v))
    for key,items in sorted(groups.items()):
        # keep two exponent spaces per ring size, and a larger sample of non-product masks
        for t,v in rng.sample(items,min(len(items),2 if key[0]=='ring' else 10)):
            system=equations(v['x'],v['z'],v['pairs'])
            for p in [5,7,9,11,13,15,17,19,21,23,25,27,29,31,33,35,37,41,43,47,49,53,59,61,63,67]:
                if not 100<=v['n']*p<=420:continue
                try:w=basis(system,p)
                except ValueError:continue
                if not w:continue
                n=w['nv'];size=p**n
                assert n==v['nv'] and size<2**63
                budget=min(size,22000000 if n>=6 else 3500000)
                pr=random.Random(32285+t*1000+p);offset=pr.randrange(size);step=pr.randrange(1,size)
                while math.gcd(step,size)!=1:step+=1
                cap=5 if v['k0'] or n>=5 else 1
                yield dict(template=t,tag=key[0],p=p,n=n,size=size,stride=step,offset=offset,budget=budget,cap=cap),w
def materialize(v,t):
    return basis(equations(t['x'],t['z'],t['pairs']),v['p'])
def launch(tag='mask1'):
    d=OUT/tag;d.mkdir(exist_ok=True)
    data=[];lines=[]
    for i,(job,w) in enumerate(tasks()):
        data.append(job)
        cycles6=cycles(w);bad=w['bad'];assert len(bad)+len(cycles6)<=3000
        head=[i,job['p'],job['n'],len(bad),len(cycles6),job['cap'],0,job['size'],job['offset'],job['stride'],job['budget']]
        f=[(1,*v) for v in bad]+[(t,*v) for v,t in sorted(cycles6.items(),key=lambda z:-z[1])]
        lines.append((' '.join(map(str,head+[i for a in f for i in a]))+'\n').encode())
    print(len(data),sum(a['budget'] for a in data),Counter(a['tag'] for a in data),flush=True)
    (d/'tasks.json').write_text(json.dumps(data))
    (d/'tasks.in').write_bytes(b''.join(lines))
    T=json.loads((OUT/'templates.json').read_text())
    by=defaultdict(list)
    for j,v in enumerate(data):by[v['template']].append([j,v['p'],v['budget'],v['cap']])
    bins=[[] for _ in range(16)];loads=[0]*16
    def pack(items):return base64.b64encode(zlib.compress(json.dumps(items,separators=(',',':')).encode(),9))
    for t,js in sorted(by.items(),key=lambda row:-sum(j[2] for j in row[1])):
        item=[t,T[t]['x'],T[t]['z'],T[t]['pairs'],js]
        i=min((j for j in range(16) if len(pack(bins[j]+[item]))<=3500),key=lambda j:loads[j]+len(pack(bins[j]))*5000)
        bins[i].append(item);loads[i]+=sum(f[2] for f in js)
    ps=[pack(row) for row in bins];print(max(map(len,ps)),loads)
    (d/'points').write_bytes(b'\n'.join(ps)+b'\n')
    start(tag,['src/v2/masks.py','src/v2/mask_expand.py','src/v2/mask_search.c'],
          'gcc -O3 -march=native -pthread /tmp/mask_search.c -o /tmp/ms; python3 /tmp/mask_expand.py > /tmp/input; /tmp/ms < /tmp/input > "$XIPER_RUN_OUT/hits.txt" 2> "$XIPER_RUN_OUT/budget.txt"',
          d/'points',16,60,reduce=zipped(['hits.txt','budget.txt']),memory=2)
if __name__=='__main__':launch()
