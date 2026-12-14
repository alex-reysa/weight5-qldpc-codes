"""Dependency-free Xiper adapter for the independent C depth-four search."""
import random,ctypes as C,os,sys,hashlib,json,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

def bits(r):return sum(1<<i for i in r)
def logical(c,s,n):
    def pivots(rows):
        table={}
        for row in rows:
            a=bits(row)
            while a:
                p=(a&-a).bit_length()-1
                if p not in table:
                    table[p]=a;break
                a^=table[p]
        return table
    stab=pivots(s);check=pivots(c);out=[]
    for j in range(n):
        if j in stab:continue
        a=1<<j
        for p in sorted(stab,reverse=True):
            if (a&stab[p]).bit_count()%2:a|=1<<p
        while a:
            p=(a&-a).bit_length()-1
            if p not in check:
                check[p]=a;out.append([i for i in range(n) if a>>i&1]);break
            a^=check[p]
    return out
def build(v):
    if 'rotated' in v:
        from rotated import patch
        x,z=patch(v['rotated'])
    elif 'mask' in v:
        def expand(s):
            L=v['L'];h=[[] for _ in range(v['mask']['m'+s]*L)]
            for i,j,t in v['mask']['e'+s]:
                for k in range(L):h[i*L+(k+t)%L].append(j*L+k)
            return list(map(sorted,h))
        x,z=expand('x'),expand('z')
    elif 'census' in v:
        from zipfile import ZipFile
        with ZipFile('benchmarks/challenge-codes.zip') as archive:
            d=json.loads(archive.read('codes/'+v['census']+'.json'))
        x,z=d['checks']['X'],d['checks']['Z']
    elif 'source' in v:
        doc=json.loads(Path('results',v['source']+'.json').read_text())
        cut=v.get('cut',[])
        order=[q for q in range(doc['n']) if q not in cut]
        inv={q:i for i,q in enumerate(order)}
        x,z=([[inv[q] for q in row if q in inv] for row in doc[k] if any(q in inv for q in row)] for k in ['hx','hz'])
    else:
        def a(m):
            e=[[] for _ in range(m*L)]
            for i,j,d in v['e']:
                for q in range(L):e[i*L+(q+d)%L].append(j*L+q)
            return e
        L=v['L'];r=v['a']*L;b=v['b']*L;A=a(v['a'])
        x=[sorted(row+[b+i,b+(i//L)*L+(i-1)%L]) for i,row in enumerate(A)]
        z=[[j,(j//L)*L+(j+1)%L] for j in range(b)]
        for i,row in enumerate(A):
            for j in row:z[j].append(b+i)
        z=list(map(sorted,z))
    return x,z
def run(v,pool,lib,part,N):
    x,z=build(v);n=v['n'];seq=v['roots']
    if seq is None:
        seq=list(range(n));random.Random(98137).shuffle(seq)
    def matrix(h):
        a=bytearray(n*len(h))
        for i,row in enumerate(h):
            for j in row:a[i*n+j]=1
        return bytes(a)
    root=(C.c_int*len(seq))(*seq)
    hx,hz=matrix(x),matrix(z)
    assert hashlib.sha256(hx+hz).hexdigest()==v['digest']
    for key,c,s,mat,stab in [('X',z,x,hz,hx),('Z',x,z,hx,hz)]:
        test=logical(c,s,n)
        assert len(test)==v['k']
        T=matrix(test);cap=v[key]-1
        def job(i):
            out=(C.c_ubyte*n)();nodes=C.c_uint64()
            j=part+i*N;start=time.monotonic()
            ans=lib.exclude(n,len(c),len(s),len(test),mat,stab,T,cap,len(seq),0,int(len(seq)==n),j,4*N,root,out,C.byref(nodes))
            assert ans==0,(v['name'],key,j,ans,[q for q in range(n) if out[q]])
            return dict(name=v['name'],key=key,cap=cap,partition=j,parts=4*N,nodes=nodes.value,seconds=time.monotonic()-start,hit=ans,hash=v['digest'])
        for row in pool.map(job,range(4)):
            print(json.dumps(row),flush=True)
if __name__=='__main__':
    lib=C.CDLL('/tmp/ex.so');lib.exclude.argtypes=[C.c_int]*4+[C.c_void_p]*3+[C.c_int]*6+[C.c_void_p]*3
    shard=int(os.environ['XIPER_SHARD_INDEX'])-1;N=int(os.environ['XIPER_SHARD_TOTAL'])
    assert 0<=shard<N
    with ThreadPoolExecutor(4) as pool:
        for v in json.load(open('/tmp/ex_input.json')):run(v,pool,lib,shard,N)
