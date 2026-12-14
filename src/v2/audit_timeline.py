"""Read the released Stim text directly, without the schedule generators.

Check register lifetimes, the code extracted each round, detector history,
basis, logical span, CX order and noise locations. Count charged locations
in each actual memory including reset, reuse, data readout and idle ticks.
"""
from collections import Counter, defaultdict
import csv
from functools import lru_cache
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys

HOME=Path(__file__).resolve().parents[2]/'results/v2'
CIR=HOME/'circuit'


@lru_cache(None)
def matrices(name,clock):
    f,=[p for p in (HOME/'controls'/(name+'.json'),HOME/'codes'/(name+'.json')) if p.exists()]
    d=json.loads(f.read_bytes())
    # Refined product clocks store each residue class contiguously.
    # Map original physical indices to the new coordinates by hand.
    p={'full21':3,'minimum21':7,'full22':2,'phase22':2,
       'bare21':2,'seven21':2,'five21':2}.get(clock,1)
    L=d['spec']['L'] if p>1 else 1
    assert L%p==0 and d['n']%L==0
    def label(i):
        j,u=divmod(i,L)
        return j*L+(u%p)*(L//p)+u//p
    assert sorted(map(label,range(d['n'])))==list(range(d['n']))
    return {k:[tuple(sorted(map(label,t))) for t in d['h'+k.lower()]] for k in 'XZ'}


def filepath(v,b,m):
    name,s,r=v['code'],v['schedule'],v['rounds']
    dst=CIR/name
    prefix=s
    if s in ('cycle11','free7','selective10','full21','full22','phase22','seven21','five21','minimum21','bare21'):
        dst=CIR/'selective'/name
        if s in ('cycle11','free7'):dst=dst/s
        elif s!='selective10':dst=dst/'refine'/s
        prefix='memory'
    return dst/f'{prefix}_{b}_{r}_{m}.stim.gz'


def bits(ids):
    return sum(1<<i for i in ids)


def rank(rows):
    piv={}
    for word in rows:
        while word:
            j=word.bit_length()
            if j not in piv:
                piv[j]=word
                break
            word^=piv[j]
    return len(piv)


def records(targets,measured):
    q=tuple(sorted(measured+int(w[4:-1])for w in targets))
    assert all(0<=j<measured for j in q) and len(set(q))==len(q)
    return q


def audit(v,b,m,source):
    si=m=='si1000'
    r,n,k,Q,ticks=[int(v[j])for j in ('rounds','n','k','qubits','ticks')]
    matrix=matrices(v['code'],v['schedule'])
    reset=.002 if si else .001
    measure=.005 if si else .001
    slow=.0001 if si else .001
    costs=Counter()
    reg={}                 # physical qubit -> current lifetime
    basis=[]               # basis of each lifetime
    contacts=[]            # data neighbours of that lifetime
    bridges=[]             # CXs between ancillary lifetimes
    measured=[]            # record index -> lifetime
    history=defaultdict(list)
    detectors=Counter()
    logicals={}
    devices=set()
    data={}
    read_data={}
    layer=0
    # x_before[u] records which X ancillas already touched u. The XOR
    # accumulated by a Z ancilla must vanish for a correct extraction.
    x_before=[0]*n
    mediated={}
    head=hashlib.sha256()
    for chunk in source.split(b'TICK\n'):
        used=set()
        post={}
        pre={}
        two=[]
        idle={}
        mr=False
        for row in chunk.splitlines():
            fields=row.split()
            op=fields[0]
            if op==b'DETECTOR':
                detectors[records(fields[1:],len(measured))]+=1
                head.update(row+b'\n')
                continue
            if op.startswith(b'OBSERVABLE_INCLUDE('):
                j=int(op[19:-1])
                assert j not in logicals
                logicals[j]=records(fields[1:],len(measured))
                head.update(row+b'\n')
                continue
            args=list(map(int,fields[1:]))
            assert args
            if op.endswith(b')'):
                err,rate=op[:-1].split(b'(')
                p=float(rate)
                if err==b'DEPOLARIZE1':
                    assert p not in idle
                    idle[p]=set(args)
                    assert len(args)==len(idle[p])
                elif err==b'DEPOLARIZE2':
                    assert p==.001 and two==args
                    two=[]
                else:
                    assert err in (b'X_ERROR',b'Z_ERROR')
                    mark='Z' if err==b'X_ERROR' else 'X'
                    for q in args:
                        if q in post:
                            assert post.pop(q)==mark and p==reset
                        else:
                            assert q not in used and q not in pre and p==measure
                            pre[q]=mark
                continue
            head.update(row+b'\n')
            size=len(used)
            used.update(args)
            assert len(used)==size+len(args)
            if op==b'CX':
                assert 0<layer<ticks and not two and len(args)%2==0
                two=args
                costs['cx_layers']+=1
                for u,w in zip(args[::2],args[1::2]):
                    a,z=reg[u],reg[w]
                    if u in data:
                        assert w not in data and basis[z]=='Z'
                        i=data[u]
                        contacts[z].append(i)
                        mediated[z]^=x_before[i]
                        costs['data_cx']+=1
                    elif w in data:
                        assert basis[a]=='X'
                        i=data[w]
                        contacts[a].append(i)
                        x_before[i]^=1<<a
                        costs['data_cx']+=1
                    else:
                        assert basis[a]=='X' and basis[z]=='Z'
                        bridges[a].append(z)
                        bridges[z].append(a)
                        costs['flag_cx']+=1
                continue
            assert op in (b'RX',b'R',b'MX',b'M')
            typ='X' if op.endswith(b'X') else 'Z'
            mr=True
            if op.startswith(b'R'):
                assert layer<ticks
                for q in args:
                    assert q not in reg and q not in pre
                    if not layer:assert typ==b
                    else:assert q not in data
                    reg[q]=len(basis)
                    basis.append(typ)
                    contacts.append([])
                    bridges.append([])
                    if typ=='Z':mediated[reg[q]]=0
                    post[q]=typ
            else:
                for q in args:
                    i=reg.pop(q)
                    assert typ==basis[i]==pre.pop(q)
                    if q in data:
                        assert layer==ticks and typ==b
                        read_data[len(measured)]=data[q]
                    elif contacts[i]:
                        assert layer<ticks
                        hist=(typ,tuple(sorted(contacts[i])))
                        history[hist].append(len(measured))
                    measured.append(i)
        assert not pre and not post and not two
        if layer==ticks:
            assert used==set(data) and not idle
            break
        if not layer:
            assert len(used)==n
            data={q:i for i,q in enumerate(sorted(used))}
            devices=used|idle[slow]
            assert len(devices)==Q
        assert used<=devices
        rest=devices-used
        expected={slow:rest} if rest else {}
        if si and mr and rest:expected[.002]=rest
        assert idle==expected
        resting_data=len(rest.intersection(data))
        resting_ancilla=len(rest.intersection(reg))-resting_data
        for field,count in [('idle',len(rest)),('data_idle',resting_data),
                            ('live_ancilla_idle',resting_ancilla)]:
            costs[field]+=count
            if mr:costs[field+'_with_mr']+=count
        head.update(b'TICK\n')
        layer+=1
    assert layer==ticks and source.count(b'TICK\n')==ticks
    assert not reg and len(read_data)==n and len(measured)==len(basis)
    assert len(detectors)==sum(detectors.values())==int(v['n_'+b])
    assert all(u==0 for u in mediated.values())
    assert costs['cx_layers']==int(v['cx_layers'])
    checks=Counter((kind,s)for kind,rows in matrix.items()for s in rows)
    assert max(checks.values())==1
    assert set(checks)==set(history) and all(len(x)==r for x in history.values())
    assert costs['data_cx']==r*sum(len(s)for kind,s in checks)
    need=Counter()
    data_at={q:i for i,q in read_data.items()}
    for (kind,s),times in history.items():
        if kind!=b:continue
        need[(times[0],)]+=1
        need.update(zip(times,times[1:]))
        need[(times[-1],*sorted(data_at[q]for q in s))]+=1
    flags=0
    for h,i in enumerate(measured):
        if h in read_data:continue
        peers=bridges[i]
        if not contacts[i]:
            flags+=1
            assert len(peers)==2 and peers[0]==peers[1] and contacts[peers[0]]
            if basis[i]==b:need[(h,)]+=1
        else:
            assert all(not contacts[j] for j in peers)
    assert detectors==need
    assert set(logicals)==set(range(k))
    ops=[bits(read_data[q]for q in support) for support in logicals.values()]
    opp='X' if b=='Z'else 'Z'
    assert all(not (x&bits(z)).bit_count()%2 for x in ops for z in matrix[opp])
    same=list(map(bits,matrix[b]))
    assert rank(same+ops)==rank(same)+k
    assert 2*flags==costs['flag_cx']
    assert len(basis)==n+flags+r*len(checks)
    assert Q*ticks==2*(costs['flag_cx']+costs['data_cx'])+2*len(basis)-n+costs['idle']
    assert n*(ticks-1)==costs['data_cx']+costs['data_idle']
    tally=dict(preparations=len(basis),readouts=len(measured),flag_uses=flags,
        data_cx=costs['data_cx'],flag_cx=costs['flag_cx'],idle=costs['idle'],
        idle_with_mr=costs['idle_with_mr'],data_idle=costs['data_idle'],
        data_idle_with_mr=costs['data_idle_with_mr'],
        live_ancilla_idle=costs['live_ancilla_idle'],
        live_ancilla_idle_with_mr=costs['live_ancilla_idle_with_mr'])
    return tally,head.hexdigest()


def compare(v,legacy=False):
    result=None
    for b in 'XZ':
        h=None
        for m in ('standard','si1000'):
            path=filepath(v,b,m)
            if legacy:path=CIR/'search'/v['code']/'lr_archive'/path.name
            try:
                tally,signature=audit(v,b,m,gzip.decompress(path.read_bytes()))
                if result is None:result=tally
                if h is None:h=signature
                assert h==signature and result==tally
            except Exception:
                print('timing audit at',path,flush=True)
                raise
    return dict((j,v[j])for j in ('code','schedule','rounds','qubits','ticks','cx_layers'))|result


def verify(save=False):
    from concurrent.futures import ProcessPoolExecutor
    with (CIR/'schedule_summary.csv').open()as f:rows=list(csv.DictReader(f))
    paths={filepath(v,b,m)for v in rows for b in 'XZ' for m in ('si1000','standard')}
    legacy={i for i,v in enumerate(rows)if v['code']=='qc_400_8_19'
            and v['schedule']in ('bare','flag','shared')}
    old={CIR/'search'/rows[i]['code']/'lr_archive'/filepath(rows[i],b,m).name
         for i in legacy for b in 'XZ'for m in ('standard','si1000')}
    assert len(old)==24 and len(paths)==1096
    assert paths|old==set(CIR.rglob('*.stim.gz'))
    assert {p.with_suffix('').with_suffix('.dem.gz') for p in paths|old}==set(CIR.rglob('*.dem.gz'))
    with ProcessPoolExecutor(3) as pool:
        out=list(pool.map(compare,rows))
        for i in sorted(legacy):
            assert compare(rows[i],True)==out[i]
    text=io.StringIO()
    w=csv.DictWriter(text,fieldnames=out[0],lineterminator='\n')
    w.writeheader()
    w.writerows(out)
    path=CIR/'resource_counts.csv'
    if save:path.write_text(text.getvalue())
    assert text.getvalue()==path.read_text()
    print('PASS independent gate, lifetime, logical, detector and noise audit',len(paths),'released plus',len(old),'exploratory circuits',flush=True)


if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions')
    verify('save'in sys.argv)
