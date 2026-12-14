"""Join every preassigned seed to one successful worker and one packed row.

The cell summary uses original single-block data. All reproduction paths are
relative to the checkout. The stored worker ID can be looked up in xiper_runs.
"""
import base64
import csv
import hashlib
import json
import sys
import zlib
from collections import Counter,defaultdict
from stats import XDIR,MC,ROOT,OUT,PILOT,KEY,csvout,read
import coarse,coarse_audit,resume_points
from cs_launch import CSREF


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def kind(tag):
    if tag in PILOT:
        return 'pilot'
    if tag == 'cs_hi':
        return 'paired'
    if tag == CSREF:
        return 'calibration'
    return 'production'


def address(tag):
    if tag in coarse.full:
        return coarse_audit.take(coarse_audit.group_for(tag),tag)
    return resume_points.collect(tag,['outcomes.jsonl','env.jsonl'])


def entries(tag):
    folder, trace = address(tag)
    f = folder/'outcomes.jsonl'
    expected = {}
    for i, item in enumerate(trace['entries']):
        assert item['state']=='completed' and item['result']=='passed'
        rid = item.get('runId') or item['shard_id']
        point,rows = json.loads(zlib.decompress(base64.b64decode(item['point'], validate=True)))
        assert i == point
        for row in rows:
            assert row[-1] not in expected
            expected[row[-1]] = (point,rid,row)
    assert sorted(q[-1] for q in expected.values()) == sorted(read(MC/tag/'jobs.json'))
    with f.open('rb') as sample:
        for n,line in enumerate(sample,1):
            v = json.loads(line)
            i,rid,job = expected.pop(v['seed'])
            assert job == [v[t] for t in KEY+('shots','seed')]
            val = v['failure_le']
            orders = v.get('orders',[0])
            if isinstance(val,list):
                assert orders == [0,2,3,4] and kind(tag) in ('calibration','paired')
                bits,fail = val,v['failures']
            else:
                assert orders == [0] and kind(tag) in ('pilot','production')
                bits,fail = [val],[v['failures']]
            hashes = []
            for o,b,h in zip(orders,bits,fail,strict=True):
                buf = base64.b64decode(b,validate=True)
                assert len(buf)*8 == v['shots'] and int.from_bytes(buf,'little').bit_count() == h
                hashes.append(hashlib.sha256(buf).hexdigest())
            yield dict(experiment=kind(tag),campaign=tag,point=i,
                       **{k:v[k] for k in KEY},seed=v['seed'],shots=v['shots'],
                       orders=' '.join(map(str,orders)),failures=' '.join(map(str,fail)),
                       source=str(f.relative_to(ROOT)),line=n,worker_id=rid,
                       row_sha256=hashlib.sha256(line).hexdigest(),
                       bits_sha256=' '.join(hashes),stim_sha256=v['stim_sha256'])
    assert not expected


def merged(records,save):
    group = defaultdict(list)
    for v in records:
        if v['experiment']=='production':
            group[tuple(v[k] for k in KEY)].append(v)
    result = []
    for file in ('main','expanded','selective','marks','residue'):
        for r in table(MC/(file+'.csv')):
            key = tuple(float(r[k]) if k=='p' else int(r[k]) if k=='rounds' else r[k] for k in KEY)
            samples = group.pop(key)
            assert sorted(map(int,r['seeds'].split())) == sorted(v['seed'] for v in samples)
            assert sum(v['shots'] for v in samples)==int(r['shots'])
            assert sum(int(v['failures']) for v in samples)==int(r['failures'])
            hashes = {v['stim_sha256'] for v in samples}
            assert len(hashes)==1
            result.append(dict(**r,stim_sha256=hashes.pop(),batches=len(samples)))
    assert len(result)==3556 and not group
    result.sort(key=lambda r:(int(r['rounds']),r['code'],r['schedule'],r['model'],r['basis'],float(r['p'])))
    csvout(MC/'rates.csv',result,save)


def verify(save=False,subset=()):
    dirs = sorted(f.parent.name for f in MC.glob('*/jobs.json'))
    jobs = [r for t in (subset or dirs) for r in entries(t)]
    assert len({r['seed'] for r in jobs}) == len(jobs)
    total = Counter()
    for r in jobs:
        total[r['experiment']] += r['shots']
    if not subset:
        assert len(jobs)==6522 and total==dict(production=276692992,paired=524288,
                                                calibration=896,pilot=4931584)
        ledger = table(OUT/'xiper_runs.csv')
        active = {v['run_id'] for v in ledger if v['kind']=='point' and v['result']=='passed'}
        assert all(v['worker_id'] in active for v in jobs)
        merged(jobs,save)
        csvout(MC/'seed_index.csv',sorted(jobs,key=lambda x:(x['campaign'],x['point'],x['seed'])),save)
    print('PASS trial crosswalk',len(jobs),'seeds,',dict(total),flush=True)


if __name__=='__main__':
    verify('save' in sys.argv,sys.argv[2:] if sys.argv[1:2]==['subset'] else ())
