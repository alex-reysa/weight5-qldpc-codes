"""Reuse the authenticated pulse module and the archived residue worker.

The pulse-source mount provides the exact same pulse_memory.py as in
the original residue launch. Each shard runs its pulse points first.
"""
from codes import ROOT,digest,read
import json,zlib,re,base64

def materialize(d,files,cfg,ids,save):
    from coarse import D,M,engine
    assert engine('residue')=='bp_pipe' and not cfg['ex']
    pulse=ROOT/'src/v2/pulse_memory.py'
    source=(D/engine('pulse')/'bundle.sh').read_text()
    data=json.loads(zlib.decompress(base64.b64decode(re.search(r'b64decode\("([A-Za-z0-9+/=]+)"',source)[1])))
    assert data['pulse_memory.py'].encode('latin1')==pulse.read_bytes()
    for packages in cfg['shards']:
        ready=False
        for name,i,j,t in packages:
            assert engine(name)==ids[j]
            if name=='pulse':ready=True
            if name=='residue':assert ready
    original=read(D/'residue/job.json')
    for f,h in original['files'].items():
        assert digest(M/'residue/examples.json' if f.endswith('examples.json')else ROOT/f)==h
    # Reuse the original source and command, adjusting only the mount index.
    # The original static module is not included in this second run.
    tail=original['command'].split('; ',1)[1].replace('$XIPER_RUN_IN/0/',f'$XIPER_RUN_IN/{ids.index("bp_pipe")}/')
    assert tail.startswith('python3 /tmp/strong_cloud.py ') and tail.endswith('/tmp/v/bin/python /tmp/strong_worker.py')
    runner=(ROOT/'src/v2/coarse_worker.py').read_text()
    runner=runner[:runner.index('    if v[\'ex\']')]+runner[runner.index("    f=Path('/tmp/qgrid')"):]
    needle="            subprocess.run(['sh','-e'],input=src,env=env,check=True)"
    assert runner.count(needle)==1
    body="""            if tag=='residue':
                assert sha(Path('/tmp/pulse_memory.py').read_bytes())=='HASH'
                Path('/tmp/examples.json').write_bytes(Path('/tmp/orders.json').read_bytes())
                src=COMMAND
""".replace('HASH',digest(pulse)).replace('COMMAND',repr(tail.encode()))
    runner=runner.replace(needle,body+needle)
    data=(M/'residue/examples.json').read_bytes()
    q=d/'final_worker.py';c=d/'orders.json'
    compile(runner,str(q),'exec')
    if save:
        q.write_text(runner);c.write_bytes(data)
    assert q.read_text()==runner and c.read_bytes()==data
    return [str(q.relative_to(ROOT)),files[1],'src/v2/strong_cloud.py',str(c.relative_to(ROOT))],'python3 -u /tmp/final_worker.py'
