"""Prepare an extra full-length clock worker from an immutable bp_pipe input."""
from pathlib import Path
import re,json,base64,zlib,sys
def setup(folder,source):
    encoded=re.search(r'b64decode\("([A-Za-z0-9+/=]+)"',source)[1]
    old=json.loads(zlib.decompress(base64.b64decode(encoded,validate=True)))
    for name in ('packed_bp.c','decoder_fast.py','schedules.py','pipeline.py','venv.sh'):
        (folder/name).write_bytes(old[name].encode('latin1'))
    head=old['pipe_worker.py']
    i=head.index("    if kind=='rot':")
    j=head.index("def outcome_bits",i)
    worker=head[:i]+'''    from pulse_memory import memory_clock
    cfg=json.load(open('/tmp/examples.json'))[name]
    order=cfg[kind]
    x,z,_=example(name,'shared')
    L=cfg['cycle']['L'];h=order['refine']
    idx=np.arange(x.shape[1]).reshape(-1,L//h,h).transpose(0,2,1).ravel()
    x,z=[v[idx[:len(v)]][:,idx]for v in (x,z)]
    return memory_clock(x,z,order,b,d,p,model)[0]
'''+head[j:]
    (folder/'strong_worker.py').write_text(worker)
if __name__=='__main__':setup(Path('/tmp'),Path(sys.argv[1]).read_text())
