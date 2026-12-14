"""Retry a lost bundle split. The original contents are left untouched.
The reducer carries one XOR parity block to tolerate a single lost part.
The complete byte stream must match the original SHA-256.
"""
import cloud,hashlib,shutil,base64,sys,shlex
from pathlib import Path
from codes import read,digest
import zlib

def setup(old,new):
    cloud.project()
    root=cloud.ROOT;prev=root/old;dest=root/new
    assert not (dest/'scope.txt').exists()
    dest.mkdir(exist_ok=True)
    for file in ['bundle.sh','points','manifest-input.json']:shutil.copyfile(prev/file,dest/file)
    h=read(prev/'manifest-input.json')['digest']
    assert h==digest(dest/'bundle.sh')
    rows=[line.split(b' ',1)for line in (dest/'points').read_bytes().splitlines()]
    assert all(int(t)==i for i,(t,r)in enumerate(rows))
    assert zlib.decompress(base64.b64decode(b''.join(r for i,r in rows)))==(dest/'bundle.sh').read_bytes()
    masks=0
    for i,r in rows:masks^=int.from_bytes(r,'little')
    s=base64.b64encode(masks.to_bytes(3250,'little')).decode()
    script=f'''from pathlib import Path
import os,base64,zlib
src=Path(os.environ['XIPER_RUN_IN'])
sizes={[len(r)for i,r in rows]!r}
parts={{int(f.name.split('-')[1]):f.read_bytes() for f in src.glob('*/part-*')}}
missing=set(range(len(sizes)))-set(parts)
if missing:
    j,=missing
    code=int.from_bytes(base64.b64decode("{s}"),'little')
    for b in parts.values():code^=int.from_bytes(b,'little')
    parts[j]=code.to_bytes(3250,'little')[:sizes[j]]
body=zlib.decompress(base64.b64decode(b''.join(parts[j]for j in range(len(sizes))),validate=True))
(Path(os.environ['XIPER_RUN_OUT'])/'bundle.sh').write_bytes(body)
'''
    rd='set -eu; cp "$XIPER_RUN_IN/index.json" "$XIPER_RUN_OUT/index.json"; python3 -c '+shlex.quote(script)+'; echo "'+h+'  $XIPER_RUN_OUT/bundle.sh" | sha256sum -c -'
    assert len(rd)<8000
    print('split',len(rows),'reducer',len(rd),flush=True)
    cloud.start(new,[],read(prev/'job.json')['command'],dest/'points',16,10,reduce=rd,threads=1,memory=2)
if __name__=='__main__':setup(*sys.argv[1:])
