"""Rebuild six large local caches from the original compressed records.

Never replace a user-modified file. The two reducers are also authenticated
against their complete Xiper manifests by the normal evidence replay.
"""
import base64
import gzip
import hashlib
import os
from functools import lru_cache
from pathlib import Path
import tempfile

ROOT=Path(__file__).resolve().parents[2]
A=Path('results/xiper_downloads/flow3/out/ranges.bin')
B=Path('results/xiper_downloads/flow3_retry3/out/ranges.bin')
C=Path('results/v2/search/threecolour/10_21_19.json')
T=Path('results/v2/recovery')
SOURCES={
    A:('7d9e44e1e90620fffdb4d3ff2b06e15d18bfc98625af1231e85a6e8c667fde89',
       'e475dfc1f267d0a0b42ca297ac56fd6fda9ccbc59fd5e1478562a2b82e690f23'),
    B:('6cff14d388f5507f1144b50f0ac0221e5bddc6058e91193010c2b35a856ca657',
       '8dc67ce210cb92639290b1c55bbab9f9546fb97d276f80578fc1cff142800ab7'),
    C:('bdceb15bc7a5e74c526f99976ba9d7b15b176bf0d16debc0f29a497b24b46408',
       '94d2ad2aafcebab09dd41ee617cb712eb9c0e5569ff1d4c321d7a7186b581894')}
MERGED={T/'flow3/merged/ranges.bin':(A,B),
        T/'flow3_retry/merged/ranges.bin':(B,),
        T/'flow3_retry2/merged/ranges.bin':(B,)}
CACHES=set(SOURCES)|set(MERGED)


def check(file,buf):
    assert not file.is_symlink()
    if not file.exists():
        file.parent.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=file.parent)as temp:
            src=Path(temp)/'input'
            src.write_bytes(buf)
            try:os.link(src,file)
            except FileExistsError:pass
    assert file.read_bytes()==buf,('changed cache',file)


@lru_cache(None)
def verify(root=ROOT):
    if not __debug__:raise SystemExit('Enable Python assertions')
    for path,(packed,raw) in SOURCES.items():
        ext='.gz'if path==C else '.b64'
        blob=(root/Path(str(path)+ext)).read_bytes()
        assert hashlib.sha256(blob).hexdigest()==packed
        if path!=C:blob=base64.b64decode(b''.join(blob.splitlines()),validate=True)
        buf=gzip.decompress(blob)
        assert hashlib.sha256(buf).hexdigest()==raw
        check(root/path,buf)
    for dst,inputs in MERGED.items():
        check(root/dst,b''.join((root/src).read_bytes()for src in inputs))
    print('PASS compressed inputs and six derived caches',flush=True)


if __name__=='__main__':verify()
