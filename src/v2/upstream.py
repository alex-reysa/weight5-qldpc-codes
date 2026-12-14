"""Build a small, pinned offline verifier archive from the read-only sparse clone.
Files are unmodified and carry the source repository's Apache-2.0 license.
"""
from codes import *
from zipfile import ZipFile,ZipInfo,ZIP_DEFLATED
COMMIT='1bb55bfb58f953770019f626afde8ff22e33054a'
STORE=ROOT/'benchmarks/challenge-validator.zip'
def add(z,name,data):
    o=ZipInfo(name,date_time=(2026,12,13,0,0,0));o.external_attr=0o100644<<16
    z.writestr(o,data,compress_type=ZIP_DEFLATED,compresslevel=9)
def build():
    d=ROOT/'results/runs/v2-upstream'
    def git(*args):return subprocess.check_output(['git','-C',str(d),*args])
    assert git('rev-parse','HEAD').decode().strip()==COMMIT
    selected=[p for p in sorted((d/'verify').glob('*.py')) if not p.name.startswith(('test_','setup_'))]
    selected+=sorted((d/'schema').glob('*.json'))
    selected+=[d/'CONTRIBUTING.md',d/'notes/TEMPLATE.md',d/'notes/README.md',d/'.github/pull_request_template.md',d/'TRACKS.md']
    manifest={}
    with ZipFile(STORE,'w') as z:
        for f in selected+[d/'LICENSE',d/'CITATION.cff']:
            path=str(f.relative_to(d))
            b=f.read_bytes() if f.exists() else (ROOT/'results/runs/census'/path).read_bytes()
            sha=hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
            assert git('rev-parse',COMMIT+':'+path).decode().strip()==sha
            add(z,path,b);manifest[path]=sha
        add(z,'SOURCE.json',json.dumps(dict(url='https://github.com/unitaryfoundation/qldpc-challenge',commit=COMMIT,git_blobs=manifest),indent=1)+'\n')
    print(digest(STORE))
def use(work):
    with ZipFile(STORE) as z:
        d=json.loads(z.read('SOURCE.json'));assert d['commit']==COMMIT
        assert sorted(z.namelist())==sorted([*d['git_blobs'],'SOURCE.json'])
        for f,h in d['git_blobs'].items():
            assert not Path(f).is_absolute() and '..' not in Path(f).parts
            b=z.read(f);assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==h
        z.extractall(work)
    with ZipFile(ROOT/'benchmarks/challenge-codes.zip') as z:
        assert z.read('schema/code.schema.json')==(Path(work)/'schema/code.schema.json').read_bytes()
    sys.path.insert(0,str(Path(work)/'verify'))
if __name__=='__main__':build()
