"""Write a source and evidence archive with an internal SHA-256 manifest."""
from pathlib import Path
from hashlib import sha256
import io,zipfile,subprocess
root=Path('results');base='qldpc-frontier/'
rev='dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0'
path=root/'qldpc_reproduction.zip'
def create():
    files={p for p in root.rglob('*') if p.is_file() and p!=path and p.name!='challenge.tar.gz' and not p.name.startswith('.')}
    files.update(Path('src').glob('*.c'));files.update(Path('src').glob('*.py'))
    files.update([Path('verify_results.py'),Path('RESEARCH_LOG.md')])
    pinned=['rust/Cargo.toml','rust/Cargo.lock','rust/crates','.cargo/config.toml','LICENSE','NOTICE.md','CITATION.cff','cssdist/LICENSE.txt']
    tar=subprocess.check_output(['git','-C','tools/QEDist','archive','--format=zip',rev,*pinned])
    hashes=[]
    def put(name,data):
        hashes.append(sha256(data).hexdigest()+'  '+name+'\n')
        info=zipfile.ZipInfo(base+name,date_time=(2026,12,13,0,0,0))
        info.compress_type=zipfile.ZIP_DEFLATED
        z.writestr(info,data,compresslevel=6)
    with zipfile.ZipFile(path,'w') as z:
        for p in sorted(files):put(str(p),p.read_bytes())
        with zipfile.ZipFile(io.BytesIO(tar)) as git:
            for f in git.namelist():
                if not f.endswith('/'):put('tools/QEDist/'+f,git.read(f))
        put('SHA256SUMS',''.join(hashes).encode())
    with zipfile.ZipFile(path) as z:
        lines=z.read(base+'SHA256SUMS').decode().splitlines()
        assert len(lines)+1==len(z.namelist())==len(set(z.namelist()))
        for row in lines:
            h,f=row.split('  ',1)
            assert sha256(z.read(base+f)).hexdigest()==h
        assert all(base+f in z.namelist() for f in ['verify_results.py','results/RESULTS_SUMMARY.md','tools/QEDist/rust/Cargo.lock','src/fast_qec.c','src/exclude.c'])
    print(len(lines),'files checked',path.stat().st_size,'bytes',sha256(path.read_bytes()).hexdigest())
if __name__=='__main__':create()
