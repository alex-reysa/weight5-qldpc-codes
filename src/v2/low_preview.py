"""Prepare a local replay of the small rank-shape proof for comparison."""
from low_replay import *
from codes import put
def preview():
    root=OUT/'search/lowdegree';book={}
    with tempfile.TemporaryDirectory()as d:
        src=compile_local(Path(d))
        cc=shutil.which('clang')or shutil.which('gcc')
        subprocess.run([cc,'-O3','-march=native','-pthread',ROOT/'src/v2/lowdegree.c','-o',src/'low'],check=True)
        for key in sorted(shapes()):
            counts,raw=scan(src,key)
            gg=normal(src,raw)
            book[key]=counts,gg
            if gg:print(key,counts[-1],len(gg),flush=True)
    cols=list(survivors(book))
    put(root/'preview.json',[[g,m.tolist(),ls]for g,m,ls in cols])
    print(len(cols),sum(len(ls)for g,m,ls in cols))
if __name__=='__main__':preview()
