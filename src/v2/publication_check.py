"""Offline publication integrity. Tex inputs and the compiled, reviewed
PDFs are archived verbatim. Plot and table regeneration is checked upstream.
"""
from codes import ROOT,OUT,read,put,digest
from pathlib import Path
import re,sys,shutil,subprocess,unicodedata
from collections import Counter
HOME=ROOT/'paper'
REF=re.compile(r'\\(?:input|rowsfrom|includegraphics)(?:\[[^]]*\])?\{([^{}#]+)\}')
def inputs():
    waiting=[HOME/'main.tex'];known=set()
    while waiting:
        p=waiting.pop()
        if p in known:continue
        known.add(p)
        if p.suffix=='.pdf':continue
        t=p.read_text()
        assert not re.search(r'(?i)TODO|FIXME|replace me|PLACEHOLDER|TBD',t),p
        for q in REF.findall(t):
            assert '..'not in q and not q.startswith('/')
            item=HOME/q
            if not item.suffix:item=item.with_suffix('.tex')
            assert item.is_file(),item
            waiting.append(item)
    actual=set(HOME.glob('*.tex'))|set((HOME/'generated').glob('*.tex'))|set((HOME/'figures').glob('*.pdf'))
    assert known==actual,(known-actual,actual-known)
    return known
def printed(p):
    """Check copyable generator tokens in the typeset document, including zero blocks."""
    from read_tables import rows
    actual=subprocess.check_output(['pdftotext','-layout',str(p),'-'],text=True)
    actual=Counter(' '.join(line.split())for line in unicodedata.normalize('NFKC',actual).splitlines())
    wanted=Counter()
    for name in ('supports','shifts','masks','changes','clocks','full-clock',
                 'parity-clock','ternary-clock','mask-clocks'):
        for row in rows(name):
            text=' '.join(row).replace('$','').replace('_','')
            wanted[' '.join(text.split())]+=1
    # The period-three Fano matching is specified in a small separate array.
    for letter in 'abm':
        data,=[r.strip()for r in (HOME/'generators.tex').read_text().splitlines()
               if r.strip().startswith(letter+'_j&')]
        wanted[' '.join(data.rstrip('\\').replace('_','').replace('&',' ').split())]+=1
    assert not wanted-actual,('PDF rows changed at typesetting',wanted-actual)
    print('PASS typeset generators and clocks',sum(wanted.values()),'rows',flush=True)
    # Text extraction can split a thin space, ligature, or mathematical
    # minus differently across Poppler builds. Retain all digits, signs,
    # punctuation and row multiplicities while ignoring spacing.
    def normalized(s):
        return ''.join(s.split()).replace('–','--').replace('−','-').replace('∗','*')
    available=Counter()
    for s,count in actual.items():available[normalized(s)]+=count
    values=Counter()
    for name in ('parallel','budgets','circuits','footprint','locations','cs',
                 'shortest','slopes','mask-comparison','grid'):
        if not (HOME/'generated'/(name+'.tex')).exists():continue
        for fields in rows(name):
            literal=' '.join(fields).replace(r'\,','').replace('$','').replace('^{*}','*')
            literal=re.sub(r'\\code\{(\d+)\}\{(\d+)\}\{(\d+)\}',r'[[\1,\2,\3]]',literal)
            values[normalized(literal)]+=1
    assert not values-available,('typeset numerical table missing rows',values-available)
    print('PASS typeset numerical tables',sum(values.values()),'rows',flush=True)
def validate_pdf(p):
    b=p.read_bytes()
    assert b.startswith(b'%PDF-')and b.rstrip().endswith(b'%%EOF')
    assert b'/Subtype /Image'not in b and b'/Subtype/Image'not in b,p
    if shutil.which('pdfimages'):
        output=subprocess.check_output(['pdfimages','-list',str(p)],text=True)
        assert not any(re.match(r'^\s*\d',r)for r in output.splitlines()),p
    if shutil.which('pdffonts'):
        fonts=subprocess.check_output(['pdffonts',str(p)],text=True)
        assert 'Type 3 ' not in fonts,p
        for row in fonts.splitlines()[2:]:
            assert row.split()[-5]=='yes',(p,row)
    if shutil.which('pdftotext')and p.name=='main.pdf':
        printed(p)
        text=unicodedata.normalize('NFKC',subprocess.check_output(['pdftotext',str(p),'-'],text=True))
        assert '??'not in text and 'Weight-five' in text and 'Desargues' in text and 'References' in text
    if shutil.which('pdfinfo'):
        output=subprocess.check_output(['pdfinfo',str(p)],text=True)
        return int(re.search(r'Pages:\s+(\d+)',output)[1])
def manifest(save=False):
    src=inputs()
    target=HOME/'manifest.json'
    files=sorted(src|{HOME/'main.pdf',HOME/'curves.pdf'})
    out={}
    if save:
        log=(HOME/'main.log').read_text(errors='replace')
        assert 'Overfull'not in log and 'undefined references'not in log and 'undefined citations'not in log
        assert (HOME/'main.pdf').stat().st_mtime_ns>=max(q.stat().st_mtime_ns for q in src)
    ref=None if save else read(target)
    for p in files:
        name=str(p.relative_to(HOME))
        out[name]=dict(sha256=digest(p),bytes=p.stat().st_size)
        if p.suffix=='.pdf':
            n=validate_pdf(p)
            if n is None:
                assert not save
                n=ref['files'][name]['pages']
            if p.parent.name=='figures':assert n==1
            else:assert n>=20
            out[name]['pages']=n
    record=dict(schema='qldpc.paper.v1',entry='main.tex',pdf='main.pdf',curves='curves.pdf',files=out)
    if save:put(target,record)
    assert read(target)==record
    print('PASS publication',len(out),'inputs and outputs, pages',out['main.pdf']['pages'],out['curves.pdf']['pages'],flush=True)
def links():
    for path in [ROOT/'README.md',ROOT/'results/RESULTS_SUMMARY.md',OUT/'README.md',
                 OUT/'companion/README.md',ROOT/'results/qldpc_challenge_pr/README.md']:
        for href in re.findall(r'\]\(([^() ]+)\)',path.read_text()):
            f=href.split('#')[0]
            if not f or '://'in f:continue
            dst=(path.parent/f).resolve()
            assert dst.is_relative_to(ROOT) and dst.exists(),(path,href)
if __name__=='__main__':
    if 'draft'in sys.argv:
        print('draft',len(inputs()),validate_pdf(HOME/'main.pdf'))
    else:manifest('save'in sys.argv);links()
