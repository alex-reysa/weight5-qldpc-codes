"""One canonical JSON and one public research note per submission, no writes to GitHub."""
from release import *
from upstream import add,use,COMMIT,STORE
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import math,io,zipfile,time
import jsonschema
BUNDLE=ROOT/'results/qldpc_challenge_pr'
AUTHOR='@alex-reysa'
RECEIPTS=OUT/'challenge_reports'
def is_tile(d):return d['spec']['family']=='clean_tile'
def coords(d):return [list(w[1:]) for w in d['coordinates']]
def diameter(d):
    p=coords(d)
    return max(math.dist(p[i],p[j]) for row in d['hx']+d['hz'] for i in row for j in row)
def objects():
    return products()+[read(OUT/'companion'/(v+'.json')) for v in COMP]
def is_mask(d):return d['spec']['family']=='masked'
def is_exchange(d):return d['spec']['family']=='exchange'
def exchange_text(d):
    sp=d['spec'];a,b,c,e=sp['voltage']
    return (f"Set L = {sp['L']}. Let P map t to t+1 modulo L. Form A from the blocks P^v with exponent rows 0 0 0 | 0 {a} {b} | 0 {c} {e}. Set B = diag(I+P,I+P,I+P). For each block column j=0,1,2 and time t=0,...,L-1, put a one in column jL+t of M at the nonzero site of A in block row i, where i is character t of word j below. All other entries are zero.\n\n"
            +chr(96)+' | '.join(sp['marks'])+chr(96)+'\n\n'
            +"M is a permutation matrix. Over F2 use HX = [A+B M, B] and HZ = [B^T, A^T+B^T M^T].")
def mask_text(d):
    if d['name']=='mask_252_6_16':
        a=d['provenance']['selected']['generator']
        return ("Use seven groups of 18 sites, indexed from zero. P sends t to t+1 modulo 18. The j-th block column of A has I in row j and powers of P in rows j+1 and j+3 modulo seven, respectively. Read the two exponent lists from left to right. All other blocks are zero. Set B to seven copies of I+P on the diagonal.\n\n"
            +chr(96)+' | '.join(' '.join(map(str,r))for r in [a['shifts'][:7],a['shifts'][7:]])+chr(96)+'\n\n'
            +"The following seven words specify a permutation M. In column 18j+t retain the entry of A in block row given by digit t mod 3 of word j. Clear the other entries.\n\n"
            +chr(96)+' '.join(a['marks'])+chr(96)+'\n\n'
            +"Use HX = [A+B M, B] and HZ = [B^T, A^T+B^T M^T] over F2. In both rows and columns, sort each group by (t mod 3, floor(t/3)). The resulting 21 by 42 arrays of blocks of size six have two common blocks of equal exponent difference for every nonempty cross overlap.")
    from validate_mask import audit_mask
    groups,_,_=audit_mask(d)
    fmt=lambda rows:' | '.join(' '.join(f'{j},{r}' for j,r in sorted(v.items()))for v in rows)
    return (f"Use {d['spec']['cols']} columns of circulant blocks of size L = {d['spec']['L']}. Each group is a successive check block row. Each pair is (block column j, forward exponent e). A site jL+t occupies row iL+((t+e) mod L), with all indices from zero. Other blocks are zero.\n\n"
            +f"X rows\n\n"+chr(96)+fmt(groups[0])+chr(96)+"\n\nZ rows\n\n"+chr(96)+fmt(groups[1])+chr(96)+"\n\n"
            +"For every X and Z block-row pair the exponent differences on common columns occur an even number of times per residue. This gives CSS commutation.")
def cyc_text(d):
    sp=compressed(d)
    s,L=sp['s'],sp['L']
    e=' | '.join(' '.join(f'{i},{t}' for i,t in col) for col in sp['columns'])
    return (f'Use {s} by {s} blocks of size L = {L}. For each successive block column j of A, the following groups list its three (row i, shift t) entries, indexed from zero. Each entry maps jL+u to iL+(u+t mod L).\n\n'
            +f'`{e}`\n\n'
            +'Set B to the block diagonal matrix with I plus a one-step cyclic forward shift on every diagonal block. Concatenate [A | B] for the X checks and [transpose(B) | transpose(A)] for Z. All arithmetic is binary. The blocks commute because the same shift acts in every fibre.')
def tile_text(d):
    z=d['spec'];a=z['base'];L=a['lx']
    assert a['lx']==a['ly'] and a['bx']==a['by']==4
    seq=' '.join(k+str(j) for k,j in a['cuts'])
    last=', '.join(map(str,z['removed']))
    tail=(' Finally drop the zero-based positions '+last+' in the resulting matrix and drop rows made empty by that deletion.') if last else ''
    return (f'Start from the open tile of side L = {L} with column labels layer times L squared plus x times L plus y. Layers 0 and 1 are horizontal and vertical. The X offsets are `{a["f"]}` and `{a["g"]}` respectively. Swap the two lists and replace each coordinate t by 3 minus t for Z. For X sweep x from 0 through L minus 4 and y from minus 3 through L minus 1. Exchange the two ranges for Z. In both cases x is the outer loop. Clip to the square, discarding empty checks.\n\n'
            +f'Apply these cuts in order, using the original column labels.\n\n`{seq}`\n\n'
            +'A cut uses the first incident row on the indicated side as pivot. XOR it into the other incident row on that side if present, discard the pivot, then delete the column on both sides. Remove any empty rows and retain relative order.'+tail)
def make(d):
    tile=is_tile(d);kind='tile' if tile else 'lifted-product'
    if tile:
        x,z,_=construct(d['spec']);order=list(range(d['n']));summary=tile_text(d)
        label='open bilayer tile'
    elif is_exchange(d):
        kind='other'
        x,z,_=construct(d['spec']);order=list(range(d['n']));summary=exchange_text(d)
        label='weight-five product with selected endpoints moved'
    elif is_mask(d):
        kind='pair-partition-cpm'
        x,z,_=construct(d['spec']);order=list(range(d['n']));summary=mask_text(d)
        label='weight-five masked pair partition'
    else:
        spec,order,_,_=normalize(d);x,z,_=construct(spec);summary=cyc_text(d)
        label='weight-five cyclic lifted product'
    name=short(d)+' '+label
    inv=np.argsort(order).tolist();dist=dict(d=d['d'])
    for key,c,s in sectors(x,z):
        w=sorted(inv[j] for j in d['witnesses'][key][0])
        witness(c,s,w,d['distances'][key])
        dist[key]=dict(value=len(w),confidence='exact',witness=w)
    citations=['arXiv:2611.21709']+(['arXiv:2504.09171'] if tile else ['arXiv:2012.04068','arXiv:2610.12782','arXiv:2610.13880'])
    if is_mask(d):citations=['arXiv:2611.21709','arXiv:2607.14091']
    prov=dict(authors=[AUTHOR],origin='submission',novelty='unknown',
        construction=('Boundary shortening of the open planar tile of arXiv:2504.09171. ' if tile else 'Matching modification of a cyclic lifted product. ' if is_exchange(d) else 'Masked pair partition over a cyclic group. ' if is_mask(d) else 'Cyclic lifted product over a binary group algebra. ')+summary.replace('\n\n',' ').replace('`',''),
        harness='OpenAI Codex',references=citations,
        notes='Both CSS distances were certified locally by unhinted QEDist and an independent connected-support exclusion. Witnesses are included for the challenge verifier. No claim of server certification or literature priority.')
    if d['name'].startswith(('qc_','mask_','exchange_')):prov['model']='OpenAI GPT-6'
    r=dict(schema_version='0.7',name=name,code_type='CSS',n=d['n'],k=d['k'],checks=dict(X=sparse(x),Z=sparse(z)),distance=dist,provenance=prov,family=kind)
    if tile:r['locality']=dict(coordinates=coords(d),layers=2,interaction_radius=diameter(d))
    return r
@lru_cache(None)
def public():
    with open(ROOT/'results/public_census.csv') as f:return list(csv.DictReader(f))
def advance(d):
    n,k,d0=codekey(d);tile=is_tile(d)
    def eligible(r):
        if int(r['max_check'])>(8 if tile else 5):return False
        return not tile or (r['integer_coords']=='True' and float(r['max_span'])<=3 and int(r['capacity'])<=2)
    fair=[r for r in public() if eligible(r) and int(r['k'])>=k]
    L=[int(r['d']) for r in fair if int(r['n'])<=n];R=[int(r['n']) for r in fair if int(r['d'])>=d0]
    assert not L or max(L)<d0
    assert not R or min(R)>n
    base=('the integer bilayer subset with at most two qubits per site, check weight at most eight and coordinate span at most three per axis'
          if tile else 'entries with maximum check weight at most five')
    left=(f'At most {n} data qubits and at least {k} logical qubits gave a largest listed distance of {max(L)}.' if L else
          f'No comparison entry used at most {n} data qubits for at least {k} logical qubits.')
    right=(f'At d at least {d0} and k at least {k}, the smallest listed block had {min(R)} data qubits.' if R else
           f'The comparison set had no entry at d at least {d0} and k at least {k}.')
    return (f'At commit {COMMIT[:8]} I compared {base} using reported distances, which can include upper bounds. {left} {right} This is a finite snapshot comparison. The submitted score kd²/n is {d["Q"]:.5f}.')
def process(d):
    prov=d.get('provenance',{});sample=prov.get('selected',{});src=prov.get('search','').split('-')[0]
    if is_tile(d):
        return ('I tested open boundaries based on the two weight-eight tile patterns in arXiv:2504.09171. I used one- or two-row pivots and rejected changes that broke the box or weight bound. Seven saved variants were then tested for weight-one operators in the full stabilizer spaces. '
            +('For the larger parent, only 30 of 127 individual cut proposals passed the one-sector screen. The selected 485-qubit intermediate contained three single-qubit stabilizers. Removing them kept both logical distances.' if d['n']==482 else
              'The initial search used 16 greedy passes. The selected block has no weight-one stabilizers. Three such qubits were found in each of two other block sizes.'))
    if src=='periodic':
        return ('I used the incidence graph of the Fano plane and enumerated residual shifts of circumference 18 that pass the projected four-site test at 16. Six shift assignments were tested in both orientations. I solved for a bijection of marked entries by imposing the translated logical weight bounds in both sectors. Two of the twelve signed inputs survived. The selected matching has period three. I checked the two matrices as a masked pair partition of circulant size six and reran both distance tests.')
    if src=='endpoint':
        return ('I varied the shifts of a three-by-three array and used a perfect matching to move selected incidences forward by one site. I screened with two-column logical operators in both orientations. On a surviving array I solved Boolean constraints for the matching and added a constraint for each short logical and all its cyclic translates. The displayed choice passed after 14 successive short operators in that search. Both original and modified checks commute. Final distances were measured directly on the modified arrays.')
    if src=='four_lower':
        return ('I searched a six-row cubic incidence matrix of binary nullity two at circumference 18. I set the shifts on a spanning tree to zero and enumerated the seven remaining coordinates, screening with projected four-site intervals and six-site completions. Of the 46 equivalence representatives that passed at target 17, I ruled out 45 by a logical of weight below 17. The remaining assignment has distance 17 on each side.')
    if src in ('q1','q2'):
        a,b=('1.28 billion','1,215') if src=='q1' else ('1.92 billion','5,023')
        return (f'The parent sweep drew {a} voltage vectors and retained {b} instances for exact screening. One-site completions of projected weight-four words gave inexpensive distance upper bounds. The retained voltage came from the stream identified by seed {sample["seed"]}, thread {sample["thread"]}, draw {sample["index"]}. The sweep sampled with replacement.')
    if src=='gq15':
        return ('I searched the six distinct fifteen-row cubic projections of nullity five from the independent-row enumeration. I tested 360 fixed tree-gauge assignments with seed 120713. On the projection of minimum kernel weight six, five of the 80 circumference-13 trials reached 13 in both sectors. The selected assignment was trial 6 using zero-based indexing.')
    if src=='leaf2':
        L,g,a,b,c,u=sample['origin']
        return (f"I used the 3 by 3 cyclic array with first row 1, 1, 1 and remaining rows (1+x^{a}, 0, x^{c}) and (0, 1+x^{b}, x^{u}), modulo x^{L}+1. "
            f"The third column is then shifted by {sample['gauge']} positions to obtain the table below. The two occurrences on an entry add modulo two. "
            f"I screened 44,286,084 assignments over 54 circumferences by interval fillings, retaining a capped sample. I tested selected cases with unhinted sector solves. "
            f"The length-{L} screen used target {g}. The selected code received a separate exact exclusion in each sector.")
    if src=='irregL':
        return (f'I tested degree-two and degree-three supports and cubic multigraphs, including two shifts on one block. The voltage screen drew 394,985,476 assignments for 515 tasks. It retained 10,011 assignments, including repeats. I tested 9,968 distinct retained matrices against the current frontier. The selected job, thread and draw indices are {sample["origin"]}. In the following description, add multiple shifts on the same block modulo two.')
    if src=='ringB':
        return (f"I built weight-five binary masks with even cross overlaps and paired the common edges. After removing tree variables I used Smith form for the paired differences at composite lift sizes. I tested 216,328,482 assignments over 7,817 instances and kept a capped sample of 51,824 before removing unit multiples. The selected {sample['label']} input and affine enumeration index are {sample['origin']}. I checked full binary ranks, Tanner connectivity and absence of four-cycles within either check type. I then verified short witnesses or ran a sector solver on the retained cases.")
    if src=='complete3':
        return ('I fixed the first row and column of the three-by-three voltage matrix to zero and reduced by row and column permutations, transpose and simultaneous sign reversal. I tested both orientations against a library of 10,818 upper witnesses on three-by-two restrictions. The resulting screen retained 13,152 candidate classes over circumferences 17 through 70 for one- or two-sector exact screening.')
    if src=='anti1':
        return ('I completed projected quartets by shortest arcs. A second test used two endpoints per fibre, with complementary intervals on the chords. The search saved 699,513 threshold hits across the two supports, with per-thread caps. Symmetry reduction and score thresholds selected a subset for unhinted distance calculations. The same voltage can pass multiple thresholds.')
    if src=='ceiling':
        return ('I used one-site completions of projected quartets and a complementary interval test on each quartet. Among the Fano and ten-by-ten supports, 2,207 residual assignments could improve on 7.2 after gauge and symmetry reduction. Only two, possibly equivalent, achieved the stated parameters.')
    if src in ('regular','broad'):
        budget='1,853,200,000' if src=='regular' else '4,456,841,616'
        return (f'The square-base sweep drew {budget} voltage assignments. I solved small projected completion problems first and retained a capped sample in each score bin. The retained record has job, thread and draw indices {sample["origin"]}.')
    if src in ('parallelA','parallelB'):
        extra=('At circumference 22, an uncapped rerun left 4,881 assignments after the six-site screen. Five reached distance 22 on both sides.' if d['d']==22 else
               'The second sweep retained 70,972 assignments over several projection sizes and circumferences. The search used per-thread output limits.')
        return (f'I fixed a tree gauge on a nine-by-nine cubic support and tested projected words from both kernels. Four-site words give graphs with parallel edges. I also tested six-site completions obtained by adding two sites from a single fibre to the four original sites. {extra} The generator below is one surviving assignment.')
    if src=='splice':
        return ('I took a seven-by-seven Fano incidence matrix and a ten-by-ten Desargues incidence matrix at common circumference 12. Switching the endpoints of one edge in each connects the two components. I shuffled the two edge indices and the free shift using seed 3211. All of the first 100 trials attained 12 in both sectors. I checked one representative independently.')
    if src.startswith('pairF'):
        count=172 if d['n']==392 else 2
        return (f'I removed one incidence in each of two Fano planes. I tested four-site projected words away from the removed incidence and then checked the two restrictions. This left {count} pieces at the target bound. I crossed the exposed incidences and varied the remaining shift. All of the first 20 trials attained {d["d"]} in both sectors.')
    assert d['name'] in V1,d['name']
    return ('I varied a sum of three permutation matrices commuting with a cyclic right action. An initial action screen used 573,440 weight-five draws. I subsequently checked compact realizations by exact distance and relabelled the constant matching of the two-by-two factor to obtain the cyclic matrices below.')
def note(d,r):
    tile=is_tile(d);c=d['certification'];x,z=d['rank'];d0=d['d']
    why=('Boundary qubits can be removed while preserving the check diameter. The proposed layout uses at most two physical qubits per integer site and fits every check in a four-by-four box.' if tile else
         'A cubic incidence array whose binary projection has a nontrivial kernel gives several logical qubits. The shift assignment controls how far an undetectable operator must extend along each cycle. All checks and all combined qubit degrees here equal five.')
    miss=('A local pivot can lower the code distance, even when the rank calculation still gives 18 logical qubits. I kept the final block only after checking both sectors again.' if tile else
          'Good values of the completion bound frequently collapse under exact solution. In a separate mask trial, none of 800 high-rate eleven-column lifts exceeded eight in the first sector. On this candidate the independent exclusions below the stated distance both closed.')
    if is_mask(d):
        why='Zero blocks let each check meet five sites even when every pair of opposite checks has even intersection. I tested whether the extra solutions at composite circulant sizes could shorten a low-rate memory. Every check and every combined data degree equals five.'
        miss='Connectivity and absence of four-cycles still left 119,049,772 assignments with k equal to zero. I screened the retained positive-dimensional examples for low-weight logical operators before accepting this one.'
    if d['name']=='mask_252_6_16':
        why='A matching that changes with position around the cycle can raise the minimum logical weight. Moving one incidence of each check and data site leaves the rank and commutation relations intact. The selected matching yields weight five at every check and combined degree five at every qubit.'
        miss='The same restricted matching search gave no hit on 56 signed inputs of circumference 20 at target 17 or 12 of circumference 21 at target 18. This does not exclude general masks at those lengths.'
    if is_exchange(d):
        why='Translating selected endpoints independently along a cycle can shorten a block while retaining five incidences at each check and data qubit. An invertible binary change of variables preserves commutation and dimension. It can change distance.'
        miss='Several candidate matchings produced short logicals. The two-sector exclusion tests on the final matrices certify the improvement. The modified matrices also have no same-type Tanner four-cycles.'
    tools=('OpenAI GPT-6 in Codex.' if 'model' in r['provenance'] else 'The earlier search was extended and audited in Codex. The original model version is unspecified.')
    return f"""# {short(d)} {r['name'].split(']] ')[1]}

## Direction and hypothesis

{why}

{advance(d)}

## Search

{process(d)}

## Evidence

The X and Z check ranks are {x} and {z}. The incidence graph is connected and the row spaces have no single-qubit stabilizers. The submitted supports give the upper bounds. For each side I ran QEDist (arXiv:2611.21709, revision dd6a78c8) on the two binary matrices with no witnesses or symmetries supplied. Its exact lower and upper bounds agree at {d0} in both sectors.

An independent branch search excluded weights up to {d0-1}. For each possible root up to verified symmetry, grow the support by covering an odd check with one additional qubit. In any completion at least one such extension must exist. Split on the first available neighbour, exclude earlier alternatives in that branch and prune when the remaining budget cannot cover the odd checks. A minimum nontrivial operator may be taken connected since disconnected components would be undetectable separately. The two exclusions visited {c['X']['nodes']:,} X-sector and {c['Z']['nodes']:,} Z-sector nodes. I claim exact distance locally. The challenge determines its own certification tier.

## Dead ends

{miss}

## Tools

{tools} The search used Python, compiled C filters and the Rust distance solver. The final generator data suffice for deterministic reproduction.

## Reproduction

{tile_text(d) if tile else exchange_text(d) if is_exchange(d) else mask_text(d) if is_mask(d) else cyc_text(d)}
"""
def body(d,r):
    track='bilayer CSS at weight eight' if is_tile(d) else 'unrestricted CSS at weight five'
    return f"""## Code submission

This adds {short(d)} in {track}. I claim exact X and Z distances of {d['d']} from two local exclusion methods. The challenge assigns its own confidence level.

## What frontier does this advance?

{advance(d)}

## Checks

- [x] One code JSON with sorted sparse supports and both distance witnesses
- [x] Canonical formatting and local challenge verifier
- [x] Construction and references under provenance
- [x] Search evidence and reproduction in `notes/{slug(d)}.md`

I found no matching parameter point at this weight and layout in the pinned comparison set. I make no literature-wide novelty claim. This submission covers the static code tier.
"""
def gate(t):
    file,root,trial=t
    sys.path.insert(0,str(Path(root)/'verify'))
    import qldpc_verify as qv
    a=read(file);seed=159341+a['n']*100+a['k']
    r=qv.verify(a,refute=trial,seed=seed)
    assert r['ok'],(file,[v for v in r['checks'] if not v['ok']])
    assert r['earned_distance']['d']['value']==a['distance']['d']
    print('checked',Path(file).stem,flush=True)
    return dict(hash=digest(file),seed=seed,**r)
def unit(slug,d,r,work,base,generate):
    import check_codes_format as fmt,check_prose as cp
    import check_submission_scope as scope,check_authorship as au
    j='codes/'+slug+'.json';m='notes/'+slug+'.md';br='bodies/'+slug+'.md'
    assert j not in {v['path'] for v in public()}
    assert scope.classify([j,m])==(0,[]) and not scope.outside_surface([j,m])
    assert {scope.submission_slug(v) for v in [j,m] if scope.is_code_submission(v)}=={slug}
    assert au.handles(r)==[AUTHOR[1:]]
    data=fmt.canonical(r)
    assert not fmt.check_text(data) and not fmt.slug_problem(j,r)
    note0=note(d,r);body0=body(d,r)
    assert len(note0.encode())<=10240
    items={j:data,m:note0,br:body0}
    z=io.BytesIO()
    with ZipFile(z,'w') as a:
        for f,v in items.items():
            p=base/f
            if generate:p.parent.mkdir(exist_ok=True,parents=True);p.write_text(v)
            assert p.read_text()==v
            if f!=br:add(a,f,v)
    errors=[]
    cp.check_text(note0,m,str(base),errors,is_note_slug=tuple(slug.split("-")))
    cp.check_text(body0,br,str(base),errors)
    assert not errors,errors
    p=base/'packages'/(slug+'.zip')
    if generate:p.parent.mkdir(exist_ok=True);p.write_bytes(z.getvalue())
    with ZipFile(p) as a:
        assert a.namelist()==[j,m] and all(a.read(f)==items[f].encode() for f in (j,m))
    return (str(base/j),work)
def bundle(generate=False,trial=False,base=BUNDLE):
    """Replay every seeded gate on read-only checks. Refresh reports only
    on explicit request. Draft generation can skip the refutation search.
    """
    replay=not generate or trial
    with tempfile.TemporaryDirectory() as work:
        assert digest(STORE)=='82426cc426e9d189ecb6f8bd63e9165efe5171c9bf1d24f3d9b27b07551eb08f'
        use(work)
        val=jsonschema.Draft202012Validator(read(Path(work)/'schema/code.schema.json'))
        jobs=[];rows=[]
        for d in objects():
            r=make(d);val.validate(r);t=slug(d)
            jobs.append((*unit(t,d,r,work,base,generate),replay))
            rows.append(dict(slug=t,source=d['name'],track='planar' if is_tile(d) else 'weight5',Q=d['Q'],sha256=digest(jobs[-1][0])))
        assert len(set(v['slug'] for v in rows))==len(rows)==len(list((base/'codes').glob('*.json')))
        for directory,suffix in [('notes','.md'),('bodies','.md'),('packages','.zip')]:
            assert {q.name for q in (base/directory).iterdir()}=={v['slug']+suffix for v in rows}
        if generate:put(base/'manifest.json',rows)
        assert rows==read(base/'manifest.json')
        if trial:RECEIPTS.mkdir(exist_ok=True)
        with ProcessPoolExecutor(3) as pool:
            for t,q in zip(rows,pool.map(gate,jobs)):
                p=RECEIPTS/(t['slug']+'.json')
                if trial:put(p,q)
                if replay:
                    a=read(p)
                    assert a['ok'] and a['hash']==t['sha256']
                    assert a==q,(p,{k for k in set(a)|set(q) if a.get(k)!=q.get(k)})
                    gate_check,=[v for v in a['checks'] if v['check']=='distance_not_refuted']
                    assert gate_check['ok'] and ('seed %d'%a['seed']) in gate_check['detail']
        print('challenge',len(rows),'entries',flush=True)
if __name__=='__main__':bundle('save' in sys.argv,'refute' in sys.argv,OUT/'preview' if 'preview' in sys.argv else BUNDLE)
