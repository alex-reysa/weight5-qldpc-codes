"""Check archived sparse matrices and proposal ZIPs using the standard library.

With --solver, also recertify both distances with a chosen QEDist executable.
Without it the distances are checked as upper witnesses only. The full replay
in verify_results.py additionally constructs matrices and proves lower bounds
by an independent C exclusion.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import tempfile
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / 'results'
V2 = RESULTS / 'v2'
PR = RESULTS / 'qldpc_challenge_pr'


def vector(indices, n):
    assert indices and len(set(indices)) == len(indices)
    assert 0 <= min(indices) and max(indices) < n
    return sum(1 << j for j in indices)


def reduce_word(word, pivots):
    while word and word.bit_length() in pivots:
        word ^= pivots[word.bit_length()]
    return word


def basis(rows):
    pivots = {}
    for word in rows:
        r = reduce_word(word, pivots)
        if r:
            pivots[r.bit_length()] = r
    # Clear each pivot in the larger words as well. If the stabilizer splits
    # into disjoint pieces, these reduced supports cannot bridge the pieces.
    for i in sorted(pivots):
        mask = 1 << (i - 1)
        for j in pivots:
            if j > i and pivots[j] & mask:
                pivots[j] ^= pivots[i]
    return pivots


def joined(rows, n):
    seen = 1
    while True:
        start = seen
        for r in rows:
            if seen & r:
                seen |= r
        if seen == start:
            return seen.bit_count() == n


def verify_report(report, matrix, expected, check_witness):
    for key, value in expected.items():
        assert report[key] == value, (key, value, report[key])
    assert len(bytes.fromhex(report['matrix_sha256'])) == 32
    assert report['n'] == matrix['n']
    check_witness(report['witness'])


def certify(solver, matrix, side):
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / 'matrix.json'
        path.write_text(json.dumps(matrix))
        cmd = [solver, 'certify', path.name, '--protocol', 'w30-auto',
               '--sector', side.lower(), '--threads', '1', '--exact', '--json']
        return json.loads(subprocess.check_output(cmd, cwd=folder, timeout=3630))


def v1_order(checks, n):
    """Follow vertical edges in the three V1 presentations to recover
    the column and check permutations used in the public notes.
    """
    m = n // 2
    assert n % 4 == 0 and len(checks['X']) == len(checks['Z']) == m

    def swap(j):
        return (j + m // 2) % m

    successor = {}
    for row, support in enumerate(checks['X']):
        pair = {swap(j - m) for j in support if j >= m}
        assert len(pair) == 2 and row in pair
        pair.remove(row)
        successor[pair.pop()] = row
    assert set(successor) == set(range(m))
    px = []
    seen = set()
    for start in range(m):
        if start in seen:
            continue
        i = start
        while i not in seen:
            px.append(i)
            seen.add(i)
            i = successor[i]
        assert i == start
    pz = [swap(i) for i in px]
    order = px + [m + j for j in pz]
    reverse = {v: j for j, v in enumerate(order)}
    assert len(reverse) == n
    transformed = {s: [sorted(reverse[j] for j in checks[s][i]) for i in perm]
                   for s, perm in [('X', px), ('Z', pz)]}
    return order, transformed


def examine(args):
    f, proposal, solver = args
    original = json.loads(f.read_bytes())
    n, k, d = (original[field] for field in ('n', 'k', 'd'))
    assert original['name'] == f.stem
    checks = {s: original['h' + s.lower()] for s in 'XZ'}
    xy = original['coordinates']
    if proposal is not None:
        slug = proposal['slug']
        assert slug == f'{n}-{k}-{d}' and proposal['source'] == f.stem
        with ZipFile(PR / 'packages' / (slug + '.zip')) as archive:
            names = ['codes/' + slug + '.json', 'notes/' + slug + '.md']
            assert archive.namelist() == names
            for name in names:
                assert archive.read(name) == (PR / name).read_bytes()
            raw = archive.read(names[0])
        assert sha256(raw).hexdigest() == proposal['sha256']
        published = json.loads(raw)
        assert (published['n'], published['k'], published['distance']['d']) == (n, k, d)
        if f.stem in ('clp_320_8_16_small', 'clp_360_6_20', 'clp_360_8_18'):
            order, converted = v1_order(checks, n)
        else:
            order, converted = list(range(n)), checks
        assert published['checks'] == converted, f.stem
        if xy is not None:
            assert published['locality']['coordinates'] == [v[1:] for v in xy]
        assert (proposal['track'] == 'planar') == (xy is not None)
    rows = checks['X'] + checks['Z']
    degree = Counter(i for r in rows for i in r)
    assert len(degree) == n and min(map(len, rows)) >= 2
    if f.parent.name == 'codes' or (proposal is not None and xy is None):
        assert set(degree.values()) == set(map(len, rows)) == {5}
    if xy is not None:
        assert len(xy) == len(set(map(tuple, xy))) == n
        assert max(degree.values()) <= 8 and max(map(len, rows)) <= 8
        assert {p[0] for p in xy} == {0, 1}
        assert max(Counter(tuple(p[1:]) for p in xy).values()) <= 2
        for row in rows:
            for axis in (1, 2):
                sites = [xy[i][axis] for i in row]
                assert max(sites) - min(sites) < 4
    x, z = ([vector(row, n) for row in checks[s]] for s in 'XZ')
    bx, bz = basis(x), basis(z)
    assert n - len(bx) - len(bz) == k > 0
    assert [len(bx), len(bz)] == original['rank']
    assert joined(x + z, n)
    assert joined([*bx.values(), *bz.values()], n)
    assert all((u & v).bit_count() % 2 == 0 for u in x for v in z)
    matrix = dict(schema='cssdist.code.v1', name='input', n=n, hx=checks['X'], hz=checks['Z'])
    for side, same, opposite in (('X', bx, z), ('Z', bz, x)):
        assert all(reduce_word(1 << i, same) for i in range(n))

        def check(indices):
            w = vector(indices, n)
            assert w.bit_count() == original['distances'][side] == d
            assert all((w & r).bit_count() % 2 == 0 for r in opposite)
            assert reduce_word(w, same)

        if proposal is not None:
            assert published['distance'][side]['value'] == d
            sites = published['distance'][side]['witness']
            assert all(0 <= i < n for i in sites)
            check([order[i] for i in sites])
        for saved in original['witnesses'][side]:
            check(saved)
        expected = dict(n=n, k=k, code='input', code_path='matrix.json', protocol='w30-auto',
                        coverage_scope='full', distance_scope=side.lower(), witness_sector=side,
                        status='witness', last_excluded_cutoff=d - 1,
                        exact_distance=d, distance_lower_bound=d, distance_upper_bound=d,
                        witness_weight=d, witness_verified=True, witness_source='search')
        record = original['certification'][side]['rust']
        verify_report(record, matrix, expected, check)
        if solver:
            result = certify(solver, matrix, side)
            verify_report(result, matrix, expected, check)
            assert result['matrix_sha256'] == record['matrix_sha256']
    return f.stem, (n, k, d), xy is not None, proposal is not None


def front(points):
    def dominated(q):
        return any(p != q and p[0] <= q[0] and p[1] >= q[1] and p[2] >= q[2] for p in points)
    return {q for q in points if 100 <= q[0] <= 420 and q[2] >= 12 and not dominated(q)}


def main(solver):
    if solver:
        solver = solver.resolve(strict=True)
        print('QEDist SHA-256', sha256(solver.read_bytes()).hexdigest(), flush=True)
    references = json.loads((PR / 'manifest.json').read_bytes())
    ids = {p['source']: p for p in references}
    assert len(ids) == len(references) == 47
    jobs = []
    for directory, mask in [('controls', '*.json'), ('codes', '*.json'), ('companion', 'tile_*.json')]:
        for path in sorted((V2 / directory).glob(mask)):
            jobs.append((path, ids.pop(path.stem, None), solver))
    assert not ids and len(jobs) == 88
    proposed, planar = set(), set()
    with ThreadPoolExecutor(2) as pool:
        for name, q, local, submitted in pool.map(examine, jobs):
            if solver:
                print(name, q, 'full X and Z', flush=True)
            if submitted:
                (planar if local else proposed).add(q)
    with (RESULTS / 'public_census.csv').open() as f:
        table = list(csv.DictReader(f))
    assert len(table) == 4996
    public = {(int(r['n']), int(r['k']), int(r['d'])) for r in table if int(r['max_check']) <= 5}
    old, new = front(public), front(public | proposed)
    assert len(old) == 21 and len(new) == 50 and new - public == proposed
    assert len(proposed) == 45 and sum(n <= 300 for n, k, d in proposed) == 22
    assert planar == {(278, 18, 13), (482, 18, 19)}
    print('Retained public triples', sorted(old & new))
    for limit, expected in [(300, Fraction(128, 21)), (420, Fraction(22, 3))]:
        best = max((Fraction(k*d*d, n), (n, k, d)) for n, k, d in new if n <= limit)
        assert best[0] == expected
        print('Budget', limit, 'best', best[1], 'Q', best[0])
    print('PASS 88 sparse matrices, 47 ZIPs, X and Z witnesses and the finite frontier')
    if solver:
        print('PASS 176 unhinted full sector recertifications')
    else:
        print('No solver requested. Run verify_results.py for the independent lower bounds.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Verification requires Python assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--solver', type=Path, help='path to a locally built qedist-cli')
    main(parser.parse_args().solver)
