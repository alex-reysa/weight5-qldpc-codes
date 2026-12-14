"""Audit the original CSS inputs and optionally rerun the weight-five distances without hints."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from artifacts import construct
from css_verify import gf2_rank, gf2_rref
from exact import orbit_reps, parallel
from refine import sparse

CLI = ROOT / "tools/QEDist/rust/target/release/qedist-cli"
BASELINE = ROOT / "benchmarks" / "v2_baseline.json"


def components(rows, n):
    """Data counts in connected components of the joint check/data Tanner graph."""
    parent = list(range(n))

    def find(q):
        while parent[q] != q:
            parent[q] = parent[parent[q]]
            q = parent[q]
        return q

    for row in rows:
        for q in row[1:]:
            parent[find(q)] = find(row[0])
    return sorted(Counter(map(find, range(n))).values(), reverse=True)


def singletons(matrix):
    # A unit vector in a row space must appear as a row of its reduced echelon basis.
    basis, _ = gf2_rref(matrix)
    return sorted(basis[basis.sum(axis=1) == 1].nonzero()[1].tolist())


def structure(doc):
    x, z, _ = construct(doc["spec"])
    n = doc["n"]
    assert x.shape[1] == z.shape[1] == n
    assert (sparse(x), sparse(z)) == (doc["hx"], doc["hz"])
    assert not np.any((x @ z.T) % 2)
    assert n - gf2_rank(x) - gf2_rank(z) == doc["k"]
    rows = doc["hx"] + doc["hz"]
    weights = set(map(len, rows))
    degrees = set(map(int, x.sum(0) + z.sum(0)))
    assert min(weights) > 0 and min(degrees) > 0
    assert max(weights) == doc["w"] and max(degrees) <= doc["w"]
    units_x, units_z, sizes = singletons(x), singletons(z), components(rows, n)
    if doc["name"].startswith("clp_"):
        assert weights == degrees == {5} and sizes == [n] and not units_x and not units_z
    return x, z, dict(components=sizes, weights=sorted(weights), degrees=sorted(degrees),
                      weight_one_X=units_x, weight_one_Z=units_z)


def check_witness(support, d, check, stab):
    n = check.shape[1]
    assert len(set(support)) == len(support) == d and 0 <= min(support) <= max(support) < n
    v = np.zeros(n, np.uint8)
    v[support] = 1
    assert not np.any((check @ v) % 2)
    assert gf2_rank(np.vstack([stab, v])) == gf2_rank(stab) + 1


def exact_sectors(doc, x, z):
    # Send the solver only the matrices, their width and generic format metadata.
    bare = dict(schema="cssdist.code.v1", name="input", n=doc["n"], hx=doc["hx"], hz=doc["hz"])
    roots = orbit_reps(doc["n"], doc["symmetry_generators"], x, z)
    out = {}
    with tempfile.TemporaryDirectory() as work:
        path = Path(work) / "input.json"
        path.write_text(json.dumps(bare))
        for sector, check, stab in [("X", z, x), ("Z", x, z)]:
            args = [str(CLI), "certify", path.name, "--protocol", "w30-auto", "--threads", "1",
                    "--sector", sector.lower(), "--exact", "--json"]
            result = json.loads(subprocess.check_output(args, cwd=work, text=True))
            assert result["coverage_scope"] == "full" and result["distance_scope"].upper() == sector
            assert (result["n"], result["k"]) == (doc["n"], doc["k"])
            assert result["witness_verified"] and result["witness_source"] == "search"
            assert result["witness_sector"].upper() == sector
            d = result["exact_distance"]
            assert d == result["distance_lower_bound"] == result["distance_upper_bound"]
            assert d == doc["distances"][sector]
            support = sorted(result["witness"])
            check_witness(support, d, check, stab)
            bad, nodes = parallel(check, stab, d - 1, roots, workers=8)
            assert not bad, (sector, bad)
            out[sector] = dict(distance=d, witness=support, witness_source=result["witness_source"],
                               coverage=result["coverage_scope"], qedist_version=result["solver_version"],
                               independent_roots=len(roots), independent_nodes=nodes, excluded_through=d - 1)
            print(f"{doc['name']} {sector} exact d={d}, excluded through {d - 1}", file=sys.stderr, flush=True)
    return out


def main():
    if not __debug__:
        raise RuntimeError("Re-run with Python assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exact", action="store_true", help="Recheck all four weight-five presentations")
    parser.add_argument("--json", action="store_true", help="Print the detailed report to stdout")
    args = parser.parse_args()
    expected = json.loads(BASELINE.read_bytes())
    assert len(expected) == 13 and sum(name.startswith("clp_") for name in expected) == 4
    report = {}
    for name, snapshot in expected.items():
        path = ROOT / "results" / (name + ".json")
        raw = path.read_bytes()
        doc = json.loads(raw)
        assert doc["name"] == name
        x, z, audit = structure(doc)
        audit["sha256"] = sha256(raw).hexdigest()
        assert audit == {key: val for key, val in snapshot.items() if key != "static"}, name
        if name.startswith("clp_"):
            for sector, check, stab in [("X", z, x), ("Z", x, z)]:
                record = snapshot["static"][sector]
                d = doc["distances"][sector]
                assert record["coverage"] == "full" and record["witness_source"] == "search"
                assert record["distance"] == d and record["excluded_through"] == d - 1
                check_witness(record["witness"], d, check, stab)
            if args.exact:
                audit["static"] = exact_sectors(doc, x, z)
        if audit["weight_one_X"] or audit["weight_one_Z"]:
            print(f"{name} weight-one sites X={audit['weight_one_X']} Z={audit['weight_one_Z']}"
                  f" components={audit['components']}", file=sys.stderr)
        report[name] = audit
    print("Verified 13 V1 matrix hashes, constructions, CSS ranks, degrees and component sizes.",
          file=sys.stderr)
    if args.json:
        print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
