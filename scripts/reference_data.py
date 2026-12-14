"""Check and optionally restore the exact public inputs used by the V1 census."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import sys
import tarfile
import tempfile
import zipfile


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from census import COMMIT, summarize

RESULTS = ROOT / "results"
DEST = RESULTS / "runs" / "census"
ARCHIVE = ROOT / "benchmarks" / "challenge-codes.zip"
CODE = re.compile(r"codes/[A-Za-z0-9_.-]+\.json")
SCHEMA = re.compile(r"schema/[A-Za-z0-9_.-]+\.(json|md)")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def expected_blobs():
    tree = json.loads((RESULTS / "runs" / "challenge-tree.json").read_bytes())
    require(tree["sha"] == COMMIT and not tree["truncated"], "Wrong or incomplete Git tree")
    expected = {}
    for item in tree["tree"]:
        path = item["path"]
        if CODE.fullmatch(path) or SCHEMA.fullmatch(path) or path in {"LICENSE", "CITATION.cff"}:
            require(item["type"] == "blob" and path not in expected, path)
            expected[path] = item["sha"]
    require(sum(bool(CODE.fullmatch(p)) for p in expected) == 4996, "Missing codes")
    require("schema/code.schema.json" in expected and "LICENSE" in expected, "Missing metadata")
    return expected


def check_blob(name, body, expected):
    header = b"blob " + str(len(body)).encode() + b"\0"
    require(hashlib.sha1(header + body).hexdigest() == expected[name], f"Blob mismatch for {name}")


def pack(tarball, expected):
    """Rebuild from the codeload tarball without extracting arbitrary archive paths."""
    with tempfile.TemporaryDirectory(dir=ARCHIVE.parent) as tmp:
        output = Path(tmp) / ARCHIVE.name
        with tarfile.open(tarball, "r|gz") as source, zipfile.ZipFile(output, "w") as dest:
            for member in source:
                name = member.name.partition("/")[2]
                if name not in expected or not member.isfile():
                    continue
                body = source.extractfile(member).read()
                check_blob(name, body, expected)
                dest.writestr(zipfile.ZipInfo(name), body, compress_type=zipfile.ZIP_DEFLATED)
        check(output, expected)
        output.replace(ARCHIVE)


def check(archive, expected):
    with (RESULTS / "public_census.csv").open(newline="") as source:
        rows = list(csv.DictReader(source))
    by_path = {row["path"]: row for row in rows}
    require(len(rows) == len(by_path) == 4996, "Missing or repeated rows in census")
    with zipfile.ZipFile(archive) as data:
        require(len(data.namelist()) == len(expected) and set(data.namelist()) == set(expected),
                "Unexpected, missing or repeated archive entries")
        for name in expected:
            body = data.read(name)
            check_blob(name, body, expected)
            if CODE.fullmatch(name):
                summary = summarize(json.loads(body), name, expected[name])
                record = {k: "" if v is None else str(v) for k, v in summary.items()}
                require(by_path.pop(name) == record, f"Census disagrees with {name}")
    require(not by_path, "Unexpected rows in census")
    print(f"Verified {len(rows):,} code records, schema and metadata at {COMMIT}")


def restore(expected):
    with zipfile.ZipFile(ARCHIVE) as data:
        for name in expected:
            path = DEST / name
            require(path.resolve().is_relative_to(DEST.resolve()), f"Path outside census: {name}")
            body = data.read(name)
            check_blob(name, body, expected)
            if path.exists():
                require(path.read_bytes() == body, f"Refusing to replace changed file {path}")
                continue
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as output:
                output.write(body)
    print(f"Reference inputs available under {DEST.relative_to(ROOT)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group()
    actions.add_argument("--pack-from", type=Path, help="Rebuild ZIP from the pinned upstream tar.gz")
    actions.add_argument("--restore", action="store_true", help="Unpack a checked local copy")
    options = parser.parse_args()
    blobs = expected_blobs()
    if options.pack_from:
        pack(options.pack_from, blobs)
    else:
        check(ARCHIVE, blobs)
        if options.restore:
            restore(blobs)
