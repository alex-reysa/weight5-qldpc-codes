# Local challenge submissions

Each ZIP in [packages](packages/) is a separate proposed change to [unitaryfoundation/qldpc-challenge](https://github.com/unitaryfoundation/qldpc-challenge). The [manifest](manifest.json) links each parameter slug to a source record, comparison track, score and SHA-256 of its canonical JSON. Everything here is a local draft.

For a single proposal, the archive contains exactly `codes/<slug>.json` and `notes/<slug>.md`. Its matching [body](bodies/) is PR text, kept outside the ZIP. For example, see the [300-site proposal](packages/300-8-15.zip), [evidence note](notes/300-8-15.md) and [body](bodies/300-8-15.md). Treat the [278-site](packages/278-18-13.zip) and [482-site](packages/482-18-19.zip) bilayer proposals as a separate companion track. Each proposal concerns the static code tier.

The comparison set and the [offline validator](../../benchmarks/challenge-validator.zip) are pinned to [commit 1bb55bfb](https://github.com/unitaryfoundation/qldpc-challenge/tree/1bb55bfb58f953770019f626afde8ff22e33054a). The archive includes the upstream license, source identities and exact verifier scripts. The local check confirms agreement of the two archived schemas, validates canonical formatting, scope, handles, notes, both witnesses and the seeded refutation reports in [challenge_reports](../v2/challenge_reports/). Local QEDist and independent branch-and-bound certificates are separate from the confidence that the challenge service may assign.

From the checkout root, run the following to replay the seeded gate on every draft. It compares the complete report with the saved JSON, including the seed, witnesses, distance tier and fingerprints.

```sh
.venv/bin/python src/v2/package.py
```

The standalone [note checker](../../src/v2/read_notes.py) rebuilds both matrices and the planar coordinates from the reproduction section inside each package. It uses only the Python standard library. Run `python3 src/v2/read_notes.py` to check all ZIPs or pass a single ZIP path as the final argument. The full `.venv/bin/python verify_results.py` command independently recertifies the constructions. The builder command `.venv/bin/python src/v2/package.py save refute` also rewrites the generated files and saved reports. The authorship fields identify @alex-reysa and disclose model assistance. Review those fields and the live contribution rules before any future submission.
