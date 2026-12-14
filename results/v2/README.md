# Replaying the weight-five results

Read the [paper](../../paper/main.pdf) for the constructions and proofs. The [frontier](frontier.csv) is a table of parameter triples contributed by this study, including the three V1 triples that survive the joint comparison. [catalog.json](catalog.json) also lists the earlier triples that remain on the combined frontier. Distance, rate and cost answer different questions. We minimize data length and maximize both dimension and distance. The separate score is \(Q=kd^2/n\).

## What to inspect

| Question | Evidence |
|---|---|
| How are the checks built? | [Compact generators](generators.json), [cycle maps](search/cycle_maps.json), [matrix construction](../../src/v2/codes.py) |
| How short is a block for given requirements? | [Minimum lengths](minimum_length.csv) for one through twelve logical qubits and distances 12 through 26, at most 420 data qubits |
| Why are the static distances exact? | [V2 matrices and certificates](codes/), [controls](controls/), [cloud partitions](cert/), [independent verification](../../src/v2/verify_static.py) |
| Which old records were compared? | [All 4,996 entries](../public_census.csv), [pinned source records](../../benchmarks/challenge-codes.zip), [comparison](catalog.json) |
| Where do the finite optimality statements apply? | [Scalar products](../../paper/ceiling.tex), [irregular arrays](../../paper/irregular.tex), [reflected incidences](../../paper/dihedral.tex), [period-four obstruction](../../paper/four.tex) |
| What search and sampling counts were run? | [Search counts](search_summary.csv), [seed index](mc/seed_index.csv), [sample accounting](mc/accounting.json) |
| Which circuits preserve distance? | [Sizes, depths and exact distances](circuit/schedule_summary.csv), [operation counts and idles](circuit/resource_counts.csv), [trial counts by schedule](mc/coverage.csv), [circuit archive (`v1.0.0` release)](https://github.com/alex-reysa/weight5-qldpc-codes/releases/tag/v1.0.0), [hook proofs](../../src/v2/hook_defects.py) |
| How can I inspect one setting? | [All single-block rates](mc/rates.csv), [seed to worker mapping](mc/seed_index.csv), [simultaneous differences](mc/contrasts.csv), [sample accounting](mc/accounting.json) |
| What is the measured failure rate? | [Full curves](../../paper/curves.pdf), [matched comparisons](mc/all_matched.csv), [shorter clocks](mc/residue_matched.csv), [distance-16 comparison](mc/marks_matched.csv), [paired decoder study](mc/osd_paired.csv) |
| Where are the planar results? | [Separate companion](companion/README.md) and [coordinate audit](companion/locality.csv) |
| What can go to the challenge? | [Single-code PRs](../qldpc_challenge_pr/README.md) and [validator reports](challenge_reports/) |

## From the printed tables to a solver input

From the checkout root, the following command writes JSON to standard output. It uses NumPy and the paper tables alone.

```sh
.venv/bin/python src/v2/read_tables.py 252 6 16
```

Replace the three numbers by any listed length, dimension and distance. They select the generator. The JSON sent to QEDist contains the width, checks, generic format and a neutral name. Running [the reader](../../src/v2/read_tables.py) with no arguments compares the generated arrays with every weight-five proposal and both additional product witnesses.

## Quick check with the Python standard library

Run `python3 -I -S src/v2/check_sparse.py` from the root. It reads the sparse matrices directly, checks rank and connectivity again after binary elimination, and compares the ZIP contents with the matrices. This includes recovering the coordinate permutations on the three earlier products, checking the 4 by 4 boxes for the companion and verifying X and Z logical witnesses. It also recomputes the finite public frontier from the census. By itself this quick check only proves upper bounds on distance.

To run full X and Z distance searches on all 88 V2 static cases with a separately built executable, pass its path explicitly. The following example uses a new Cargo target directory and leaves the original binary in place. The table of 88 includes comparisons and superseded candidates. The 45 weight-five proposals are the selected frontier contributions.

```sh
cargo build --release --locked --jobs 2 --manifest-path tools/QEDist/rust/Cargo.toml --bin qedist-cli --target-dir scratch/qedist
python3 -I -S src/v2/check_sparse.py --solver scratch/qedist/release/qedist-cli
```

The [separate build replay](rebuilt_static.log) records 176 sector checks. Each solver call receives a neutral filename, width, sparse matrices and sector. The script compares the matrix digest, full coverage and equality of both bounds, then checks the logical using Python integer bit operations. The independent C lower bounds, compact generators, circuits, trials and paper are checked in the full replay below.

## Offline check

From the root of this checkout, the complete check is

```sh
.venv/bin/python verify_results.py
```

Use the [setup instructions](../../README.md#quick-verification-no-external-downloads-required) if the environment is missing. The upstream Rust tool is the unmodified [QEDist submodule](../../tools/QEDist) at `dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0`. Python assertions must be enabled. The checker recompiles the two C libraries, builds the CLI if absent, and can build the optional graph enumeration tools if `pynauty==2.8.8.1` (GPLv3, available separately from PyPI) is placed in `benchmarks/`. This needs a local C compiler and Make. A first Rust build needs the locked Cargo dependencies. Once set up, replay does not launch cloud work, resample decoding trials or use the GitHub API. Unpack `weight5_qldpc_circuits_v1.0.0.tar.gz` from [Release `v1.0.0`](https://github.com/alex-reysa/weight5-qldpc-codes/releases/tag/v1.0.0) at the repo root before running `src/v2/audit_timeline.py`. [Verification log](verification.log) records the run on the study machine.

The [driver](../../verify_results.py) verifies V1 first, including the original planar parents, then runs the [V2 checks](../../src/v2/verify_v2.py). A historical parent may contain a dead site. Only the cleaned companion matrices are claims of the present study. Optional diagnostic commands, once set up, include

```sh
.venv/bin/python src/v2/catalog_v2.py
.venv/bin/python src/v2/verify_static.py qc_396_6_22 mask_252_6_16
.venv/bin/python src/v2/verify_v2.py theorems
.venv/bin/python src/v2/audit_timeline.py
.venv/bin/python src/v2/verify_v2.py sampling publication
.venv/bin/python src/v2/package.py
```

The first command recomputes Pareto membership. A named static check repeats both solvers only on those cases. The paper inputs, vector plots and one-code packages are rebuilt in memory and compared with the archived files. The package check replays the pinned challenge validator with one recorded seed per code and compares all 47 reports field by field. Its distance tier remains separate from the exact local proofs. The manuscript itself can be typeset from the `paper` directory with `tectonic --keep-logs main.tex`. A new typesetting run can change PDF metadata. The [paper manifest](../../paper/manifest.json) pins the exact reviewed files.

## Interpretation

- **Minimum lengths.** Each row uses lower bounds on both dimension and distance. The table compares the archive to its union with the released triples. An empty length means no eligible entry fits in 420 sites. `extended` means only the union has a solution, and `shorter` means a positive saving against a populated archive cell. `equal` gives no saving, and `absent` leaves both lengths blank. The last columns identify the nondominated minimizers. The verifier recovers both complete frontiers by checking where increasing either requirement strictly increases the minimum length.
- **Code identity.** A cycle entry contains a circumference and lists of row indices and powers per column. Repeated incidences are added over GF(2). Construct the two-term factor with the same convention for the shift. The [generator appendix](../../paper/generators.tex) also covers masked and matching generators. The raw V1 matrices have a different ordering. The [normalization check](../../src/v2/release.py) proves the permutations.
- **Distance.** QEDist receives just the anonymous check matrices and dimensions. Independent C exclusion tests use syndrome checks, logical parity tests and validated orbit representatives. The verifier checks every archived upper witness by syndrome and rank and reruns the lower-bound searches through one below each claimed sector distance. An upper witness used to reject a candidate establishes no matching lower bound.
- **Circuits.** One row of `schedule_summary.csv` identifies two bases and two noise models. The table records data and auxiliary qubits together. There are 137 distinct configurations, of which 115 retain the static distance at both durations. The decoding grid covers 127, including 108 at full distance. For the 400-site distance-19 product, the original order (`circuit/search/qc_400_8_19/lr_archive/` in the [v1.0.0 circuit archive](https://github.com/alex-reysa/weight5-qldpc-codes/releases/tag/v1.0.0)) attains only 17 without flags. The verifier checks these 24 exploratory circuit and DEM pairs separately. They do not count toward the released grid or trial totals. A row of zero trials in the coverage table denotes a circuit studied only for its proof and cost. One-round and full-duration proofs use actual Stim files and detector error models. Selected nonuniform clocks are under `circuit/selective/` in the [v1.0.0 circuit archive](https://github.com/alex-reysa/weight5-qldpc-codes/releases/tag/v1.0.0). In the 378-site case, `full21` is the sampled order and `minimum21` attains the 18-change bound. At 396 sites, `full22` preserves 22 and the faster `seven21` preserves 21. Direct two-qubit gates and rapid reuse are assumptions.
- **Physical locations.** The [independent circuit audit](../../src/v2/audit_timeline.py) reads the released Stim text and recovers the measured matrices from data contacts, ancilla lifetimes and CX directions. It checks the measured logical space, detector history, cancellations between opposite checks, flags, collisions and all noise locations. In the [operation counts](circuit/resource_counts.csv), data CXs join a data qubit to a check ancilla. Each flag use starts with a fresh reset and includes two CXs. Idle columns count qubit-ticks, including pre-reset idles in the total. The live ancilla and data counts exclude pre-reset or post-measurement time. Columns ending in `_with_mr` count subsets with a reset or measurement elsewhere in the tick, where SI1000 adds the extra channel. The final data measurement includes readout noise and incurs no further tick.
- **Noise.** A raw trial fails if any logical bit is wrong. In matched panels the block-level failure estimate is converted to the per-round risk for independent copies storing a common number of logicals. The conversion is \(1-(1-h/N)^{c/d}\) for \(h\) failures, \(N\) shots and \(c\) copies. Rates are probabilities, except where a table explicitly scales them. A downward limit at zero failures uses the exact upper confidence endpoint. The [finite-window slopes](mc/slopes.csv) exclude undefined logarithms. The [independent statistics check](../../src/v2/audit_rates.py) evaluates binomial tails, verifies the score equation and recovers the slope intervals by bisection. The [sensitivity tests](mc/osd_contrasts.csv) use the same samples across decoder orders.
- **Global uncertainty.** The [grid intervals](mc/grid_intervals.csv) use a single family of 3,556 production cells, with a two-sided tail budget of 0.05 / 3,556 per interval. The [grid contrasts](mc/grid_contrasts.csv) transform those endpoints for each copy count and subtract opposite endpoints. Negative differences favour the first schedule. The family includes the 11 product versus patch comparisons, seven prior weight-five blocks, one Gross comparison, three mask comparisons to other codes and 21 same-code clock comparisons at all 28 settings. Cross-code rows use equal logical capacity. Same-code rows use one copy. Both compare at equal circuit distance. A single control can enter several differences. The checker also compares the global bounds with those for the smaller families at p = 0.003. The [distance-14 timing check](mc/distance14_timing.csv) revisits four of those settings using the existing 129-tick measurements of both codes and the global bounds. It is a separate sensitivity check outside the 1,204 tabulated contrasts.
- **Reading trial files.** In the [index](mc/seed_index.csv), `source` is relative to the checkout. `line` is one-based and includes only JSONL records. The `point` field is zero-based within the original design. The `worker_id` field gives the actual cloud run, including replacement and combined shards. To check `row_sha256`, hash the entire selected line including its newline. `bits_sha256` hashes the decoded bytes. Multiple counts and digests on a paired row follow the listed OSD orders. Read the long seeds as integers or text to avoid rounding in spreadsheet programs.
- **Raw trials.** Each design stores `jobs.json` and `points` under [mc](mc/). Each JSONL outcome identifies its seed and carries little-endian packed failure bits in `failure_le`. A reducer may combine a subset of the assigned points. The [recovery checker](../../src/v2/resume_points.py) and [batch checker](../../src/v2/coarse_audit.py) establish which successful point supplied each observation. A batch run ID identifies a shard, which can contain several points. The primary tables exclude pilots and resampled attempts.
- **Scope.** The score ceilings concern the stated finite families. The comparison against the pinned archive even retains entries labelled with distance upper bounds. These data cannot establish worldwide priority or a hardware threshold. The weight-eight planar results are an independent locality comparison.
