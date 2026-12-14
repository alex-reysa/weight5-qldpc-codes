# Weight-five quantum LDPC codes from cyclic products and masked lifts

Code, exact dual-solver distance certificates, Stim circuits, decoding data, and LaTeX manuscript for:

> **Weight-five quantum LDPC codes from cyclic products and masked lifts**  
> Alejandro Rey Sanchez (2026)  
> [Paper PDF (`main.pdf`, 41 pp.)](paper/main.pdf) · [Full Decoding Curves (`curves.pdf`, 29 pp.)](paper/curves.pdf) · [Release `v1.0.0` (Full Stim/DEM Archive & arXiv Bundle)](https://github.com/alex-reysa/weight5-qldpc-codes/releases/tag/v1.0.0)

---

## Headline Results

We determine the exact finite maximum of $Q = k d^2 / n$ for connected cyclic lifted products with check weight at most five and one scalar factor $1 + x$ (covering rectangular arrays, irregular degrees, sums of shifts, and independent cycle reflections on simple cubic supports), and break the $n \le 300$ cyclic-product ceiling with a period-three masked circulant construction:

| Code | Construction | $Q = kd^2/n$ | Bare physical qubits | Ticks ($r=d$) | Exact bare $d_{\mathrm{circ}}$ | Notes |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| **`[[252, 6, 16]]`** | Period-3 masked Fano lift | **`6.0952`** (`128/21`) | **504** | **116** | **16** | **Beats proved $Q \le 6$ cyclic-product ceiling at $n \le 300$** (+9.71% over `[[288,4,20]]`) |
| **`[[300, 8, 15]]`** | Cyclic lifted product | **`6.0000`** | **600** | **108** | **15** | Attains exact cyclic-product maximum $Q = 6$ for $n \le 300$ |
| **`[[320, 8, 16]]`** | Cyclic lifted product | **`6.4000`** | **640** | **115** | **16** | Full $d_{\mathrm{circ}}=16$ unflagged ($2n$ qubits) |
| **`[[340, 8, 17]]`** | Cyclic lifted product | **`6.8000`** | **680** | **156** | **17** | Part of complete $k=8$ unflagged family ($d=12\text{–}19$) |
| **`[[360, 8, 18]]`** | Cyclic lifted product | **`7.2000`** | **720** | **129** | **18** | 7.19× fewer qubits than 8 rotated patches (5,176) |
| **`[[360, 6, 20]]`** | Cyclic lifted product | **`6.6667`** | **720** | **143** | **20** | Full $d_{\mathrm{circ}}=20$ unflagged ($2n$ qubits) |
| **`[[378, 6, 21]]`** | Cyclic lifted product | **`7.0000`** | **756** | **151** | **21** | Parity-dependent bare order eliminates all flags |
| **`[[396, 6, 22]]`** | Cyclic lifted product | **`7.3333`** (`22/3`) | **792** | **158** | **22** | **Attains exact cyclic-product maximum $Q = 22/3$ for $n \le 420$** (+32% over `[[288,4,20]]`) |
| **`[[400, 8, 19]]`** | Cyclic lifted product | **`7.2200`** | **800** | **136** | **19** | Full $d_{\mathrm{circ}}=19$ unflagged ($2n$ qubits) |
| **`[[420, 2, 26]]`** | Cyclic lifted product | **`3.2190`** | — | — | — | Completes $k=2$ frontier across every $d = 12\text{–}26$ |

* **Frontier impact:** Across 45 newly dual-certified weight-5 codes (`d_X = d_Z` certified independently by zero-hint [QEDist](https://github.com/yeon-lee/QEDist) and an independent C branch-and-bound enumerator `src/exclude.c`), we displace **16 of 21** prior frontier triples in the pinned 4,996-code [Unitary Foundation qLDPC Challenge](https://github.com/unitaryfoundation/qldpc-challenge/tree/1bb55bfb58f953770019f626afde8ff22e33054a/codes) archive ($w \le 5, 100 \le n \le 420, d \ge 12$).
* **Zero-flag & selective-flag circuits:** Unflagged extraction on $2n$ physical qubits preserves exact circuit distance across all $k=8$ distances ($d=12\text{–}19$) and $k=6$ distances ($d=16, 20, 21, 22$) assuming direct gates. For translation-invariant periodic schedules on `[[396,6,22]]` and `[[378,6,21]]`, we exhaustively prove across all $6{,}150{,}937{,}500$ two-flag choices per sector that at least 3 of 9 check groups require flags; a parity-dependent bare order eliminates all flags in one extra tick and cuts $p=0.003$ SI1000 per-round risk on `[[396,6,22]]` from $4.58 \times 10^{-2}$ to $5.92 \times 10^{-4}$.
* **Full-duration decoding:** **276,692,992** full-$d$-round memory trials across **3,556** settings (standard and SI1000-inspired channels, BP-OSD-0 primary grid plus paired OSD-CS-2/3/4 sensitivity study).
* **Companion planar tile reductions:** Shortening dead weight-1 boundary qubits on open-boundary weight-8 $4 \times 4$ tiles yields dual-certified `[[482, 18, 19]]` ($Q = 13.48$) and `[[330, 18, 14]]` ($Q = 10.69$); see [results/v2/companion/README.md](results/v2/companion/README.md).

---

## Quick Verification (No External Downloads Required)

Clone with submodules (for pinned upstream QEDist at `dd6a78c8`):

```bash
git clone --recurse-submodules https://github.com/alex-reysa/weight5-qldpc-codes.git
cd weight5-qldpc-codes
```

### 1. Standalone Standard-Library Checks (Seconds)
Verify all 88 sparse matrices, all 47 challenge ZIPs, X/Z logical witnesses, the finite public frontier, and exact reconstruction from the typeset LaTeX tables in `paper/` and standalone PR notes in `results/qldpc_challenge_pr/`:

```bash
python3 -I -S src/v2/check_sparse.py
python3 src/v2/read_tables.py
python3 src/v2/read_notes.py
```

Export any code directly from the typeset paper tables as a zero-hint JSON input for QEDist:

```bash
python3 src/v2/read_tables.py 396 6 22 > qc_396_6_22.json
```

### 2. Build Solvers & Run Exact Zero-Hint Distance Verification
```bash
make setup
make smoke
# Example: zero-hint exact certification of [[396, 6, 22]]
python3 src/v2/read_tables.py 396 6 22 > /tmp/396.json
tools/QEDist/rust/target/release/qedist-cli certify /tmp/396.json --protocol w30-auto --threads 4 --exact --json
```

### 3. Full Stim Circuits & Detector Error Models (`v1.0.0` Release Asset)
To keep this Git repository lightweight (~49 MB), the full 4,694-file Stim circuit and DEM archive (`weight5_qldpc_circuits_v1.0.0.tar.gz`, 147 MB) is attached to [Release `v1.0.0`](https://github.com/alex-reysa/weight5-qldpc-codes/releases/tag/v1.0.0). Unpack it from the repository root to run the independent timeline auditor (`src/v2/audit_timeline.py`):

```bash
tar -xzf weight5_qldpc_circuits_v1.0.0.tar.gz
.venv/bin/python src/v2/audit_timeline.py
```

---

## Repository Layout

| Path | Contents |
| :--- | :--- |
| [paper/](paper/) | Complete LaTeX sources (`main.tex`, sections, 9 vector figures, 21 generated tables), [main.pdf](paper/main.pdf) (41 pp.), [curves.pdf](paper/curves.pdf) (29 pp.), `manifest.json` |
| [src/](src/) & [src/v2/](src/v2/) | Algebraic constructions, C/Python exact solvers (`exclude.c`, `fast_qec.c`, `voltage.c`), Stim circuit compilers & auditors (`circuits.py`, `bare.py`, `audit_timeline.py`), table/note readers (`read_tables.py`, `read_notes.py`), statistical analysis |
| [results/v2/codes/](results/v2/codes/) | Sparse binary parity-check matrices and witnesses for all V2 weight-5 codes |
| [results/v2/](results/v2/) | `generators.json`, `frontier.csv`, `minimum_length.csv`, `search_summary.csv`, `verification.log`, `circuit/schedule_summary.csv`, `circuit/resource_counts.csv`, `companion/` planar tiles, and `mc/` decoding tables (`rates.csv`, `contrasts.csv`, `osd_contrasts.csv`, `accounting.json`, `seed_index.csv`) |
| [results/qldpc_challenge_pr/](results/qldpc_challenge_pr/) | 47 individual schema-validated packages (`codes/`, `notes/`, `bodies/`, `packages/`, `manifest.json`) formatted for `unitaryfoundation/qldpc-challenge` |
| `tools/QEDist` | Pinned Git submodule (`dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0`) of [yeon-lee/QEDist](https://github.com/yeon-lee/QEDist) |

---

## Provenance & License

* Original code, matrices, certificates, and manuscript: **MIT License** ([LICENSE](LICENSE)).
* Third-party notices for **QEDist** and the **Unitary Foundation qLDPC Challenge** archive: [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
* AI research and coding assistants (OpenAI Codex / GPT-6 and Antigravity) assisted with search, proofs, implementation, independent audit, data analysis, and manuscript preparation; all mathematical results, exact distance certificates, circuits, and statistical tables were independently verified.
