# Third-Party Notices

This repository depends on or references the following third-party open-source projects, each under its own license:

1. **QEDist** (`tools/QEDist` Git submodule, pinned to commit `dd6a78c85ea3f3bf9f79601f990e2f3371fbbdc0`):
   - Source: https://github.com/yeon-lee/QEDist
   - License & notices: see `tools/QEDist/LICENSE` and `tools/QEDist/NOTICE.md` after initializing submodules (`git submodule update --init --recursive`).

2. **Unitary Foundation qLDPC Challenge Code Archive & Validator** (`benchmarks/challenge-codes.zip` and `benchmarks/challenge-validator.zip`, unmodified snapshot at commit `1bb55bfb58f953770019f626afde8ff22e33054a`):
   - Source: https://github.com/unitaryfoundation/qldpc-challenge
   - License: Apache-2.0 — see `results/runs/census/LICENSE`.

3. **Python & C/Rust Libraries:**
   - NumPy, SciPy, Stim, `ldpc`, SymPy, Matplotlib, PySAT (`cadical195`, `glucose42`) as pinned in `requirements.txt`.
