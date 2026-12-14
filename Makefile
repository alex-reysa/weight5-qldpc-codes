PY := .venv/bin/python
CFLAGS := -O3 -march=native -pthread
QEDIST := tools/QEDist

.PHONY: setup deps build solver smoke check-references census verify v2-check
.DEFAULT_GOAL := smoke

setup: deps
	$(MAKE) build

deps:
	@test -f $(QEDIST)/rust/Cargo.toml || git submodule update --init --recursive
	@test -x $(PY) || uv venv --python 3.12.8 .venv
	uv pip install --python $(PY) -r requirements.txt
	uv pip check --python $(PY)

build: solver src/libfast_qec.so src/libexclude.so src/voltage src/project

solver:
	cargo build --release --locked --manifest-path $(QEDIST)/rust/Cargo.toml --bin qedist-cli

src/lib%.so: src/%.c
	clang $(CFLAGS) -shared -fPIC $< -o $@

src/voltage src/project: %: %.c
	clang $(CFLAGS) $< -o $@

smoke: build
	$(PY) src/test_fast.py
	$(QEDIST)/rust/target/release/qedist-cli --version
	.venv/bin/qedist --help > /dev/null

check-references:
	$(PY) scripts/reference_data.py

census:
	$(PY) scripts/reference_data.py --restore

v2-check: build census
	$(PY) scripts/v2_check.py --exact

verify: build check-references
	$(PY) verify_results.py
