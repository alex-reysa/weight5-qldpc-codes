# Source from the repository root in an isolated, disposable Cloud worker.
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PIP_DISABLE_PIP_VERSION_CHECK=1 PYTHONPATH="$PWD/src:/tmp" PYTHONUNBUFFERED=1
gcc -O3 -march=native -pthread -shared -fPIC src/exclude.c -o src/libexclude.so
gcc -O3 -march=native -pthread -shared -fPIC src/fast_qec.c -o src/libfast_qec.so -lm
if ! python3 -m venv /tmp/v; then
 python3 -m venv --without-pip /tmp/v
 python3 - <<'PY'
import json,urllib.request as u,hashlib,pathlib
meta=json.load(u.urlopen('https://pypi.org/pypi/pip/json'))
pkg=next(t for t in meta['urls'] if t['filename'].endswith('py3-none-any.whl'))
data=u.urlopen(pkg['url']).read()
assert hashlib.sha256(data).hexdigest()==pkg['digests']['sha256']
pathlib.Path('/tmp/pip.whl').write_bytes(data)
PY
 PYTHONPATH=/tmp/pip.whl /tmp/v/bin/python -m pip install -q pip
fi
/tmp/v/bin/python -m pip install -q --only-binary=:all: numpy==2.5.5 scipy==1.18.1 stim==1.16.0 ldpc==2.4.1
/tmp/v/bin/python -m pip freeze
