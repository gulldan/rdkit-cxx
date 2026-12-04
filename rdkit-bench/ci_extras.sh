#!/usr/bin/env bash
# The CI steps final_check.sh leaves out: the examples, the inventory checks and the version check.
set -uo pipefail
cd "$(dirname "$0")"
bench=$PWD
export MAMBA_ROOT_PREFIX=$(realpath mmroot) PATH=$HOME/.cargo/bin:$PATH
conda() { "$bench/mm/bin/micromamba" run -n "${BENCH_ENV:-bench}" "$@"; }
cd ..
for e in examples/*.rs; do
  conda cargo run -q --example "$(basename "$e" .rs)" > /dev/null || echo "FAIL $e"
done
echo "examples: $(ls examples/*.rs | wc -l) run"
conda cmake -P tests/cmake/version_check.cmake && echo "version check: ok"
[ -x "$bench/venv/bin/pytest" ] || { python3 -m venv "$bench/venv" && "$bench/venv/bin/pip" install -q pytest; }
"$bench/venv/bin/python" -m pytest -q inventory | tail -2
before=$(sha256sum tests/manifest_paths.rs)
"$bench/venv/bin/python" inventory/check.py --strict --write-paths tests/manifest_paths.rs | tail -3
[ "$before" = "$(sha256sum tests/manifest_paths.rs)" ] && echo "manifest paths: up to date" || echo "FAIL manifest paths changed"
