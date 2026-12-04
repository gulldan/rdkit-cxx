#!/usr/bin/env bash
# What the crate's CI runs on this checkout, then the full benchmark with it.
set -euo pipefail
cd "$(dirname "$0")"
bench=$PWD
export MAMBA_ROOT_PREFIX=$(realpath mmroot) PATH=$HOME/.cargo/bin:$PATH
conda() { "$bench/mm/bin/micromamba" run -n "${BENCH_ENV:-bench}" "$@"; }
(
  cd ..
  cargo fmt --check
  conda cargo clippy --workspace --all-targets --locked -- -D warnings 2>&1 | tail -3
  conda cargo test --workspace --locked > "$bench/crate-tests.log" 2>&1 || echo "cargo test exit status $?"
  grep -ac "^test result: ok" "$bench/crate-tests.log"
  grep -aE "^test result: FAILED|FAILED|panicked|didn't exit successfully|^error" "$bench/crate-tests.log" | head -20 || true
  env -u CONDA_PREFIX -u RDKIT_PREFIX DOCS_RS=1 cargo doc --no-deps -p rdkit-cxx 2>&1 | tail -2
)
(cd rust && conda cargo build --release 2>&1 | tail -1)
./run.sh
