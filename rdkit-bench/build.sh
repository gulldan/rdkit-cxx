#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export MAMBA_ROOT_PREFIX=$(realpath mmroot) PATH=$HOME/.cargo/bin:$PATH
mm/bin/micromamba run -n "${BENCH_ENV:-bench}" python prep_data.py
wc -l data/smiles.txt
cd rust
time ../mm/bin/micromamba run -n "${BENCH_ENV:-bench}" cargo build --release
