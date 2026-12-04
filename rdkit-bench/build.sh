#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export MAMBA_ROOT_PREFIX=$(realpath mmroot) PATH=$HOME/.cargo/bin:$PATH
mm/bin/micromamba run -n bench python prep_data.py
wc -l data/smiles.txt
cd rust
time ../mm/bin/micromamba run -n bench cargo build --release
