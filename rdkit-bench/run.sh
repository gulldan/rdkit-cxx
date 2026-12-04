#!/usr/bin/env bash
# Usage: ./run.sh [task...]; `ports` is every task of tasks_ports.txt. Runs the Rust side, then the Python side, then compares.
set -euo pipefail
cd "$(dirname "$0")"
export MAMBA_ROOT_PREFIX=$(realpath mmroot)
tasks=("$@")
[ $# -gt 0 ] || { rm -rf out; tasks=(parse morgan substruct murcko qed descriptors brics butina embed confs_t1 confs_t8 threads); }
[ "${1:-}" != ports ] || tasks=($(cut -d" " -f1 tasks_ports.txt))
mkdir -p out
{
  lscpu | grep -E "Model name|^CPU\(s\)"
  uptime
  rustc --version 2>/dev/null || ~/.cargo/bin/rustc --version
  mm/bin/micromamba run -n "${BENCH_ENV:-bench}" python -c "import sys, rdkit, numpy; print('python', sys.version.split()[0], 'rdkit', rdkit.__version__, 'numpy', numpy.__version__)"
  mm/bin/micromamba list -n "${BENCH_ENV:-bench}" | grep -E "^ *(librdkit|rdkit|libboost) "
} > out/machine.txt
# One process per task: in a shared process the Rust QED ran twice slower after the earlier tasks.
for task in "${tasks[@]}"; do rust/target/release/rdkit-bench "$task"; done
for task in "${tasks[@]}"; do mm/bin/micromamba run -n "${BENCH_ENV:-bench}" python bench_py.py "$task"; done
mm/bin/micromamba run -n "${BENCH_ENV:-bench}" python compare.py
