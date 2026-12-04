#!/usr/bin/env bash
# One conda env for both sides, so Rust and Python load the same librdkit build.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p mm mmroot data
[ -x mm/bin/micromamba ] || curl -sSL https://conda.anaconda.org/conda-forge/linux-64/micromamba-2.10.0-0.tar.bz2 | tar -xj -C mm
export MAMBA_ROOT_PREFIX=$(realpath mmroot)
[ -d "mmroot/envs/${BENCH_ENV:-bench}" ] || mm/bin/micromamba create -y -n "${BENCH_ENV:-bench}" -c conda-forge \
  "librdkit-dev 2026.09.3" "rdkit 2026.09.3" libboost-devel cxx-compiler "cmake>=3.22" "python 3.12.*" numpy
mm/bin/micromamba run -n "${BENCH_ENV:-bench}" python -c "import rdkit; print('rdkit', rdkit.__version__)"
[ -s data/zinc250k.csv ] || curl -sSL -o data/zinc250k.csv \
  https://raw.githubusercontent.com/aspuru-guzik-group/chemical_vae/master/models/zinc_properties/250k_rndm_zinc_drugs_clean_3.csv
wc -l data/zinc250k.csv; head -3 data/zinc250k.csv
