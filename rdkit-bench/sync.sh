#!/usr/bin/env bash
# Usage: rdkit-bench/sync.sh NAME. Copies this checkout to gpu-server:/mnt/storage/rdkit-cxx/NAME.
# Every copy shares one conda env and one data folder (shared/), so they are links here.
set -euo pipefail
name=$1 root=/mnt/storage/rdkit-cxx
cd "$(dirname "$0")/.."
ssh gpu-server "mkdir -p $root/shared/{mm,mmroot,data} $root/$name/rdkit-bench && ln -sfn $root/shared/{mm,mmroot,data} $root/$name/rdkit-bench/"
rsync -a --delete --exclude .git --exclude target --exclude '/rdkit-bench/out*' --exclude /rdkit-bench/crate-tests.log \
  --exclude /rdkit-bench/profile --exclude /rdkit-bench/venv --exclude /rdkit-bench/mm --exclude /rdkit-bench/mmroot --exclude /rdkit-bench/data \
  ./ "gpu-server:$root/$name/"
