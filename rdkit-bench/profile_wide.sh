#!/usr/bin/env bash
# Usage: ./profile_wide.sh task... CPU profile of the Rust side of each task on the ChEMBL sample, into out-profile/:
# <task>.txt is profile.sh's flat profile; <task>.children.txt has each function's share with its callees, from DWARF
# call chains (the frame-pointer chains of profile.sh break inside RDKit). The task `none` is the startup parse alone.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p out-profile/data out-profile/out/rust && cd out-profile
ln -sfn ../../data/chembl.txt data/smiles.txt
ln -sfn ../../data/{bad.txt,bad_long.txt,fmcs_sets.txt} data/
for task in "$@"; do
  perf record -q -e cycles:u -F 199 --user-callchains --call-graph dwarf,16384 -o "$task.data" \
    ../rust/target/release/rdkit-bench "$task" > /dev/null
  perf report -i "$task.data" --stdio --no-children --sort dso,symbol -g none 2>/dev/null | grep -v '^#' | grep -v '^$' | awk "NR<=45" > "$task.txt"
  perf report -i "$task.data" --stdio --children --sort symbol -g none 2>/dev/null | grep -v '^#' | grep -v '^$' | awk "NR<=250" > "$task.children.txt"
  rm -f "$task.data"
done
