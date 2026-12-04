#!/usr/bin/env bash
# Usage: ./profile.sh task... Flat CPU profile of the Rust side of each task, into profile/<task>.txt.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p profile && cd profile && ln -sfn ../data data
for task in "$@"; do
  perf record -q -e cycles:u -F 499 --user-callchains -g -o "$task.data" ../rust/target/release/rdkit-bench "$task" > /dev/null
  perf report -i "$task.data" --stdio --no-children --sort dso,symbol -g none 2>/dev/null | grep -v '^#' | grep -v '^$' | awk "NR<=45" > "$task.txt"
  perf report -i "$task.data" --stdio --children --sort symbol -g none 2>/dev/null | grep -v '^#' | grep -v '^$' | awk "NR<=60" > "$task.children.txt"
  rm -f "$task.data"
done
