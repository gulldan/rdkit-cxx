#!/usr/bin/env bash
# Usage: ./run_wide.sh [task...]. The wide comparison on the ChEMBL sample of prep_chembl.py, in out-chembl/:
# each task on the Rust side, then the Python side, back to back under the benchmark lock and peak_rss.py;
# then 10 rounds of each task in one Rust process for RSS growth; then compare_wide.py > tables.md.
set -uo pipefail
cd "$(dirname "$0")"
here=$PWD
rust=$here/rust/target/release/rdkit-bench
py=$here/mmroot/envs/${BENCH_ENV:-bench}/bin/python
# numpy's BLAS would otherwise run the descriptors' eigenvalue solvers on every core.
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1

# both_sides TASK [WRAPPER...]: the task on the Rust side, then the Python side, each under peak_rss.py.
both_sides() {
  local task=$1
  shift
  $py "$here/peak_rss.py" "out/rust/mem_$task.txt" "$@" "$rust" "$task"
  $py "$here/peak_rss.py" "out/py/mem_$task.txt" "$@" "$py" "$here/bench_py.py" "$task"
}
export here rust py
export -f both_sides

# run_in DIR SMILES TASK...: the tasks in DIR, on the molecules of data/SMILES.
run_in() {
  local dir=$1 smiles=$2 d
  shift 2
  for d in "$dir" "$dir/loops"; do
    mkdir -p "$d/data" "$d/out/rust" "$d/out/py"
    ln -sfn "$here/data/$smiles" "$d/data/smiles.txt"
    ln -sfn "$here"/data/{bad.txt,bad_long.txt,fmcs_sets.txt} "$d/data/"
    # tasks_ports.py reads its task sizes from the current folder when bench_py.py imports it.
    ln -sfn "$here/tasks_ports.txt" "$d/"
  done
  cd "$dir"
  # Other runs hold the lock for minutes each, so a lock per task would queue behind them 30 times: 6 tasks per lock.
  printf '%s\n' "$@" | grep -v '^bad_long_' | xargs -r -n 6 flock /mnt/storage/rdkit-cxx/bench.lock \
    bash -c 'for task; do both_sides "$task"; done' _
  # A very long string may hang or crash a side: no lock or timing, and the memory table shows how each run ended.
  printf '%s\n' "$@" | grep '^bad_long_' | xargs -r -P 4 -I{} bash -c 'both_sides {} timeout 120'
  # descriptors takes minutes a round on this sample: 3 rounds of it, 10 of the others. RETIME=1 keeps the rounds
  # of an earlier run and only times the tasks again.
  [ -n "${RETIME:-}" ] || (cd loops && printf '%s\n' "$@" | grep -v '^bad_long_' | xargs -P 4 -I{} sh -c "
    BENCH_LOOPS=\$([ {} = descriptors ] && echo 3 || echo 10) $rust {} 2>&1 | grep rss_kb > ../out/rust/rss_{}.txt")
  $py "$here/compare_wide.py" > tables.md
  cd "$here"
}

tasks=("$@")
if [ $# -eq 0 ]; then
  rm -rf out-chembl out-chembl-short
  tasks=(parse morgan substruct murcko qed descriptors brics butina embed confs_t1
    bad std_cleanup std_tautomer std_uncharge std_parent reactions fmcs substruct_lib molblock sdf inchi svg fps
    bulk_sim cip hs molhash pickle align)
  for i in $(seq 0 "$(tr -cd '\036' < data/bad_long.txt | wc -c)"); do tasks+=("bad_long_$i"); done
fi
# BRICSDecompose runs for minutes on some larger molecules: brics gets those with SMILES of at most 80 characters.
others=() short=()
for task in "${tasks[@]}"; do
  if [ "$task" = brics ]; then short+=("$task"); else others+=("$task"); fi
done
[ ${#others[@]} -eq 0 ] || run_in out-chembl chembl.txt "${others[@]}"
[ ${#short[@]} -eq 0 ] || run_in out-chembl-short chembl_short.txt "${short[@]}"
cat out-chembl*/tables.md
