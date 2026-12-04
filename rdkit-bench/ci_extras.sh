#!/usr/bin/env bash
# The CI steps final_check.sh leaves out: the examples, the inventory checks, the version check and the races job.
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
# CI's races job: tests/threads.rs under Valgrind's DRD.
rm -f target/drd.log
CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_RUNNER="valgrind --tool=drd --suppressions=tests/drd.supp --log-file=target/drd.log" \
  conda cargo test --locked --test threads 2>&1 | tail -2
python3 tests/check_drd_log.py target/drd.log && echo "races: none" || echo "FAIL races"
