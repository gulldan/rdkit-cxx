# rdkit-cxx against Python RDKit

Runs the same tasks through this checkout of rdkit-cxx and through RDKit's Python, on the same
`librdkit` from one conda environment, and compares every output and the timings.

```sh
./setup_env.sh     # micromamba, the conda env, ZINC250k
./build.sh         # data/smiles.txt and the Rust side, release build
./run.sh [task]    # Rust, then Python, then compare.py -> results.md
./final_check.sh   # the crate's fmt, clippy, tests and docs, then ./run.sh
./profile.sh task  # perf profile of the Rust side
```

`BENCH_ENV` names the conda env the scripts make and use (default `bench`), for a run against another
RDKit release. `build_rdkit.sh` builds RDKit 2026.09.1 from source with the fixes that let
substructure matches run in parallel, which conda-forge's build of that release lacks;
`RDKIT_PREFIX=<its prefix> ./build.sh` measures the crate against it.

`sync.sh NAME` copies the checkout to the build server. Each task has the same name in
`rust/src/main.rs` and `bench_py.py`; `compare.py` lists them.

The tasks for the modules RDKit writes in Python are apart: `rust/src/ports.rs`, `tasks_ports.py`, and
their sizes in `tasks_ports.txt`; `./run.sh ports` runs them all, and `results-ports.md` has their timings.

The wide comparison runs those tasks and more areas (`rust/src/wide.rs`, `tasks_wide.py`) on a ChEMBL
sample and on bad input, and measures memory; `results-wide.md` has its results.

```sh
mmroot/envs/bench/bin/python -I prep_chembl.py   # ChEMBL 37 sample, FMCS sets, bad input -> data/
./run_wide.sh [task]                             # both sides -> out-chembl/tables.md
```
