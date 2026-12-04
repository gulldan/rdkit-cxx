# The modules ported from Python: rdkit-cxx 2026.9.2 (Rust) vs RDKit 2026.09.3 (Python)

The tasks of `tasks_ports.txt` (`./run.sh ports`), best of 3 runs, on a 32-thread AMD Ryzen 9 7950X that other
jobs shared, so the timings are provisional: the same binary has taken from 1.9 s to 3.3 s on one task.

- Python and "Rust after" are one run against RDKit 2026.09.3 (Python 3.12.16, rustc 1.97.1), Rust then Python.
- "Rust before" is the crate before the changes these tasks led to, measured against RDKit 2026.09.1 at the same
  sizes. It was not measured again against 2026.09.3.
- "Identical outputs" compares every output with Python 2026.09.3's, floats by their bits.

| Task | Items | Python, s | Rust before (2026.09.1), s | Rust after, s | Rust after vs Python | Identical outputs |
|---|---|---|---|---|---|---|
| recap | 3000 | 2.646 | 3.472 | 2.305 | 1.15x | 3000 of 3000 |
| hetero | 300 | 2.615 | 3.076 | 2.345 | 1.12x | 300 of 300 |
| brics_build | 2000 | 3.678 | 4.239 | 2.848 | 1.29x | 2000 of 2000 |
| estate_fp | 5000 | 0.991 | 3.211 | 0.606 | 1.64x | 5000 of 5000 |
| estate_types | 15000 | 2.243 | 4.568 | 1.519 | 1.48x | 15000 of 15000 |
| satis | 20000 | 1.907 | 0.610 | 0.355 | 5.37x | 20000 of 20000 |
| fraggle_frag | 500 | 1.918 | 1.923 | 1.792 | 1.07x | 500 of 500 |
| fraggle | 30 | 1.113 | 1.092 | 0.427 | 2.61x | 30 of 30 |
| fraggle_query | 100 | 2.151 | 5.785 | 1.583 | 1.36x | 100 of 100 |
| torsion | 5000 | 2.717 | 0.517 | 0.471 | 5.77x | 5000 of 5000 |
| tfd | 100 | 0.250 | 0.053 | 0.030 | 8.33x | 100 of 100 |
| conf_rms | 100 | 0.973 | 0.057 | 0.034 | 28.62x | 100 of 100 |
| salts | 20000 | 4.053 | 4.811 | 3.377 | 1.20x | 20000 of 20000 |
| maccs | 10000 | 3.972 | 3.788 | 3.790 | 1.05x | 10000 of 10000 |
| func_groups | 30000 | 2.450 | 2.354 | 1.890 | 1.30x | 30000 of 30000 |
| frag_matcher | 50000 | 0.577 | 0.441 | 0.445 | 1.30x | 50000 of 50000 |
| gobbi | 1000 | 2.979 | 1.013 | 0.725 | 4.11x | 1000 of 1000 |
| murcko_generic | 20000 | 3.108 | 2.039 | 1.890 | 1.64x | 20000 of 20000 |
| murcko_chiral | 20000 | 2.633 | 2.767 | 2.421 | 1.09x | 20000 of 20000 |
| stereo | 3000 | 1.328 | 0.625 | 0.551 | 2.41x | 3000 of 3000 |
| reg_hash | 3000 | 1.249 | 0.855 | 0.807 | 1.55x | 3000 of 3000 |
| sheridan | 3000 | 2.281 | 6.310 | 1.641 | 1.39x | 3000 of 3000 |
| simmap | 2000 | 1.147 | 1.481 | 0.189 | 6.07x | 2000 of 2000 |
| desc_calc | 2000 | 4.745 | 13.889 | 4.394 | 1.08x | 2000 of 2000 |
| scoring | 1500000 | 1.967 | 0.024 | 0.017 | 115.71x | 5 of 5 |
| enum_library | 120 | 1.768 | 3.366 | 1.721 | 1.03x | 14883 of 14883 |

Against RDKit 2026.09.1 every output was identical too. Its Python was slower on `estate_fp`, `stereo`, `simmap`,
and `desc_calc`: 2026.09.3 computes the EState indices and `Ipc` in C++, among other changes.

## The wrappers that return molecules RDKit makes

These tasks call wrappers that copied the molecule RDKit had just made into the `RWMol` Rust owns. The crate now
takes that molecule over (`to_rwmol`, `take_rwmol` in `rdkit-cxx/mol_checks.h`). RDKit 2026.09.3, same machine.

- "Rust before" (the crate at `2553289`) and "Rust after" are two binaries run in turn, task by task, in two
  rounds of best of 3, so both saw the same load. Their outputs are the same bytes for every task.
- Python is from the `./run.sh ports` run that followed, where every one of the 39 tasks matched Python on every
  output. That run's Rust times are within 4% of the "Rust after" column.

| Task | Items | Python, s | Rust before, s | Rust after, s | Rust after vs Python | Identical outputs |
|---|---|---|---|---|---|---|
| frags_mols | 20000 | 2.000 | 1.973 | 1.817 | 1.10x | 20000 of 20000 |
| frags_mols_raw | 50000 | 0.962 | 0.979 | 0.770 | 1.25x | 50000 of 50000 |
| renumber | 20000 | 1.083 | 1.005 | 0.925 | 1.17x | 20000 of 20000 |
| submol | 10000 | 1.167 | 0.834 | 0.684 | 1.71x | 10000 of 10000 |
| split_residues | 3000 | 0.398 | 0.511 | 0.416 | 0.96x | 3000 of 3000 |
| std_normalize | 20000 | 2.100 | 2.189 | 2.108 | 1.00x | 20000 of 20000 |
| replace_substructs | 20000 | 1.406 | 1.448 | 1.340 | 1.05x | 20000 of 20000 |
| frag_some_bonds | 10000 | 1.794 | 2.010 | 1.783 | 1.01x | 10000 of 10000 |
| mmpa | 500 | 1.543 | 1.594 | 1.534 | 1.01x | 500 of 500 |
| json_mols | 50000 | 0.653 | 1.158 | 1.019 | 0.64x | 50000 of 50000 |
| resonance | 2000 | 1.293 | 1.103 | 1.088 | 1.19x | 2000 of 2000 |
| erg | 20000 | 1.803 | 1.656 | 1.596 | 1.13x | 20000 of 20000 |
| deprotect | 10000 | 0.907 | 0.966 | 0.892 | 1.02x | 10000 of 10000 |

`json_mols` stays slower than Python for a reason other than a copy: `json_to_mols` parses the text, checks the
document, and serializes it again for RDKit, which parses it a second time (U1, U2). `split_residues` is level
with Python (0.399 s against 0.398 s in the `./run.sh ports` run).
