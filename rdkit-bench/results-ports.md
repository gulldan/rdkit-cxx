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
