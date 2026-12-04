# rdkit-cxx 2026.9.2 (Rust) vs RDKit 2026.09.1 (Python)

## Machine

```
CPU(s):                                  32
Model name:                              AMD Ryzen 9 7950X 16-Core Processor
CPU(s) scaling MHz:                      78%
 20:31:20 up 9 days, 23:35,  5 users,  load average: 1.90, 3.11, 2.42
rustc 1.97.1 (8bab26f4f 2026-07-14)
python 3.12.16 rdkit 2026.09.1 numpy 2.5.5
  libboost                   1.90.0        h7e4b7b8_6            conda-forge
  librdkit                   2026.09.1     h61648e3_1            conda-forge
  rdkit                      2026.09.1     py312h5eb2359_1       conda-forge
```

## Agreement of results

| Task | Items | Identical | Note |
|---|---|---|---|
| parse | 50000 | 50000 (100.00%) |  |
| morgan | 50000 | 50000 (100.00%) |  |
| substruct | 50000 | 50000 (100.00%) |  |
| murcko | 50000 | 50000 (100.00%) |  |
| brics | 5000 | 5000 (100.00%) |  |
| butina | 3990 | 3990 (100.00%) |  |
| confs_t1 | 20 | 20 (100.00%) |  |
| confs_t8 | 20 | 20 (100.00%) |  |
| mt_t1 | 1 | 1 (100.00%) |  |
| mt_t4 | 1 | 1 (100.00%) |  |
| mt_t8 | 1 | 1 (100.00%) |  |
| mt_t16 | 1 | 1 (100.00%) |  |
| qed | 20000 | 20000 (100.00%) | max abs diff 0 |
| descriptors | 1085000 values | 1085000 (100.00%) | 217 descriptors; max rel diff 0 (qed) |
| embed | 300 | 300 (100.00%) | max coordinate diff 0 A; status differs for 0; failed to embed: 0 |

## Timings (best of 3 runs)

| Task | Items | Python, s | Rust, s | Rust faster by | Python, us/item | Rust, us/item |
|---|---|---|---|---|---|---|
| parse | 50000 | 4.489 | 4.299 | 1.04x | 89.8 | 86.0 |
| morgan | 50000 | 0.868 | 0.798 | 1.09x | 17.4 | 16.0 |
| substruct | 50000 | 1.254 | 1.020 | 1.23x | 25.1 | 20.4 |
| murcko | 50000 | 3.266 | 3.171 | 1.03x | 65.3 | 63.4 |
| qed | 20000 | 14.380 | 47.804 | 0.30x | 719.0 | 2390.2 |
| descriptors | 5000 | 14.287 | 42.619 | 0.34x | 2857.4 | 8523.8 |
| brics | 5000 | 8.880 | 13.908 | 0.64x | 1776.0 | 2781.6 |
| butina_dist | 4000 | 1.078 | 0.280 | 3.85x | 269.5 | 70.1 |
| butina_cluster | 4000 | 3.052 | 0.034 | 88.63x | 763.0 | 8.6 |
| embed | 300 | 9.201 | 9.155 | 1.01x | 30669.6 | 30515.6 |
| confs_t1 | 20 | 10.837 | 10.704 | 1.01x | 541836.1 | 535204.2 |
| confs_t8 | 20 | 1.656 | 10.725 | 0.15x | 82779.6 | 536233.8 |
| mt_parse_t1 | 20000 | 1.105 | 1.121 | 0.99x | 55.2 | 56.0 |
| mt_morgan_t1 | 20000 | 1.461 | 1.510 | 0.97x | 73.0 | 75.5 |
| mt_substruct_t1 | 20000 | 1.691 | 1.568 | 1.08x | 84.6 | 78.4 |
| mt_qed_t1 | 20000 | 15.379 | 25.807 | 0.60x | 768.9 | 1290.3 |
| mt_parse_t4 | 20000 | 0.283 | 0.283 | 1.00x | 14.1 | 14.2 |
| mt_morgan_t4 | 20000 | 0.379 | 0.385 | 0.98x | 18.9 | 19.3 |
| mt_substruct_t4 | 20000 | 0.439 | 0.568 | 0.77x | 22.0 | 28.4 |
| mt_qed_t4 | 20000 | 3.932 | 15.275 | 0.26x | 196.6 | 763.7 |
| mt_parse_t8 | 20000 | 0.150 | 0.145 | 1.03x | 7.5 | 7.3 |
| mt_morgan_t8 | 20000 | 0.211 | 0.206 | 1.02x | 10.6 | 10.3 |
| mt_substruct_t8 | 20000 | 0.233 | 0.577 | 0.40x | 11.6 | 28.8 |
| mt_qed_t8 | 20000 | 2.020 | 15.426 | 0.13x | 101.0 | 771.3 |
| mt_parse_t16 | 20000 | 0.093 | 0.086 | 1.08x | 4.7 | 4.3 |
| mt_morgan_t16 | 20000 | 0.133 | 0.127 | 1.05x | 6.6 | 6.3 |
| mt_substruct_t16 | 20000 | 0.154 | 0.599 | 0.26x | 7.7 | 30.0 |
| mt_qed_t16 | 20000 | 1.177 | 16.256 | 0.07x | 58.8 | 812.8 |
