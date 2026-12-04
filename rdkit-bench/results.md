# rdkit-cxx 2026.9.2 (Rust) vs RDKit 2026.09.1 (Python)

## Machine

```
CPU(s):                                  32
Model name:                              AMD Ryzen 9 7950X 16-Core Processor
CPU(s) scaling MHz:                      81%
 22:39:08 up 10 days,  1:43,  5 users,  load average: 6.28, 4.00, 3.43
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
| morgan | 50000 | 0.875 | 0.817 | 1.07x | 17.5 | 16.3 |
| butina_dist | 4000 | 0.824 | 0.189 | 4.36x | 205.9 | 47.2 |
| butina_cluster | 4000 | 0.243 | 0.033 | 7.37x | 60.7 | 8.2 |
| parse | 50000 | 4.501 | 4.279 | 1.05x | 90.0 | 85.6 |
| descriptors | 5000 | 13.969 | 11.872 | 1.18x | 2793.8 | 2374.3 |
| embed | 300 | 9.024 | 9.115 | 0.99x | 30079.5 | 30383.1 |
| qed | 20000 | 13.189 | 11.355 | 1.16x | 659.5 | 567.8 |
| confs_t8 | 20 | 1.640 | 10.697 | 0.15x | 81978.4 | 534850.4 |
| confs_t1 | 20 | 10.792 | 10.670 | 1.01x | 539575.3 | 533488.4 |
| mt_parse_t1 | 20000 | 1.136 | 1.092 | 1.04x | 56.8 | 54.6 |
| mt_morgan_t1 | 20000 | 1.521 | 1.481 | 1.03x | 76.1 | 74.0 |
| mt_substruct_t1 | 20000 | 1.670 | 1.525 | 1.09x | 83.5 | 76.3 |
| mt_qed_t1 | 20000 | 14.717 | 12.774 | 1.15x | 735.8 | 638.7 |
| mt_parse_t4 | 20000 | 0.294 | 0.281 | 1.05x | 14.7 | 14.0 |
| mt_morgan_t4 | 20000 | 0.396 | 0.385 | 1.03x | 19.8 | 19.3 |
| mt_substruct_t4 | 20000 | 0.437 | 0.566 | 0.77x | 21.9 | 28.3 |
| mt_qed_t4 | 20000 | 3.789 | 11.780 | 0.32x | 189.4 | 589.0 |
| mt_parse_t8 | 20000 | 0.151 | 0.144 | 1.05x | 7.5 | 7.2 |
| mt_morgan_t8 | 20000 | 0.202 | 0.201 | 1.01x | 10.1 | 10.0 |
| mt_substruct_t8 | 20000 | 0.221 | 0.576 | 0.38x | 11.1 | 28.8 |
| mt_qed_t8 | 20000 | 1.927 | 11.952 | 0.16x | 96.3 | 597.6 |
| mt_parse_t16 | 20000 | 0.099 | 0.092 | 1.08x | 5.0 | 4.6 |
| mt_morgan_t16 | 20000 | 0.132 | 0.137 | 0.96x | 6.6 | 6.8 |
| mt_substruct_t16 | 20000 | 0.137 | 0.598 | 0.23x | 6.8 | 29.9 |
| mt_qed_t16 | 20000 | 1.100 | 12.755 | 0.09x | 55.0 | 637.8 |
| murcko | 50000 | 3.292 | 3.180 | 1.04x | 65.8 | 63.6 |
| substruct | 50000 | 1.251 | 1.045 | 1.20x | 25.0 | 20.9 |
| brics | 5000 | 8.803 | 8.078 | 1.09x | 1760.7 | 1615.6 |
