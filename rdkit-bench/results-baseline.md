# rdkit-cxx 2026.9.2 (Rust) vs RDKit 2026.09.1 (Python)

## Machine

```
CPU(s):                                  32
Model name:                              AMD Ryzen 9 7950X 16-Core Processor
CPU(s) scaling MHz:                      76%
 20:51:35 up 9 days, 23:55,  5 users,  load average: 2.06, 2.94, 2.85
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
| morgan | 50000 | 0.875 | 0.802 | 1.09x | 17.5 | 16.0 |
| butina_dist | 4000 | 0.830 | 0.205 | 4.06x | 207.5 | 51.1 |
| butina_cluster | 4000 | 3.619 | 0.034 | 106.82x | 904.8 | 8.5 |
| parse | 50000 | 4.572 | 4.265 | 1.07x | 91.4 | 85.3 |
| descriptors | 5000 | 13.967 | 41.834 | 0.33x | 2793.4 | 8366.8 |
| embed | 300 | 9.061 | 9.027 | 1.00x | 30202.0 | 30089.8 |
| qed | 20000 | 13.264 | 24.146 | 0.55x | 663.2 | 1207.3 |
| confs_t8 | 20 | 1.661 | 10.706 | 0.16x | 83072.3 | 535275.1 |
| confs_t1 | 20 | 10.792 | 10.685 | 1.01x | 539609.1 | 534230.6 |
| mt_parse_t1 | 20000 | 1.133 | 1.096 | 1.03x | 56.6 | 54.8 |
| mt_morgan_t1 | 20000 | 1.524 | 1.487 | 1.03x | 76.2 | 74.3 |
| mt_substruct_t1 | 20000 | 1.663 | 1.547 | 1.08x | 83.2 | 77.3 |
| mt_qed_t1 | 20000 | 14.681 | 25.422 | 0.58x | 734.1 | 1271.1 |
| mt_parse_t4 | 20000 | 0.294 | 0.282 | 1.04x | 14.7 | 14.1 |
| mt_morgan_t4 | 20000 | 0.396 | 0.383 | 1.03x | 19.8 | 19.1 |
| mt_substruct_t4 | 20000 | 0.438 | 0.566 | 0.77x | 21.9 | 28.3 |
| mt_qed_t4 | 20000 | 3.779 | 14.708 | 0.26x | 189.0 | 735.4 |
| mt_parse_t8 | 20000 | 0.153 | 0.144 | 1.07x | 7.7 | 7.2 |
| mt_morgan_t8 | 20000 | 0.209 | 0.195 | 1.07x | 10.4 | 9.8 |
| mt_substruct_t8 | 20000 | 0.226 | 0.594 | 0.38x | 11.3 | 29.7 |
| mt_qed_t8 | 20000 | 1.922 | 15.044 | 0.13x | 96.1 | 752.2 |
| mt_parse_t16 | 20000 | 0.106 | 0.095 | 1.12x | 5.3 | 4.7 |
| mt_morgan_t16 | 20000 | 0.138 | 0.122 | 1.12x | 6.9 | 6.1 |
| mt_substruct_t16 | 20000 | 0.139 | 0.602 | 0.23x | 7.0 | 30.1 |
| mt_qed_t16 | 20000 | 1.102 | 15.775 | 0.07x | 55.1 | 788.8 |
| murcko | 50000 | 3.290 | 3.112 | 1.06x | 65.8 | 62.2 |
| substruct | 50000 | 1.240 | 1.024 | 1.21x | 24.8 | 20.5 |
| brics | 5000 | 8.816 | 13.817 | 0.64x | 1763.3 | 2763.5 |
