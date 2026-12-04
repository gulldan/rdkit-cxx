# The wide comparison: rdkit-cxx 2026.9.2 (Rust) vs RDKit 2026.09.3 (Python)

`./run_wide.sh` runs the single-thread tasks of `run.sh` and more areas of the API (`rust/src/wide.rs`,
`tasks_wide.py`) on a ChEMBL sample and on bad input, on both sides, and measures time and memory.

- **What ran.** The crate at `dev` ed85120 with this branch's harness, against the shared env `rdkit0903`
  (`BENCH_ENV=rdkit0903`): rdkit and librdkit 2026.09.3 from conda-forge, Python 3.12.16, numpy 2.5.5, Boost 1.90.0,
  rustc 1.97.1. Every number and every result in this file is from that env. Linux x86-64 only.
- **Machine.** A 32-thread AMD Ryzen 9 7950X that other jobs shared. Each timed run held
  `/mnt/storage/rdkit-cxx/bench.lock`, Rust then Python back to back, but jobs that do not take the lock ran beside
  it, so the timings are provisional: repeats of one task in one process differed by a few percent, and by up to
  50% for `pickle_read` (1.02 to 1.53 s on the Rust side).
- **Timing.** One process per task and side, best of 3 repeats, one thread (numpy's BLAS pinned to one thread too).
  "Second pass" is the same measurement repeated later for the tasks where the first pass had Rust behind or level
  (blank where a task was not timed again).
- **Agreement.** The two sides' output files are compared line by line; floats are compared by their bits.
- **Memory.** Peak resident memory of each task's process (`peak_rss.py`), and the Rust process's resident memory
  after each of 10 rounds of the same task in one process (`BENCH_LOOPS=10`; 3 rounds for `descriptors`).
- **Not here.** MACCS keys, stereoisomer enumeration, and the conformer RMS matrix were dropped from this set
  because `tasks_ports.txt` measures them (`maccs`, `stereo`, `conf_rms` in `results-ports.md`).

## Data

Made by `prep_chembl.py` from ChEMBL 37's `chembl_37_chemreps.txt.gz` (EBI's FTP site), with the env `bench`
(RDKit 2026.09.1), before the pin moved; the files were not made again with 2026.09.3.

| File | Contents |
|---|---|
| `data/chembl.txt` | 100,000 SMILES: 90,000 at random, and 2,000 each of metal-containing, charged, macrocyclic, peptide-like, and stereo-heavy molecules |
| `data/chembl_short.txt` | the 83,397 of them with SMILES of at most 80 characters; `brics` runs on it, because `BRICSDecompose` takes minutes on some of the larger molecules |
| `data/fmcs_sets.txt` | 48 sets of 3 or 4 similar molecules whose MCS search ends within a second |
| `data/bad.txt` | 20,345 strings: 341 written by hand (empty, whitespace, unclosed rings and branches, impossible valences, bad aromatic rings, bad CXSMILES, non-ASCII, control characters), 4 that ChEMBL has and RDKit refuses, and 20,000 ChEMBL SMILES with one random edit each (a character deleted, inserted, replaced, or swapped with another, or the string cut short) |
| `data/bad_long.txt` | 23 very long strings, each run in its own process with a 120 s limit |

The areas added to the tasks of `run.sh`, with the task that covers each:

| Area | Tasks | What is compared |
|---|---|---|
| Bad input | `bad`, `bad_long_N` | whether the string parses, the canonical SMILES if it does, else the kind of error and its atom indices |
| rdMolStandardize | `std_cleanup`, `std_tautomer`, `std_uncharge`, `std_parent` | SMILES after `Cleanup`, `CanonicalTautomer`, `Uncharger.uncharge`, `FragmentParent` |
| Reactions | `reactions` | product SMILES of four one-reactant reactions and an amide coupling |
| FMCS | `fmcs` | atoms, bonds, and SMARTS of `FindMCS` on each set |
| SubstructLibrary | `substruct_lib` (`ssl_build`, `ssl_search`) | counts and matching ids of 12 queries in a library of 30,000 with pattern fingerprints |
| Mol blocks and SDF | `molblock` (`depict`, `molblock_write`, `molblock_read`), `sdf` (`sdf_write`, `sdf_read`) | the mol blocks, the SD file byte for byte (`sdf_file`), and the SMILES and properties read back |
| InChI | `inchi` | InChI and InChIKey |
| Drawing | `svg` | the SVG text of `MolDraw2DSVG` |
| Fingerprints | `fps` (`fp_rdkit`, `fp_atompair`, `fp_torsion`, `fp_pattern`, `fp_atompair_count`), `bulk_sim` | on bits, sparse counts, and bulk Tanimoto and Dice of 500 queries against 20,000 |
| Stereo | `cip` (`cip`, `chiral_centers`) | the new CIP labeller's labels, and `FindMolChiralCenters` |
| Hydrogens | `hs` (`add_hs`, `remove_hs`) | atom counts with hydrogens, SMILES after removing them |
| Hashes | `molhash` | 19 `rdMolHash` functions |
| Pickles | `pickle` (`pickle_write`, `pickle_read`) | the pickle's length and a checksum of its bytes, and the SMILES read back |
| Conformers | `align` (`align_confs`, `best_rms`) | RMS lists of `AlignMolConformers` and `GetBestRMS` |

## Agreement of results

Every task's output is identical on the two sides except one line of `bad`.

| Task | Items | Identical | Note |
|---|---|---|---|
| align | 100 | 100 (100.00%) |  |
| bad | 20345 | 20344 (100.00%) | parses on one side only: 0; line 263: rust `ERR Runtime` / py `ERR Parse` |
| brics | 5000 | 5000 (100.00%) |  |
| bulk_sim | 500 | 500 (100.00%) |  |
| butina | 3926 | 3926 (100.00%) |  |
| chiral_centers | 20000 | 20000 (100.00%) |  |
| cip | 20000 | 20000 (100.00%) |  |
| confs_t1 | 20 | 20 (100.00%) |  |
| descriptors | 5001 | 5001 (100.00%) |  |
| embed | 300 | 300 (100.00%) |  |
| fmcs | 48 | 48 (100.00%) |  |
| fp_atompair | 10000 | 10000 (100.00%) |  |
| fp_atompair_count | 10000 | 10000 (100.00%) |  |
| fp_pattern | 10000 | 10000 (100.00%) |  |
| fp_rdkit | 10000 | 10000 (100.00%) |  |
| fp_torsion | 10000 | 10000 (100.00%) |  |
| hs | 50000 | 50000 (100.00%) |  |
| inchi | 10000 | 10000 (100.00%) |  |
| molblock | 5000 | 5000 (100.00%) |  |
| molhash | 3000 | 3000 (100.00%) |  |
| morgan | 100000 | 100000 (100.00%) |  |
| murcko | 100000 | 100000 (100.00%) |  |
| parse | 100000 | 100000 (100.00%) |  |
| pickle | 100000 | 100000 (100.00%) |  |
| qed | 20000 | 20000 (100.00%) |  |
| reactions | 10000 | 10000 (100.00%) |  |
| sdf | 10000 | 10000 (100.00%) |  |
| sdf_file | 800217 | 800217 (100.00%) |  |
| std_cleanup | 5000 | 5000 (100.00%) |  |
| std_parent | 5000 | 5000 (100.00%) |  |
| std_tautomer | 200 | 200 (100.00%) |  |
| std_uncharge | 50000 | 50000 (100.00%) |  |
| substruct | 100000 | 100000 (100.00%) |  |
| substruct_lib | 12 | 12 (100.00%) |  |
| svg | 3000 | 3000 (100.00%) |  |

### Bad input

No string parses on one side and not on the other. The outcomes, the same on both sides except the one line under
"Disagreements":

| Strings | Parse | Parse error | AtomValence | AtomKekulize | Kekulize | Runtime |
|---|---|---|---|---|---|---|
| 341 written by hand | 121 | 168 (Python 169) | 24 | 19 | 7 | 2 (Python 1) |
| 20,004 from ChEMBL | 3,978 | 12,109 | 1,192 | 485 | 2,240 | 0 |

The `Runtime` both sides share is `[#200]`, which parses unsanitized and fails in sanitization ("Atomic number not
found"). One molecule of `cip` (index 115, a 102-atom cage of fused rings) is an error on both sides: `Runtime`,
"Digraph generation failed: more than 100000 nodes found".

The very long strings. "No result" means the process was still running at the 120 s limit, in the call after the
parse (writing the SMILES) where the row says "parses". Both sides gave the same result wherever both gave one.

| # | String | Rust | Python |
|---|---|---|---|
| 0 | `C` x 5,000 | parses | parses |
| 1 | `C` x 20,000 | parses, then the SMILES writer overflows the stack: abort (SIGABRT) | parses, then segmentation fault |
| 2 | `C` x 100,000 | parses, no result | parses, no result |
| 3 | `C` x 1,000,000 | parses, no result | parses, no result |
| 4 | `C.` x 100,000 | Parse error | Parse error |
| 5 | `C1CC1` x 20,000 | still parsing at the limit | still parsing at the limit |
| 6 | `c1ccccc1` x 10,000 | parses, then stack overflow as 1 | parses, then segmentation fault |
| 7 | `(` x 100,000, `C` | Parse error | Parse error |
| 8 | `C`, `(C` x 2,000, `)` x 2,000 | parses | parses |
| 9 | the same with 100,000 levels | parses, then stack overflow just under the limit | parses, no result |
| 10 | `C`, `=` x 100,000, `C` | Parse error | Parse error |
| 11 | `.` x 100,000 | Parse error | Parse error |
| 12 | 1,000,000 spaces | Parse error | Parse error |
| 13 | `[`, `1` x 100,000, `C]` | Parse error | Parse error |
| 14 | `[C`, `+` x 100,000, `]` | Parse error | Parse error |
| 15 | `C%99` x 50,000 | Parse error | Parse error |
| 16 | `C1` x 50,000 | Parse error | Parse error |
| 17 | `é` x 100,000 | Parse error | Parse error |
| 18 | `C` x 100,000, `(` | Parse error | Parse error |
| 19 | `N[C@@H](C)C(=O)` x 10,000, `O` | parses, no result | parses, no result |
| 20 | `[C@@H](F)(Cl)` x 30,000, `Br` | AtomValence error, atom 3 | the same |
| 21 | `C/C=C/` x 30,000, `C` | still parsing at the limit | still parsing at the limit |
| 22 | `C` x 100,000 with a CXSMILES atom-label list | parses, no result | parses, no result |

A chain of 20,000 atoms parses and then ends the process on both sides when its SMILES is written: RDKit recurses
too deep. Rust prints "thread 'main' has overflowed its stack" and aborts, Python dies of a segmentation fault;
neither can return an error, so safe Rust code can end the process with such a molecule. Whether that is within
CONVENTIONS' U1 is the owner's call. String 9 is recorded as a timeout on the Rust side because the limit passed
while the core was being written; the order of the log's lines shows the overflow was that process's. In an earlier
run of this set against the crate at `dev` ac27dd8 with a 900 s limit, strings 2 and 9 ended in the same crash on
both sides after 265 to 281 s.

## Timings

Best of 3, seconds. "Rust faster by" is Python's time over Rust's, so below 1.00x Rust is slower.

| Task | Items | Python, s | Rust, s | Rust faster by | Second pass: Python, s | Rust, s | Rust faster by |
|---|---|---|---|---|---|---|---|
| add_hs | 50000 | 1.283 | 0.851 | 1.51x |  |  |  |
| align_confs | 300000 | 1.085 | 0.813 | 1.33x |  |  |  |
| bad | 20345 | 0.772 | 0.844 | 0.91x | 0.771 | 0.787 | 0.98x |
| best_rms | 10000 | 1.291 | 1.239 | 1.04x |  |  |  |
| brics | 5000 | 10.851 | 10.131 | 1.07x |  |  |  |
| bulk_sim | 10000000 | 1.300 | 0.496 | 2.62x |  |  |  |
| butina_cluster | 4000 | 0.239 | 0.033 | 7.36x |  |  |  |
| butina_dist | 4000 | 0.842 | 0.199 | 4.23x |  |  |  |
| chiral_centers | 20000 | 1.453 | 0.372 | 3.90x |  |  |  |
| cip | 20000 | 2.141 | 2.143 | 1.00x |  |  |  |
| confs_t1 | 20 | 16.123 | 15.465 | 1.04x |  |  |  |
| depict | 5000 | 6.458 | 6.349 | 1.02x | 6.465 | 6.532 | 0.99x |
| descriptors | 5000 | 15.095 | 18.837 | 0.80x | 15.026 | 18.821 | 0.80x |
| embed | 300 | 17.179 | 17.326 | 0.99x | 17.735 | 17.692 | 1.00x |
| fmcs | 48 | 4.706 | 4.712 | 1.00x |  |  |  |
| fp_atompair | 10000 | 0.572 | 1.535 | 0.37x | 0.574 | 1.546 | 0.37x |
| fp_atompair_count | 10000 | 0.590 | 1.877 | 0.31x | 0.587 | 1.782 | 0.33x |
| fp_pattern | 10000 | 1.671 | 1.691 | 0.99x | 1.661 | 1.673 | 0.99x |
| fp_rdkit | 10000 | 6.984 | 6.852 | 1.02x | 6.899 | 6.879 | 1.00x |
| fp_torsion | 10000 | 0.644 | 0.685 | 0.94x | 0.639 | 0.676 | 0.95x |
| inchi | 10000 | 1.740 | 1.691 | 1.03x | 1.762 | 1.679 | 1.05x |
| molblock_read | 5000 | 0.780 | 0.803 | 0.97x | 0.805 | 0.895 | 0.90x |
| molblock_write | 5000 | 0.297 | 0.254 | 1.17x | 0.307 | 0.315 | 0.97x |
| molhash | 3000 | 2.798 | 2.760 | 1.01x |  |  |  |
| morgan | 100000 | 2.634 | 2.532 | 1.04x |  |  |  |
| murcko | 100000 | 19.263 | 19.855 | 0.97x | 19.066 | 19.558 | 0.97x |
| parse | 100000 | 13.290 | 13.077 | 1.02x | 13.384 | 13.117 | 1.02x |
| pickle_read | 100000 | 1.157 | 1.021 | 1.13x | 1.127 | 1.016 | 1.11x |
| pickle_write | 100000 | 1.348 | 1.629 | 0.83x | 1.351 | 1.629 | 0.83x |
| qed | 20000 | 13.893 | 14.863 | 0.93x | 13.931 | 15.294 | 0.91x |
| reactions | 10000 | 4.925 | 5.484 | 0.90x | 4.858 | 5.459 | 0.89x |
| remove_hs | 50000 | 3.818 | 3.758 | 1.02x |  |  |  |
| sdf_read | 10000 | 1.668 | 1.738 | 0.96x | 1.750 | 1.760 | 0.99x |
| sdf_write | 10000 | 0.623 | 0.542 | 1.15x | 0.700 | 0.553 | 1.27x |
| ssl_build | 30000 | 5.357 | 5.210 | 1.03x |  |  |  |
| ssl_search | 30000 | 3.242 | 3.239 | 1.00x |  |  |  |
| std_cleanup | 5000 | 2.438 | 2.461 | 0.99x | 2.535 | 2.599 | 0.98x |
| std_parent | 5000 | 2.485 | 2.515 | 0.99x | 2.493 | 2.516 | 0.99x |
| std_tautomer | 200 | 5.494 | 5.478 | 1.00x |  |  |  |
| std_uncharge | 50000 | 3.933 | 3.883 | 1.01x |  |  |  |
| substruct | 100000 | 3.265 | 3.037 | 1.07x |  |  |  |
| svg | 3000 | 5.189 | 5.696 | 0.91x | 5.199 | 5.724 | 0.91x |

## Memory

Both sides parse all 100,000 molecules at startup whatever the task (83,397 for `brics`), which is about 4.4 GB of
every figure here. The last column is the highest resident memory after any later round minus that after round 1,
over the number of later rounds.

| Task | Python peak, MB | Rust peak, MB | Rust / Python | Rust RSS after rounds 1, 2, 5, 10, MB | Growth per round, at most, MB |
|---|---|---|---|---|---|
| align | 4613 | 4444 | 0.96 | 4443, 4444, 4444, 4444 | +0.1 |
| bad | 4529 | 4439 | 0.98 | 4439, 4440, 4440, 4440 | +0.1 |
| brics | 3184 | 3102 | 0.97 | 3102, 3102, 3102, 3102 | +0.0 |
| bulk_sim | 6066 | 4755 | 0.78 | 4440, 4440, 4440, 4437 | +0.1 |
| butina | 5454 | 4618 | 0.85 | 4557, 4615, 4554, 4615 | +6.5 |
| cip | 5052 | 4962 | 0.98 | 4926, 4938, 4926, 4945 | +3.8 |
| confs_t1 | 4533 | 4446 | 0.98 | 4446, 4447, 4447, 4447 | +0.1 |
| descriptors | 4914 | 4579 | 0.93 | 4569, 4503 | +2.8 |
| embed | 4536 | 4451 | 0.98 | 4451, 4452, 4452, 4452 | +0.1 |
| fmcs | 4659 | 4573 | 0.98 | 4574, 4575, 4575, 4572 | +0.1 |
| fps | 5034 | 4781 | 0.95 | 4758, 4758, 4755, 4475 | +0.1 |
| hs | 10333 | 10232 | 0.99 | 10232, 9321, 10227, 9054 | -0.5 |
| inchi | 4530 | 4444 | 0.98 | 4444, 4445, 4442, 4442 | +0.1 |
| molblock | 4699 | 4614 | 0.98 | 4598, 4578, 4580, 4580 | -1.9 |
| molhash | 4533 | 4447 | 0.98 | 4444, 4444, 4441, 4443 | +0.1 |
| morgan | 4671 | 4529 | 0.97 | 4504, 4506, 4501, 4505 | +0.2 |
| murcko | 6730 | 4505 | 0.67 | 4503, 4490, 4500, 4360 | -0.2 |
| parse | 4548 | 4468 | 0.98 | 4459, 4443, 4301, 4458 | +0.1 |
| pickle | 7815 | 7696 | 0.98 | 7696, 6637, 7693, 6131 | -0.3 |
| qed | 4524 | 4439 | 0.98 | 4439, 4440, 4440, 4440 | +0.1 |
| reactions | 4549 | 4463 | 0.98 | 4459, 4430, 4458, 4456 | -0.1 |
| sdf | 4770 | 4680 | 0.98 | 4681, 4669, 4679, 3014 | -0.3 |
| std_cleanup | 4521 | 4436 | 0.98 | 4436, 4436, 4436, 4436 | +0.1 |
| std_parent | 4522 | 4437 | 0.98 | 4436, 4436, 4436, 4436 | +0.1 |
| std_tautomer | 4595 | 4509 | 0.98 | 4510, 4510, 4507, 4507 | +0.1 |
| std_uncharge | 4535 | 4448 | 0.98 | 4449, 4450, 4446, 4447 | +0.1 |
| substruct | 4533 | 4445 | 0.98 | 4444, 4445, 4445, 4445 | +0.1 |
| substruct_lib | 5902 | 5816 | 0.99 | 5816, 5144, 5813, 5141 | -0.3 |
| svg | 4775 | 4629 | 0.97 | 4566, 4567, 4563, 4563 | +0.1 |

- Rust's peak is 1% to 4% below Python's for most tasks. It is well below where Python keeps something per
  molecule: `murcko` (RDKit stores the distance matrix on each molecule, which the crate clears), `bulk_sim` and
  `butina` (Python lists of floats), `descriptors`, `fps`.
- No task grows steadily over 10 rounds. Where the last column is above 1 MB (`butina`, `cip`, `descriptors`) the
  figure goes up and down between rounds instead of climbing: `butina` is back at round 1's level in round 5.
  Where a later round is far below round 1 (`hs`, `pickle`, `sdf`, `substruct_lib`), glibc returned freed memory to
  the system.
- The Python side's memory over rounds was not measured.

## Disagreements

One, in `bad` (string 263, line 264 of the output): the kind of error for a CXSMILES data S-group without its
fields. Both sides refuse the string. Fixed in the crate since (see "After the crate's fixes"): `bad` is now
identical on all 20,345 lines.

```rust
use rdkit_cxx::chem::rdmolfiles::mol_from_smiles;

fn main() {
    for s in ["CCO |SgD:2:pKa:4.5|", "CCO |SgD:2:pKa|", "CCO |bad"] {
        println!("{s:?} -> {:?}", mol_from_smiles(s).err());
    }
}
```

```text
"CCO |SgD:2:pKa:4.5|" -> Some(Runtime { message: "Pre-condition Violation\n\tparse_data_sgroup_attr: first >= last\n\tViolation occurred on line 742 in file Code/GraphMol/SmilesParse/CXSmilesOps.cpp\n\tFailed Expression: first < last\n\tRDKIT: 2026.09.3\n\tBOOST: \n" })
"CCO |SgD:2:pKa|" -> Some(Runtime { message: (the same) })
"CCO |bad" -> Some(Parse { message: "failure parsing CXSMILES extensions" })
```

```python
from rdkit import Chem

for s in ["CCO |SgD:2:pKa:4.5|", "CCO |SgD:2:pKa|", "CCO |bad"]:
    print(repr(s), "->", Chem.MolFromSmiles(s), Chem.MolFromSmiles(s, sanitize=False))
```

```text
'CCO |SgD:2:pKa:4.5|' -> None None
'CCO |SgD:2:pKa|' -> None None
'CCO |bad' -> None None
```

Reading: the crate is the side to change. Its rule is that a parse that returns `None` in Python returns
`Error::Parse` (README, CONVENTIONS E2), and Python returns `None` here: its binding turns what the parser throws
into `None`. RDKit's CXSMILES parser trips a precondition on this input instead of reporting a parse failure, which
is RDKit's defect, and the crate passes it on as `Error::Runtime`. The message is the more useful one, so the
fix is to keep it and change the kind. The same was seen on RDKit 2026.09.1 (env `bench`) before the pin moved.

## Tasks where Rust is slower than Python

Profiles are of the Rust side on the ChEMBL sample (`./profile_wide.sh <task>`, which writes `profile.sh`'s flat
report and, from DWARF call chains, each function's share with its callees). A profile covers the whole process,
startup parse included; "of the task" below means after taking the startup parse out. The Python side was not
profiled, so where no crate function is named the cause is not established.

| Task | Rust faster by (first pass, second pass) | Cause, in one line |
|---|---|---|
| `fp_atompair_count` | 0.31x, 0.33x | the crate drops the cached distance matrix after each call, Python reuses it |
| `fp_atompair` | 0.37x, 0.37x | the same; equal on the first repeat |
| `descriptors` | 0.80x, 0.80x | the same for the matrix and the descriptor caches; Rust is faster on the first repeat |
| `pickle_write` | 0.83x, 0.83x | likely the wrapper's checks before pickling and its byte-by-byte copy after it |
| `reactions` | 0.90x, 0.89x | likely the copies of the reactants made before each run |
| `svg` | 0.91x, 0.91x | likely the wrapper's font and layout checks before drawing |
| `qed` | 0.93x, 0.91x | not found |
| `molblock_read` | 0.97x, 0.90x | likely the wrapper's scan of the text before RDKit parses it |
| `fp_torsion` | 0.94x, 0.95x | not found; about 4 microseconds a molecule |
| `murcko` | 0.97x, 0.97x | not established |
| `bad` | 0.91x, 0.98x | not repeatable |
| `sdf_read` | 0.96x, 0.99x | not repeatable; the same scan as `molblock_read` |

Level within 1% to 3%, on one side or the other between the passes, and not counted as slower: `fp_pattern` (0.99x,
0.99x), `std_cleanup` (0.99x, 0.98x), `std_parent` (0.99x, 0.99x), `embed` (0.99x, 1.00x), `depict` (1.02x, 0.99x),
`molblock_write` (1.17x, 0.97x).

### fp_atompair, fp_atompair_count, descriptors: caches the crate clears

The three repeats, seconds:

| Task | Python | Rust |
|---|---|---|
| `fp_atompair` | 1.55, 0.57, 0.67 | 1.54, 1.55, 1.55 |
| `fp_atompair_count` (after `fp_atompair`, same molecules) | 0.59, 0.72, 0.65 | 1.88, 1.96, 1.94 |
| `descriptors` | 21.5, 15.1, 15.2 | 18.9, 18.8, 18.9 |

`fps` (the five fingerprints in one process), flat: `FingerprintGenerator::getFingerprintHelper` 13.1%,
`FloydWarshall` 11.3%, `RDKitFPUtils::generateBondHashes` 8.0%, `cfree` 4.8%, `Subgraphs::recurseWalkRange` 2.7%.
Of the task: `AtomPairEnvGenerator::getEnvironments` 14.6%, of which `MolOps::getDistanceMat` 14.0%
(`FloydWarshall` 13.8%).

`descriptors`, flat: `FloydWarshall` 11.5%, `VF2SubState` (substructure matching) 8.4%, Eigen's tridiagonal
eigenvalue solver 8.1%, `cfree` 2.9%, `malloc` 2.6%. Of the task: `SubstructMatch` 24.0%, `BCUT2D` 16.0%,
`getDistanceMat` 13.8%, `getCrippenAtomContribs` 12.6%. The port's own code is under 1% (`get_distance_matrix` 0.7%,
a sort in `graph_descriptors` 0.2%).

Reading: not slower code. RDKit stores the topological distance matrix, and several descriptors' intermediate
values, as properties of the molecule, and reuses them on the next call. Python's second and third repeats, and its
count fingerprint after the bit fingerprint, find them there. The crate clears them before and after each call by
design (`MatrixCacheGuard`, `DescriptorCacheGuard` in `wrapper/include/rdkit-cxx/mol_checks.h`), so every call pays
for the matrix. On the first repeat, where both sides compute everything, the atom-pair fingerprint takes the same
time and the descriptors are 1.13x to 1.14x faster in Rust. The cost is real for a caller that computes several
matrix-based values of the same molecule; Python pays for it in memory (`murcko`, `fps` in the memory table).

Since then these tasks give each repeat new copies of the molecules on both sides, made before the clock starts
(`timed_fresh` in `rust/src/main.rs`, `timed(..., fresh=...)` in `bench_py.py`), so neither side finds a cache
from the last repeat; see "After the crate's fixes".

### pickle_write

Rust 1.63 to 1.68 s; Python 1.35 to 1.38 s, in both passes. (`pickle_read` is 1.11x to 1.13x faster in Rust.)

`pickle` (write, read, and the SMILES of what was read), flat: `cfree` 6.8%, `std::operator+` on strings 3.1%,
`std::ostream::write` 2.9%, `rdkit_cxx::check_bond_queries` 2.6%, `malloc` 2.3%. With callees:
`rdkit_cxx::mol_to_binary` 14.7% of the run, 1.8% in its own body, against about 12.8% for RDKit's
`MolPickler::pickleMol` inside it.

Reading: what the wrapper does around RDKit's pickler, all in the crate.

- `check_picklable` (`wrapper/src/mol_checks.cpp`) walks the molecule before each pickle (`check_bond_queries`).
- Its `check_prop_counts` builds an error-message prefix (`where + "atom " + std::to_string(idx)`) for every atom
  and bond of every molecule, though the message is needed only when the check fails. By the code that is the
  string concatenation in the profile; perf did not resolve that row's callers.
- `mol_to_binary` (`wrapper/src/mol.cpp`) copies the pickle into the Rust vector with one `push_back` per byte.

Building the prefix only on failure and copying in one call would likely close most of the gap. Not tried: this
branch changes only `rdkit-bench/`.

### reactions

Rust 5.46 to 5.56 s; Python 4.86 to 4.99 s, in both passes.

Flat: `cfree` 5.8%, `Chirality::iterateCIPRanks` 4.6%, `malloc` 3.4%, `ROMol::getAtomWithIdx` 2.4%, `operator new`
2.2%. Of the task: `MolToSmiles` of the products 58.7% (the same work on both sides), `run_Reactants` 20.3%,
`ROMol::destroy` 19.4%, `operator new` 13.0%. `ROMol::initFromOther` (copying a molecule) is 6.9% of the run, about
11% of the task.

Reading: copies of the reactants. `chemical_reaction_run_reactants` (`wrapper/src/chem_reactions.cpp`) copies every
reactant before each run, because RDKit clears the reactants' atom bookmarks and the crate promises not to change
them; Python passes them as they are. And `run_reactants(&[Mol])` takes a slice of molecules, so the benchmark has
to clone two molecules it only borrows to run the two-reactant coupling. That is 6 copies of each molecule, and 2
of the amine, for its 5 reactions, none of which Python makes; allocation and destruction lead the flat profile.
The copy row is the size of the gap (11%), but it also holds copies both sides make (RDKit's SMILES writer copies
its molecule), and the reactant copies were not measured apart.

### svg

Rust 5.70 to 5.82 s; Python 5.19 to 5.26 s, in both passes.

Flat: `RDDepict::EmbeddedFrag::findCollisions` 16.1%, a `std::map` lookup in the depictor 15.2%, `FloydWarshall`
3.2%, `cfree` 2.9%. Of the task: `RDDepict::compute2DCoords` 63.2% (both sides do it). The wrapper's own rows, of
the whole run: `check_font` 2.5%, `checked_layout` 1.3%, `check_layout` 0.6%, `label_pieces` 0.5%.

Reading: the wrapper's checks before a drawing (`wrapper/src/draw_checks.cpp`: the font, and a layout pass that
measures the labels). The four rows are at most 4.8% of the run (some may be counted inside others), about 7% of
the task, against a 9% gap.

### qed

Rust 14.86, 15.04, 15.04 s, then 15.29, 16.03, 15.52 s; Python 13.89, 13.92, 13.90 s, then 14.21, 13.95, 13.93 s.

Flat: `VF2SubState` 15.7%, `Queries::EqualityQuery::Match` 5.3%, `atomCompat` 3.7%, `cfree` 3.4%,
`Queries::AndQuery::Match` 3.0%. With callees, of the run: `SubstructMatch` 43.6%, `calcCrippenDescriptors` 18.0%,
`MolOps::removeHs` 17.0%. The crate's own rows are all under 1% (`substruct_params_to_data` 0.7%,
`check_bond_end_points` 0.3%, `SubstructMatchParameters::to_ffi` 0.2%).

Reading: not found. The port makes the calls Python's `QED.properties` makes, and nothing of the crate's stands out
in the profile. Against the crate at `dev` ac27dd8 the same task was level (14.57 s against 14.43 s), so the gap
may have come with the changes to substructure matching between ac27dd8 and ed85120 (4e99fe3 shares the Ctrl-C lock
between matches), or be load on the machine; the two builds were not timed side by side.

### molblock_read, sdf_read

`molblock_read`: Rust 0.80 to 0.81 s, then 0.90 s; Python 0.78 s, then 0.81 s.
`sdf_read`: Rust 1.74 to 1.89 s, then 1.76 to 1.94 s; Python 1.67 to 1.69 s, then 1.75 to 1.79 s.

`molblock` and `sdf`, flat: `findCollisions` 23.6% and 18.8%, the depictor's `std::map` lookup 23.2% and 15.4%,
`FloydWarshall` 4.4% and 3.2% (both tasks compute 2D coordinates first, outside the timed read). The reads with
callees, of the run: `rdkit_cxx::mol_from_mol_block` 3.3%, `rdkit_cxx::sd_mol_supplier_next` 7.7%; inside them the
crate's `InputScanner::feed` is 0.4% and 0.5%.

Reading: the wrapper scans the text before RDKit's parser sees it (`InputScanner`), about a tenth of the mol-block
read and less of the SD read by these rows. The gap is no larger than the spread between repeats for `sdf_read`.

### fp_torsion

Rust 0.68 to 0.73 s; Python 0.64 to 0.66 s, in both passes: about 4 microseconds a molecule on a call that takes 64.

Its profile is the `fps` one above, which does not separate it. Reading: not found; a fixed cost per call (the
wrapper's checks before a fingerprint and the cache clearing after it) is the likely kind.

### murcko

Rust 19.9, 20.5, 23.2 s, then 19.6, 20.5, 22.5 s; Python 19.3, 19.5, 20.7 s, then 19.1, 19.6, 20.2 s.

Flat: `FloydWarshall` 44.3%, an unnamed glibc allocator function 6.6%, `cfree` 2.9%. Of the task:
`rdkit_cxx::murcko_decompose` 57.2%, nearly all of it RDKit's `MurckoDecompose` (`getDistanceMat` 50.7%);
`ROMol::~ROMol` 37.1%; `MolToSmiles` 11.6%; the crate's `check_bond_end_points` 1.0% of the run.

Reading: not established. The distance matrix is computed on every call on both sides (Python's repeats would
otherwise be about twice as fast). Python leaves it on the molecule (2.2 GB more peak memory); the crate frees it
after each call, and the allocator's share may be that. Both sides slow down from repeat to repeat.

### bad

Rust 0.84 to 0.87 s, then 0.79 s; Python 0.77 to 0.78 s in both passes.

Flat: `cfree` 6.3%, `Chirality::iterateCIPRanks` 4.0%, `malloc` 3.8%, `ROMol::getAtomWithIdx` 2.9%. The task is 1%
of its process's samples, so its profile is the startup parse's; the crate's `encode_current_exception` (building
the `Err`) is 0.9%.

Reading: the first pass's 9% did not repeat (2% in the second), on a task of 0.8 s.

## After the crate's fixes

The crate's commits after `dev` 55d963e change the causes found above; the harness gives `fps` and `descriptors`
new copies of their molecules for each repeat. Same env (`rdkit0903`), machine, and lock, Linux x86-64. "Before" is
the bench built at 55d963e, timed in the same session; "after" lists the best of 3 of each later pass (up to four:
three with every fix, one without the scanner's). The machine was shared and the spread between passes is wide:
`reactions` gave 5.06, 5.12, 5.78, and 6.55 s in four passes, each pass's three repeats within 8% of each other.

| Task | Cause | Change | Python, s | Rust before, s | Rust after, s | Identical |
|---|---|---|---|---|---|---|
| `pickle_write` | messages built for every check; the pickle copied a byte at a time into a `rust::Vec` | messages built on failure; the pickle returned as a `std::string` and copied once | 1.35-1.51 | 1.65 | 1.24-1.33 | yes |
| `reactions` | a copy of every reactant before each run | a copy only of a reactant with atom bookmarks, which `run_Reactants` clears | 4.88-5.25 | 5.43 | 5.06, 5.12 (5.78, 6.55) | yes |
| `svg` | `check_font` measured the font at every drawing | each built-in font measured once per size | 5.20-5.33 | 5.71 | 5.36-5.50 | yes |
| `molblock_read` | `InputScanner::feed` checks every byte | the rest of a line that is not V3000 taken in one step | 0.78-0.81 | 0.81 | 0.80-0.86 | yes |
| `fp_atompair` | Python's repeats read the cached distance matrix | new copies for each repeat, both sides | 1.52-1.53 | 1.55 | 1.56-1.61 | yes |
| `fp_atompair_count` | the same | the same | 1.49-1.51 | 1.80 | 1.70-1.78 | yes |
| `descriptors` | the same, and the descriptor caches | the same | 21.5-21.7 | 18.8 | 19.1 (21.7) | yes |
| `bad` | `CCO \|SgD:2:pKa\|`: RDKit's precondition passed on as `Error::Runtime` | an invariant from `CXSmilesOps.cpp` rethrown as a parse error, in every CXSMILES reader | 0.78 | 0.84 (at ed85120) | 0.82 | all 20,345 lines now |

Side by side, alternating under the lock, the variation between passes goes away:

- `reactions`, 3 rounds (best of 3 each): the bench at 55d963e 5.54 to 5.56 s; with the fixes 5.11 to 5.22 s, one
  round 5.29 s; Python 4.91 to 4.98 s. About 7% faster; Rust is 4% to 5% behind. The rest of the profile's copies are the bench's
  own (`run_reactants` takes `&[Mol]`, so the coupling clones the molecules it borrows, 1% of the run) and the
  products' destruction, which both sides do.
- `molblock_read`, 4 rounds: without the scanner's change 0.833 to 0.859 s, with it 0.806 to 0.841 s, about 3%;
  `InputScanner::feed` drops out of the profile (0.2% to 0.3% of the run before). Python was 0.78 to 0.81 s in the
  passes above, so the two sides are within the spread.
- `svg`: the probe layout `check_layout` builds before a drawing (a full `DrawMol` layout, as RDKit's) is kept: it
  is how the wrapper checks a drawing before RDKit makes it, and a cheaper one would copy RDKit's drawing
  internals. The remaining rows of the wrapper's are `checked_layout` 0.22% and `label_pieces` 0.28% of the run;
  `formatDouble`'s `boost::format` rows are RDKit's SVG output, inlined into the bench.
- `descriptors`: on the Rust side copies time the same as the molecules parsed at startup (`calc_mol_descriptors` on
  5,000 of them, 19.9 to 20.3 s either way, in one process), so the 21.7 s pass is the machine. On the first repeat
  both sides compute everything and Rust is about 1.13x faster, as before.
- `fp_atompair_count` is still 13% to 15% behind with new copies on both sides; its cause was not looked for.

## Not checked

- One shared machine, one platform: one full pass and a second pass of 15 tasks. A gap under 5% here is
  not evidence either way.
- Threads: every task is single-threaded.
- The long strings that gave no result in 120 s were not run to their end against this build, and which RDKit
  function recurses in the stack overflows was not looked up.
- The ChEMBL files were chosen with RDKit 2026.09.1. An earlier, smaller run of these tasks on 2026.09.1 (ZINC and
  ChEMBL, before the rebase onto the 2026.09.3 pin) agreed in the same way, with the same one line of `bad`; it was
  not repeated after the rebase.
- Drawing is compared as SVG text only; InChI with default options only; FMCS with default parameters and a 60 s
  timeout; the canonical tautomer on 200 molecules.
- The causes above marked "not found" or "not established", and the fixes suggested for `pickle_write`.
