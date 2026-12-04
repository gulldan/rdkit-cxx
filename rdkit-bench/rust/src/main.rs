//! Rust side of the rdkit-cxx vs Python RDKit benchmark. Mirrors bench_py.py task for task.

mod ports;
mod wide;

use std::time::Instant;

use rdkit_cxx::chem::brics::brics_decompose;
use rdkit_cxx::chem::descriptors::{calc_mol_descriptors, desc_list};
use rdkit_cxx::chem::qed::qed;
use rdkit_cxx::chem::rd_dist_geom::{
    embed_molecule_with_params, embed_multiple_confs_with_params, etkdg_v3,
};
use rdkit_cxx::chem::rd_fingerprint_generator::{
    FingerprintGenerator64, GetMorganGeneratorParams, get_morgan_generator_with_params,
};
use rdkit_cxx::chem::rd_force_field_helpers::mmff_optimize_molecule;
use rdkit_cxx::chem::rdchem::Mol;
use rdkit_cxx::chem::rdmolfiles::{mol_from_smarts, mol_from_smiles, mol_to_smiles};
use rdkit_cxx::chem::rdmolops::add_hs;
use rdkit_cxx::chem::scaffolds::murcko_scaffold::murcko_scaffold_smiles_mol;
use rdkit_cxx::data_structs::{ExplicitBitVect, bulk_tanimoto_similarity};
use rdkit_cxx::ml::cluster::butina::cluster_data_flat;

const PATTERNS: [&str; 8] = [
    "[OX2H]",
    "c1ccccc1",
    "C(=O)N",
    "[NX3;H2,H1;!$(NC=O)]",
    "[#6][CX3](=O)[OX2H0][#6]",
    "[F,Cl,Br,I]",
    "c1ccncc1",
    "[S](=O)(=O)N",
];
const REPS: usize = 3;

struct Bench {
    only: Option<String>,
    times: Vec<String>,
}

impl Bench {
    fn wants(&self, task: &str) -> bool {
        self.only.as_deref().is_none_or(|o| o == task)
    }

    /// Runs `f` REPS times, records each wall time, returns the last result.
    fn timed<T>(&mut self, name: &str, n: usize, mut f: impl FnMut() -> T) -> T {
        self.timed_on(name, n, || (), |()| f())
    }

    /// As `timed`, each run on new copies of `mols`, made before its clock starts, as `timed(..., fresh=...)` in
    /// bench_py.py: Python's RDKit reads back the distance matrix and descriptor values it cached on a molecule in
    /// the last run, which the crate clears after every call (CONVENTIONS.md U6, U8).
    fn timed_fresh<T>(&mut self, name: &str, mols: &[Mol], mut f: impl FnMut(&[Mol]) -> T) -> T {
        self.timed_on(name, mols.len(), || mols.to_vec(), |copies| f(&copies))
    }

    /// Runs `f` on what `setup` makes, REPS times, timing `f` alone.
    fn timed_on<S, T>(&mut self, name: &str, n: usize, mut setup: impl FnMut() -> S, mut f: impl FnMut(S) -> T) -> T {
        let mut last = None;
        for rep in 0..REPS {
            let input = setup();
            let start = Instant::now();
            let value = f(input);
            let secs = start.elapsed().as_secs_f64();
            eprintln!("{name} rep{rep} n={n} {secs:.4}s");
            self.times.push(format!("{name}\t{rep}\t{secs:.6}\t{n}"));
            last = Some(value);
        }
        last.unwrap()
    }
}

fn save(task: &str, lines: &[String]) {
    std::fs::write(format!("out/rust/{task}.txt"), lines.join("\n") + "\n").unwrap();
}

fn morgan() -> FingerprintGenerator64 {
    get_morgan_generator_with_params(&GetMorganGeneratorParams {
        radius: 2,
        fp_size: 2048,
        ..Default::default()
    })
    .unwrap()
}

fn fmt(values: impl IntoIterator<Item = impl ToString>) -> String {
    values.into_iter().map(|v| v.to_string()).collect::<Vec<_>>().join(" ")
}

fn parse(smiles: &[String]) -> Vec<Mol> {
    smiles.iter().map(|s| mol_from_smiles(s).unwrap()).collect()
}

/// Python's repr of a float: its negative exponents have two digits (5e-05) where Rust's have one.
fn py_repr(v: f64) -> String {
    let text = format!("{v:?}");
    match text.split_once("e-") {
        Some((mantissa, exponent)) if exponent.len() == 1 => format!("{mantissa}e-0{exponent}"),
        _ => text,
    }
}

fn coords(mol: &Mol) -> String {
    let positions = mol.get_conformer().unwrap().get_positions();
    fmt(positions.iter().flat_map(|p| [p.x, p.y, p.z]).map(py_repr))
}

/// Splits `smiles` into `threads` chunks, runs `work` on each in its own thread, sums the results.
fn parallel(smiles: &[String], threads: usize, work: impl Fn(&[String]) -> u64 + Sync) -> u64 {
    let chunk = smiles.len().div_ceil(threads);
    std::thread::scope(|scope| {
        let handles: Vec<_> = smiles.chunks(chunk).map(|c| scope.spawn(|| work(c))).collect();
        handles.into_iter().map(|h| h.join().unwrap()).sum()
    })
}

fn main() {
    // RSS after each of BENCH_LOOPS rounds of the same work: growth from round to round is a leak.
    let loops = std::env::var("BENCH_LOOPS").map_or(1, |v| v.parse().unwrap());
    for _ in 0..loops {
        run();
        if loops > 1 {
            eprintln!("rss_kb {}", wide::rss_kb());
        }
    }
}

fn run() {
    rdkit_cxx::rd_base::disable_log("rdApp.*");
    let mut bench = Bench { only: std::env::args().nth(1), times: Vec::new() };
    std::fs::create_dir_all("out/rust").unwrap();
    let smiles: Vec<String> =
        std::fs::read_to_string("data/smiles.txt").unwrap().lines().map(String::from).collect();
    let mols = parse(&smiles);

    if bench.wants("parse") {
        let out = bench.timed("parse", smiles.len(), || {
            smiles
                .iter()
                .map(|s| mol_to_smiles(&mol_from_smiles(s).unwrap()).unwrap())
                .collect::<Vec<_>>()
        });
        save("parse", &out);
    }

    if bench.wants("morgan") {
        let generator = morgan();
        let fps = bench.timed("morgan", mols.len(), || {
            mols.iter().map(|m| generator.get_fingerprint(m).unwrap()).collect::<Vec<_>>()
        });
        save("morgan", &fps.iter().map(|fp| fmt(fp.get_on_bits())).collect::<Vec<_>>());
    }

    if bench.wants("substruct") {
        let queries: Vec<Mol> = PATTERNS.iter().map(|p| mol_from_smarts(p).unwrap()).collect();
        let out = bench.timed("substruct", mols.len(), || {
            mols.iter()
                .map(|m| fmt(queries.iter().map(|q| m.get_substruct_matches(q).unwrap().len())))
                .collect::<Vec<_>>()
        });
        save("substruct", &out);
    }

    if bench.wants("murcko") {
        let out = bench.timed("murcko", mols.len(), || {
            mols.iter().map(|m| murcko_scaffold_smiles_mol(m).unwrap()).collect::<Vec<_>>()
        });
        save("murcko", &out);
    }

    if bench.wants("qed") {
        let subset = &mols[..20_000];
        let out = bench.timed("qed", subset.len(), || {
            subset.iter().map(|m| format!("{:?}", qed(m).unwrap())).collect::<Vec<_>>()
        });
        save("qed", &out);
    }

    if bench.wants("descriptors") {
        let subset = &mols[..5_000];
        let rows = bench.timed_fresh("descriptors", subset, |mols| {
            mols.iter().map(calc_mol_descriptors).collect::<Vec<_>>()
        });
        let mut out = vec![rows[0].iter().map(|(name, _)| *name).collect::<Vec<_>>().join("\t")];
        out.extend(rows.iter().map(|row| {
            row.iter()
                .map(|(_, v)| v.map_or("None".to_string(), |v| format!("{v:?}")))
                .collect::<Vec<_>>()
                .join("\t")
        }));
        save("descriptors", &out);
    }

    if bench.wants("desc_each") {
        // Each descriptor's share of calc_mol_descriptors: called per molecule in the list's order, as it calls them.
        let subset = &mols[..2_000];
        let list = desc_list();
        let mut secs = vec![0.0; list.len()];
        for m in subset {
            for (i, (_, f)) in list.iter().enumerate() {
                let start = Instant::now();
                let _ = f(m);
                secs[i] += start.elapsed().as_secs_f64();
            }
        }
        let out: Vec<String> = list
            .iter()
            .zip(&secs)
            .map(|((name, _), s)| format!("{name}\t{:.3}", s / subset.len() as f64 * 1e6))
            .collect();
        save("desc_each", &out);
    }

    if bench.wants("brics") {
        let subset = &mols[..5_000];
        let out = bench.timed("brics", subset.len(), || {
            subset.iter().map(|m| fmt(brics_decompose(m).unwrap())).collect::<Vec<_>>()
        });
        save("brics", &out);
    }

    if bench.wants("butina") {
        let n = 4_000;
        let generator = morgan();
        let fps: Vec<ExplicitBitVect> =
            mols[..n].iter().map(|m| generator.get_fingerprint(m).unwrap()).collect();
        let dists = bench.timed("butina_dist", n, || {
            let mut dists = Vec::with_capacity(n * (n - 1) / 2);
            for i in 1..n {
                let sims = bulk_tanimoto_similarity(&fps[i], &fps[..i]).unwrap();
                dists.extend(sims.iter().map(|s| 1.0 - s));
            }
            dists
        });
        let clusters =
            bench.timed("butina_cluster", n, || cluster_data_flat(&dists, n, 0.35).unwrap());
        save("butina", &clusters.iter().map(fmt).collect::<Vec<_>>());
    }

    if bench.wants("embed") {
        let subset = &mols[..300];
        let out = bench.timed("embed", subset.len(), || {
            subset
                .iter()
                .map(|m| {
                    let mut mol = add_hs(m).unwrap();
                    let mut params = etkdg_v3();
                    params.random_seed = 42;
                    if embed_molecule_with_params(&mut mol, &mut params).unwrap() < 0 {
                        return "FAIL".to_string();
                    }
                    let status = mmff_optimize_molecule(&mut mol).unwrap();
                    format!("{status} {}", coords(&mol))
                })
                .collect::<Vec<_>>()
        });
        save("embed", &out);
    }

    for threads in [1, 8] {
        let task = format!("confs_t{threads}");
        if !bench.wants(&task) {
            continue;
        }
        let subset = &mols[..20];
        let out = bench.timed(&task, subset.len(), || {
            subset
                .iter()
                .map(|m| {
                    let mut mol = add_hs(m).unwrap();
                    let mut params = etkdg_v3();
                    params.random_seed = 42;
                    params.num_threads = threads;
                    let ids = embed_multiple_confs_with_params(&mut mol, 32, &mut params).unwrap();
                    ids.len().to_string()
                })
                .collect::<Vec<_>>()
        });
        save(&task, &out);
    }

    let subset = &smiles[..20_000];
    for threads in [1, 4, 8, 16] {
        if !bench.wants("threads") {
            break;
        }
        let mut sums = Vec::new();
        sums.push(bench.timed(&format!("mt_parse_t{threads}"), subset.len(), || {
            parallel(subset, threads, |chunk| {
                chunk.iter().map(|s| u64::from(mol_from_smiles(s).unwrap().get_num_atoms())).sum()
            })
        }));
        sums.push(bench.timed(&format!("mt_morgan_t{threads}"), subset.len(), || {
            parallel(subset, threads, |chunk| {
                let generator = morgan();
                chunk
                    .iter()
                    .map(|s| {
                        let mol = mol_from_smiles(s).unwrap();
                        u64::from(generator.get_fingerprint(&mol).unwrap().get_num_on_bits())
                    })
                    .sum()
            })
        }));
        sums.push(bench.timed(&format!("mt_substruct_t{threads}"), subset.len(), || {
            parallel(subset, threads, |chunk| {
                let queries: Vec<Mol> =
                    PATTERNS.iter().map(|p| mol_from_smarts(p).unwrap()).collect();
                chunk
                    .iter()
                    .map(|s| {
                        let mol = mol_from_smiles(s).unwrap();
                        queries
                            .iter()
                            .map(|q| mol.get_substruct_matches(q).unwrap().len() as u64)
                            .sum::<u64>()
                    })
                    .sum()
            })
        }));
        sums.push(bench.timed(&format!("mt_qed_t{threads}"), subset.len(), || {
            parallel(subset, threads, |chunk| {
                chunk
                    .iter()
                    .map(|s| (qed(&mol_from_smiles(s).unwrap()).unwrap() * 1e6).round() as u64)
                    .sum()
            })
        }));
        save(&format!("mt_t{threads}"), &[fmt(sums)]);
    }

    ports::run(&mut bench, &smiles, &mols);
    wide::run(&mut bench, &mols);

    let suffix = bench.only.as_deref().map_or(String::new(), |o| format!("_{o}"));
    std::fs::write(format!("out/rust/timings{suffix}.tsv"), bench.times.join("\n") + "\n").unwrap();
}
