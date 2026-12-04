//! Rust side of the wide comparison. Mirrors tasks_wide.py task for task.

use rdkit_cxx::chem::all_chem::get_conformer_rms_matrix;
use rdkit_cxx::chem::draw::rd_mol_draw_2d::MolDraw2DSVG;
use rdkit_cxx::chem::enumerate_stereoisomers::{
    StereoEnumerationOptions, enumerate_stereoisomers_with_options,
};
use rdkit_cxx::chem::inchi::{inchi_to_inchi_key, mol_to_inchi};
use rdkit_cxx::chem::mol_standardize::rd_mol_standardize::{
    Uncharger, canonical_tautomer, cleanup, fragment_parent,
};
use rdkit_cxx::chem::rd_chem_reactions::{ChemicalReaction, reaction_from_smarts};
use rdkit_cxx::chem::rd_cip_labeler::assign_cip_labels;
use rdkit_cxx::chem::rd_depictor::compute_2d_coords;
use rdkit_cxx::chem::rd_dist_geom::{embed_multiple_confs_with_params, etkdg_v3};
use rdkit_cxx::chem::rd_fingerprint_generator::{
    get_atom_pair_generator, get_rdkit_fp_generator, get_topological_torsion_generator,
};
use rdkit_cxx::chem::rd_fmcs::{MCSParameters, find_mcs_with_params};
use rdkit_cxx::chem::rd_mol_align::{
    BestAlignmentParams, align_mol_conformers, get_best_rms_with_params,
};
use rdkit_cxx::chem::rd_mol_descriptors::get_maccs_keys_fingerprint;
use rdkit_cxx::chem::rd_mol_hash::{HashFunction, mol_hash};
use rdkit_cxx::chem::rd_substruct_library::{
    CountMatchesParams, GetMatchesParams, MolHolder, PatternHolder, SubstructLibrary,
};
use rdkit_cxx::chem::rdchem::Mol;
use rdkit_cxx::chem::rdmolfiles::{
    SDMolSupplier, SDWriter, mol_from_mol_block, mol_from_smarts, mol_from_smiles,
    mol_to_mol_block, mol_to_smiles,
};
use rdkit_cxx::chem::rdmolops::{add_hs, pattern_fingerprint, remove_hs};
use rdkit_cxx::chem::{FindMolChiralCentersParams, find_mol_chiral_centers_with_params};
use rdkit_cxx::data_structs::{ExplicitBitVect, bulk_dice_similarity, bulk_tanimoto_similarity};
use rdkit_cxx::{Error, Result};

use crate::{Bench, fmt, morgan, save};

const SEP: char = '\x1e';
const REACTIONS: [&str; 4] = [
    "[C:1](=[O:2])[NX3:3]>>[C:1](=[O:2])O.[N:3]",
    "[C:1](=[O:2])[OX2:3][#6:4]>>[C:1](=[O:2])O.[O:3][#6:4]",
    "[#6:1][N+:2](=O)[O-]>>[#6:1][NH2+0:2]",
    "[c:1][Cl,Br,I]>>[c:1]B(O)O",
];
const COUPLING: &str = "[C:1](=[O:2])[OX2H1].[NX3;H2:3][CX4:4]>>[C:1](=[O:2])[N:3][C:4]";
const QUERIES: [&str; 12] = [
    "[OX2H]",
    "c1ccccc1",
    "C(=O)N",
    "[NX3;H2,H1;!$(NC=O)]",
    "[#6][CX3](=O)[OX2H0][#6]",
    "[F,Cl,Br,I]",
    "c1ccncc1",
    "[S](=O)(=O)N",
    "c1ccc2[nH]ccc2c1",
    "O=C1CCCN1",
    "[C@H](N)C(=O)O",
    "C1CCCCCCCCCCC1",
];
const HASHES: [HashFunction; 19] = [
    HashFunction::AnonymousGraph,
    HashFunction::ElementGraph,
    HashFunction::CanonicalSmiles,
    HashFunction::MurckoScaffold,
    HashFunction::ExtendedMurcko,
    HashFunction::MolFormula,
    HashFunction::AtomBondCounts,
    HashFunction::DegreeVector,
    HashFunction::Mesomer,
    HashFunction::HetAtomTautomer,
    HashFunction::HetAtomProtomer,
    HashFunction::RedoxPair,
    HashFunction::Regioisomer,
    HashFunction::NetCharge,
    HashFunction::SmallWorldIndexBr,
    HashFunction::SmallWorldIndexBrl,
    HashFunction::ArthorSubstructureOrder,
    HashFunction::HetAtomTautomerv2,
    HashFunction::HetAtomProtomerv2,
];

/// Resident memory of this process, in kB.
pub fn rss_kb() -> String {
    let status = std::fs::read_to_string("/proc/self/status").unwrap();
    let line = status.lines().find(|l| l.starts_with("VmRSS")).unwrap();
    line.split_whitespace().nth(1).unwrap().to_string()
}

fn kind(e: &Error) -> &'static str {
    match e {
        Error::Parse { .. } => "Parse",
        Error::AtomValence { .. } => "AtomValence",
        Error::AtomKekulize { .. } => "AtomKekulize",
        Error::Kekulize { .. } => "Kekulize",
        Error::MolSanitize { .. } => "MolSanitize",
        Error::Index { .. } => "Index",
        Error::Key { .. } => "Key",
        Error::Value { .. } => "Value",
        Error::Runtime { .. } => "Runtime",
        Error::Os { .. } => "Os",
        _ => "Other",
    }
}

/// The value, or the kind of error in its place.
fn line(result: Result<String>) -> String {
    result.unwrap_or_else(|e| format!("ERR {}", kind(&e)))
}

fn smi(mol: Result<Mol>) -> String {
    line(mol.and_then(|m| mol_to_smiles(&m)))
}

fn escape(text: &str) -> String {
    text.replace('\\', "\\\\").replace('\n', "\\n").replace('\r', "\\r")
}

fn fbits(values: &[f64]) -> String {
    fmt(values.iter().map(|v| format!("{:016x}", v.to_bits())))
}

fn first(mols: &[Mol], n: usize) -> &[Mol] {
    &mols[..n.min(mols.len())]
}

fn parse_bad(s: &str) -> String {
    match mol_from_smiles(s) {
        Ok(m) => format!("ok {} {}", m.get_num_atoms(), line(mol_to_smiles(&m))),
        Err(Error::AtomValence { atom_idx, .. }) => format!("ERR AtomValence {atom_idx}"),
        Err(Error::AtomKekulize { atom_idx, .. }) => format!("ERR AtomKekulize {atom_idx}"),
        Err(Error::Kekulize { atom_indices, .. }) => {
            format!("ERR Kekulize {}", fmt(atom_indices))
        }
        Err(e) => format!("ERR {}", kind(&e)),
    }
}

fn products(sets: Vec<Vec<Mol>>) -> Result<String> {
    let sets = sets
        .iter()
        .map(|ps| Ok(ps.iter().map(mol_to_smiles).collect::<Result<Vec<_>>>()?.join(".")))
        .collect::<Result<Vec<_>>>()?;
    Ok(sets.join("|"))
}

fn react(
    reactions: &mut [ChemicalReaction],
    coupling: &mut ChemicalReaction,
    amine: &Mol,
    m: &Mol,
) -> Result<String> {
    let mut out = Vec::new();
    for rxn in reactions.iter_mut() {
        out.push(products(rxn.run_reactants(std::slice::from_ref(m))?)?);
    }
    out.push(products(coupling.run_reactants(&[m.clone(), amine.clone()])?)?);
    Ok(out.join(" ; "))
}

fn mcs(text: &str) -> Result<String> {
    let mols = text.split(' ').map(mol_from_smiles).collect::<Result<Vec<_>>>()?;
    let params = MCSParameters { timeout: 60, ..MCSParameters::default() };
    let r = find_mcs_with_params(&mols, &params)?;
    Ok(format!("{} {} {} {}", r.num_atoms(), r.num_bonds(), r.canceled(), r.smarts_string()))
}

fn inchi(m: &Mol) -> Result<String> {
    let text = mol_to_inchi(m)?;
    let key = inchi_to_inchi_key(&text).unwrap_or("None".to_string());
    Ok(format!("{text} {key}"))
}

fn svg(m: &Mol) -> Result<String> {
    let mut d = MolDraw2DSVG::new(300, 300)?;
    d.draw_molecule(m)?;
    d.finish_drawing();
    Ok(escape(&d.get_drawing_text()?))
}

fn isomers(m: &Mol) -> Result<String> {
    let options = StereoEnumerationOptions { max_isomers: 16, ..Default::default() };
    let all = enumerate_stereoisomers_with_options(m, &options)?
        .map(|i| mol_to_smiles(&i?))
        .collect::<Result<Vec<_>>>()?;
    Ok(all.join(" "))
}

fn cip_labels(m: &Mol) -> String {
    let atoms = m
        .get_atoms()
        .filter(|a| a.has_prop("_CIPCode"))
        .map(|a| format!("a{}:{}", a.get_idx(), a.get_prop("_CIPCode").unwrap()));
    let bonds = m
        .get_bonds()
        .filter(|b| b.has_prop("_CIPCode"))
        .map(|b| format!("b{}:{}", b.get_idx(), b.get_prop("_CIPCode").unwrap()));
    fmt(atoms.chain(bonds))
}

fn hashes(m: &Mol) -> Result<String> {
    Ok(HASHES.iter().map(|&f| mol_hash(m, f)).collect::<Result<Vec<_>>>()?.join("\t"))
}

/// The sum of the doubles' bit patterns modulo 2**64: equal only for identical lists, in practice.
fn bits_sum(values: &[f64]) -> u64 {
    values.iter().fold(0, |sum, v| sum.wrapping_add(v.to_bits()))
}

fn max(values: &[f64]) -> f64 {
    values.iter().copied().fold(f64::MIN, f64::max)
}

/// A hundred hydrogen-free molecules of at most 25 atoms with up to 6 ETKDG conformers each.
fn conformers(mols: &[Mol]) -> Vec<Mol> {
    let mut out = Vec::new();
    for m in mols {
        if m.get_num_atoms() > 25 || out.len() == 100 {
            continue;
        }
        let mut mol = add_hs(m).unwrap();
        let mut params = etkdg_v3();
        params.random_seed = 42;
        if embed_multiple_confs_with_params(&mut mol, 6, &mut params).unwrap().len() > 1 {
            out.push(remove_hs(&mol).unwrap());
        }
    }
    out
}

/// The calls take microseconds: enough passes over the molecules to time them.
fn repeat(passes: usize, mols: &mut [Mol], f: impl Fn(&mut Mol) -> Vec<f64>) -> Vec<Vec<f64>> {
    let mut last = Vec::new();
    for _ in 0..passes {
        last = mols.iter_mut().map(&f).collect();
    }
    last
}

fn best_rms(m: &Mol) -> Vec<f64> {
    let mut probe = m.clone();
    let ids: Vec<i32> = m.get_conformers().map(|c| c.get_id() as i32).collect();
    ids.iter()
        .map(|&prb_cid| {
            let params = BestAlignmentParams { prb_cid, ref_cid: 0, ..Default::default() };
            get_best_rms_with_params(&mut probe, m, &params).unwrap()
        })
        .collect()
}

pub fn run(bench: &mut Bench, mols: &[Mol]) {
    if bench.wants("bad") {
        let text = std::fs::read_to_string("data/bad.txt").unwrap();
        let bad: Vec<&str> = text.split(SEP).collect();
        let out =
            bench.timed("bad", bad.len(), || bad.iter().map(|s| parse_bad(s)).collect::<Vec<_>>());
        save("bad", &out);
    }

    if let Some(index) = bench.only.as_deref().and_then(|o| o.strip_prefix("bad_long_")) {
        let text = std::fs::read_to_string("data/bad_long.txt").unwrap();
        let s = text.split(SEP).nth(index.parse().unwrap()).unwrap();
        let out = match mol_from_smiles(s) {
            Ok(m) => {
                eprintln!("bad_long_{index} parsed");
                format!("ok {} {}", m.get_num_atoms(), mol_to_smiles(&m).unwrap().len())
            }
            Err(_) => parse_bad(s),
        };
        save(&format!("bad_long_{index}"), &[out]);
    }

    if bench.wants("std_cleanup") {
        let subset = first(mols, 5_000);
        let out = bench.timed("std_cleanup", subset.len(), || {
            subset.iter().map(|m| smi(cleanup(m))).collect::<Vec<_>>()
        });
        save("std_cleanup", &out);
    }

    if bench.wants("std_tautomer") {
        let subset = first(mols, 200);
        let out = bench.timed("std_tautomer", subset.len(), || {
            subset.iter().map(|m| smi(canonical_tautomer(m))).collect::<Vec<_>>()
        });
        save("std_tautomer", &out);
    }

    if bench.wants("std_uncharge") {
        let subset = first(mols, 50_000);
        let uncharger = Uncharger::default();
        let out = bench.timed("std_uncharge", subset.len(), || {
            subset.iter().map(|m| smi(uncharger.uncharge(m))).collect::<Vec<_>>()
        });
        save("std_uncharge", &out);
    }

    if bench.wants("std_parent") {
        let subset = first(mols, 5_000);
        let out = bench.timed("std_parent", subset.len(), || {
            subset.iter().map(|m| smi(fragment_parent(m))).collect::<Vec<_>>()
        });
        save("std_parent", &out);
    }

    if bench.wants("reactions") {
        let subset = first(mols, 10_000);
        let mut reactions: Vec<ChemicalReaction> =
            REACTIONS.iter().map(|s| reaction_from_smarts(s).unwrap()).collect();
        let mut coupling = reaction_from_smarts(COUPLING).unwrap();
        let amine = mol_from_smiles("CN").unwrap();
        let out = bench.timed("reactions", subset.len(), || {
            subset
                .iter()
                .map(|m| line(react(&mut reactions, &mut coupling, &amine, m)))
                .collect::<Vec<_>>()
        });
        save("reactions", &out);
    }

    if bench.wants("fmcs") {
        let text = std::fs::read_to_string("data/fmcs_sets.txt").unwrap();
        let sets: Vec<&str> = text.lines().take(60).collect();
        let out =
            bench.timed("fmcs", sets.len(), || sets.iter().map(|s| line(mcs(s))).collect::<Vec<_>>());
        save("fmcs", &out);
    }

    if bench.wants("substruct_lib") {
        let subset = first(mols, 30_000);
        let lib = bench.timed("ssl_build", subset.len(), || {
            let mut lib = SubstructLibrary::new(
                MolHolder::default().into(),
                Some(PatternHolder::default().into()),
                None,
            );
            for m in subset {
                lib.add_mol(m).unwrap();
            }
            lib
        });
        let queries: Vec<Mol> = QUERIES.iter().map(|q| mol_from_smarts(q).unwrap()).collect();
        let count = CountMatchesParams { num_threads: 1, ..Default::default() };
        let get = GetMatchesParams {
            num_threads: 1,
            max_results: subset.len() as i32,
            ..Default::default()
        };
        let hits = bench.timed("ssl_search", subset.len(), || {
            queries
                .iter()
                .map(|q| {
                    let n = lib.count_matches_with_params(q, &count).unwrap();
                    (n, lib.get_matches_with_params(q, &get).unwrap())
                })
                .collect::<Vec<_>>()
        });
        let out: Vec<String> = hits
            .iter()
            .map(|(n, ids)| {
                let sum: u64 = ids.iter().map(|&i| u64::from(i)).sum();
                format!("{n} {sum} {}", fmt(ids.iter().take(50)))
            })
            .collect();
        save("substruct_lib", &out);
    }

    if bench.wants("molblock") {
        let mut subset = first(mols, 5_000).to_vec();
        bench.timed("depict", subset.len(), || {
            for m in subset.iter_mut() {
                compute_2d_coords(m).unwrap();
            }
        });
        let blocks = bench.timed("molblock_write", subset.len(), || {
            subset.iter().map(|m| line(mol_to_mol_block(m))).collect::<Vec<_>>()
        });
        let back = bench.timed("molblock_read", subset.len(), || {
            blocks.iter().map(|b| smi(mol_from_mol_block(b))).collect::<Vec<_>>()
        });
        let out: Vec<String> =
            blocks.iter().zip(&back).map(|(b, s)| format!("{}\t{s}", escape(b))).collect();
        save("molblock", &out);
    }

    if bench.wants("sdf") {
        let mut subset = first(mols, 10_000).to_vec();
        for (i, m) in subset.iter_mut().enumerate() {
            compute_2d_coords(m).unwrap();
            m.set_prop("idx", &i.to_string());
        }
        bench.timed("sdf_write", subset.len(), || {
            let mut writer = SDWriter::new("out/rust/sdf_file.txt").unwrap();
            for m in &subset {
                writer.write(m).unwrap();
            }
            writer.close().unwrap();
        });
        let out = bench.timed("sdf_read", subset.len(), || {
            let mut supplier = SDMolSupplier::new("out/rust/sdf_file.txt").unwrap();
            supplier
                .mols()
                .map(|m| match m {
                    Ok(m) => format!("{} {}", line(mol_to_smiles(&m)), m.get_prop("idx").unwrap()),
                    Err(_) => "None".to_string(),
                })
                .collect::<Vec<_>>()
        });
        save("sdf", &out);
    }

    if bench.wants("inchi") {
        let subset = first(mols, 10_000);
        let out = bench.timed("inchi", subset.len(), || {
            subset.iter().map(|m| line(inchi(m))).collect::<Vec<_>>()
        });
        save("inchi", &out);
    }

    if bench.wants("svg") {
        let subset = first(mols, 3_000);
        let out = bench
            .timed("svg", subset.len(), || subset.iter().map(|m| line(svg(m))).collect::<Vec<_>>());
        save("svg", &out);
    }

    if bench.wants("fps") {
        let subset = first(mols, 10_000);
        let rdk = get_rdkit_fp_generator();
        let pairs = get_atom_pair_generator();
        let torsions = get_topological_torsion_generator();
        let kinds: [(&str, &dyn Fn(&Mol) -> Result<ExplicitBitVect>); 5] = [
            ("fp_rdkit", &|m| rdk.get_fingerprint(m)),
            ("fp_atompair", &|m| pairs.get_fingerprint(m)),
            ("fp_torsion", &|m| torsions.get_fingerprint(m)),
            ("fp_pattern", &|m| pattern_fingerprint(m)),
            ("fp_maccs", &|m| get_maccs_keys_fingerprint(m)),
        ];
        for (name, fingerprint) in kinds {
            let fps = bench.timed(name, subset.len(), || {
                subset.iter().map(|m| fingerprint(m).unwrap()).collect::<Vec<_>>()
            });
            save(name, &fps.iter().map(|fp| fmt(fp.get_on_bits())).collect::<Vec<_>>());
        }
        let counts = bench.timed("fp_atompair_count", subset.len(), || {
            subset
                .iter()
                .map(|m| pairs.get_sparse_count_fingerprint(m).unwrap())
                .collect::<Vec<_>>()
        });
        let out: Vec<String> = counts
            .iter()
            .map(|fp| fmt(fp.get_nonzero_elements().iter().map(|(k, v)| format!("{k}:{v}"))))
            .collect();
        save("fp_atompair_count", &out);
    }

    if bench.wants("bulk_sim") {
        let generator = morgan();
        let fps: Vec<ExplicitBitVect> =
            first(mols, 20_000).iter().map(|m| generator.get_fingerprint(m).unwrap()).collect();
        let queries = &fps[..500.min(fps.len())];
        let sims = bench.timed("bulk_sim", queries.len() * fps.len(), || {
            queries
                .iter()
                .map(|q| {
                    let tanimoto = bulk_tanimoto_similarity(q, &fps[..]).unwrap();
                    (tanimoto, bulk_dice_similarity(q, &fps[..]).unwrap())
                })
                .collect::<Vec<_>>()
        });
        let out: Vec<String> = sims
            .iter()
            .map(|(t, d)| {
                format!("{} {} {}", bits_sum(t), bits_sum(d), fbits(&[max(t), max(d)]))
            })
            .collect();
        save("bulk_sim", &out);
    }

    if bench.wants("stereo_enum") {
        let subset = first(mols, 10_000);
        let out = bench.timed("stereo_enum", subset.len(), || {
            subset.iter().map(|m| line(isomers(m))).collect::<Vec<_>>()
        });
        save("stereo_enum", &out);
    }

    if bench.wants("cip") {
        let mut subset = first(mols, 20_000).to_vec();
        let status = bench.timed("cip", subset.len(), || {
            subset.iter_mut().map(assign_cip_labels).collect::<Vec<_>>()
        });
        let out: Vec<String> = status
            .iter()
            .zip(&subset)
            .map(|(s, m)| match s {
                Ok(()) => cip_labels(m),
                Err(e) => format!("ERR {}", kind(e)),
            })
            .collect();
        save("cip", &out);
        let params = FindMolChiralCentersParams { include_unassigned: true, ..Default::default() };
        let out = bench.timed("chiral_centers", subset.len(), || {
            subset
                .iter_mut()
                .map(|m| {
                    let centers = find_mol_chiral_centers_with_params(m, &params);
                    line(centers.map(|c| fmt(c.iter().map(|(i, code)| format!("{i}:{code}")))))
                })
                .collect::<Vec<_>>()
        });
        save("chiral_centers", &out);
    }

    if bench.wants("hs") {
        let subset = first(mols, 50_000);
        let with_hs = bench.timed("add_hs", subset.len(), || {
            subset.iter().map(|m| add_hs(m).unwrap()).collect::<Vec<_>>()
        });
        let without = bench.timed("remove_hs", subset.len(), || {
            with_hs.iter().map(|m| remove_hs(m).unwrap()).collect::<Vec<_>>()
        });
        let out: Vec<String> = with_hs
            .iter()
            .zip(&without)
            .map(|(h, m)| format!("{} {}", h.get_num_atoms(), line(mol_to_smiles(m))))
            .collect();
        save("hs", &out);
    }

    if bench.wants("molhash") {
        let subset = first(mols, 3_000);
        let out = bench.timed("molhash", subset.len(), || {
            subset.iter().map(|m| line(hashes(m))).collect::<Vec<_>>()
        });
        save("molhash", &out);
    }

    if bench.wants("pickle") {
        let pickles = bench.timed("pickle_write", mols.len(), || {
            mols.iter().map(|m| m.to_binary()).collect::<Vec<_>>()
        });
        let back = bench.timed("pickle_read", mols.len(), || {
            // SAFETY: RDKit wrote these pickles a moment ago.
            pickles.iter().map(|p| unsafe { Mol::from_pkl_string(p) }.unwrap()).collect::<Vec<_>>()
        });
        let out: Vec<String> = pickles
            .iter()
            .zip(&back)
            .map(|(p, m)| {
                let sum = p
                    .iter()
                    .zip(1u64..)
                    .fold(0u64, |sum, (&b, i)| sum.wrapping_add(u64::from(b) * i));
                format!("{} {sum} {}", p.len(), line(mol_to_smiles(m)))
            })
            .collect();
        save("pickle", &out);
    }

    if bench.wants("align") {
        let mut confs = conformers(first(mols, 5_000));
        let n = confs.len();
        let rms = bench.timed("align_confs", 3000 * n, || {
            repeat(3000, &mut confs, |m| align_mol_conformers(m).unwrap())
        });
        let matrix = bench.timed("rms_matrix", 300 * n, || {
            repeat(300, &mut confs, |m| get_conformer_rms_matrix(m).unwrap())
        });
        let best = bench.timed("best_rms", 100 * n, || repeat(100, &mut confs, |m| best_rms(m)));
        let out: Vec<String> = (0..n)
            .map(|i| format!("{} ; {} ; {}", fbits(&rms[i]), fbits(&matrix[i]), fbits(&best[i])))
            .collect();
        save("align", &out);
    }
}
