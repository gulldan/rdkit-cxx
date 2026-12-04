//! Tasks for the modules ported from RDKit's Python. Mirrors tasks_ports.py task for task;
//! tasks_ports.txt gives each task's size.

use std::collections::BTreeSet;

use rdkit_cxx::Result;
use rdkit_cxx::chem::all_chem::{enumerate_library_from_reaction, get_conformer_rms_matrix};
use rdkit_cxx::chem::atom_pairs::sheridan::{
    assign_patty_types, get_bp_fingerprint, get_bt_fingerprint,
};
use rdkit_cxx::chem::brics::{brics_build, brics_decompose};
use rdkit_cxx::chem::descriptors::desc_list;
use rdkit_cxx::chem::draw::similarity_maps::{
    GetMorganFingerprintParams, get_atomic_weights_for_fingerprint,
    get_morgan_fingerprint_with_params,
};
use rdkit_cxx::chem::e_state::fingerprinter::fingerprint_mol;
use rdkit_cxx::chem::e_state::type_atoms;
use rdkit_cxx::chem::enumerate_heterocycles::enumerate_heterocycles_with_depth;
use rdkit_cxx::chem::enumerate_stereoisomers::{enumerate_stereoisomers, get_stereoisomer_count};
use rdkit_cxx::chem::fraggle::fraggle_sim::{
    generate_fraggle_fragmentation, get_fraggle_similarity,
};
use rdkit_cxx::chem::fragment_matcher::FragmentMatcher;
use rdkit_cxx::chem::functional_groups::{build_func_group_hierarchy, create_mol_fingerprint};
use rdkit_cxx::chem::pharm_2d::generate::gen_2d_fingerprint;
use rdkit_cxx::chem::pharm_2d::gobbi_pharm_2d;
use rdkit_cxx::chem::pharm_2d::sig_factory::Signature;
use rdkit_cxx::chem::rd_chem_reactions::reaction_from_smarts;
use rdkit_cxx::chem::rd_dist_geom::{embed_multiple_confs_with_params, etkdg_v3};
use rdkit_cxx::chem::rd_mol_descriptors::get_maccs_keys_fingerprint;
use rdkit_cxx::chem::rdchem::Mol;
use rdkit_cxx::chem::rdmolfiles::{mol_from_smarts, mol_from_smiles, mol_to_smiles};
use rdkit_cxx::chem::rdmolops::{add_hs, remove_stereochemistry};
use rdkit_cxx::chem::recap::{RecapNodes, recap_decompose};
use rdkit_cxx::chem::registration_hash::{get_mol_hash, get_mol_layers};
use rdkit_cxx::chem::salt_remover::SaltRemover;
use rdkit_cxx::chem::satis::satis_types;
use rdkit_cxx::chem::scaffolds::murcko_scaffold::{
    get_scaffold_for_mol, make_scaffold_generic, murcko_scaffold_smiles_with_include_chirality,
};
use rdkit_cxx::chem::torsion_fingerprints::{
    Torsion, calculate_torsion_lists, calculate_torsion_weights, get_tfd_matrix,
};
use rdkit_cxx::ml::descriptors::molecule_descriptors::MolecularDescriptorCalculator;
use rdkit_cxx::ml::scoring::scoring::{
    calc_auc, calc_bedroc, calc_enrichment, calc_rie, calc_roc,
};
use rdkit_cxx::rd_random::Random;

use crate::{Bench, fmt, save};

const SALTS: [&str; 6] = ["", "[Na+]", "Cl", "[K+].[Cl-]", "O=C(O)C(F)(F)F", "Br.Br"];

fn size(task: &str) -> usize {
    include_str!("../../tasks_ports.txt")
        .lines()
        .find_map(|line| line.strip_prefix(task)?.strip_prefix(' ')?.parse().ok())
        .unwrap()
}

/// A float's bits, so that equal text means equal values.
fn bits(v: f64) -> String {
    format!("{:016x}", v.to_bits())
}

fn floats(values: &[f64]) -> String {
    fmt(values.iter().map(|v| bits(*v)))
}

/// One output line per item; an item RDKit rejects is `ERR`, as on the Python side.
fn lines<T>(items: &[T], line: impl Fn(&T) -> Result<String>) -> Vec<String> {
    items.iter().map(|item| line(item).unwrap_or_else(|_| "ERR".to_string())).collect()
}

fn names(nodes: RecapNodes<'_>) -> String {
    fmt(nodes.iter().map(|(smiles, _)| *smiles))
}

fn torsions(list: &[Torsion]) -> String {
    fmt(list.iter().map(|(quartets, max_dev)| {
        let quartets: Vec<String> = quartets.iter().map(|q| fmt(q).replace(' ', "-")).collect();
        format!("{}:{}", quartets.join("/"), bits(*max_dev))
    }))
}

fn smiles_of(mols: impl Iterator<Item = Result<Mol>>) -> Result<String> {
    Ok(fmt(mols.map(|m| mol_to_smiles(&m?)).collect::<Result<Vec<_>>>()?))
}

fn conformers(mols: &[Mol]) -> Vec<Mol> {
    mols.iter()
        .map(|m| {
            let mut mol = add_hs(m).unwrap();
            let mut params = etkdg_v3();
            params.random_seed = 42;
            embed_multiple_confs_with_params(&mut mol, 30, &mut params).unwrap();
            mol
        })
        .collect()
}

/// Rows of (score, active), best score first: the same numbers as tasks_ports.py makes.
fn scores(n: usize) -> Vec<[f64; 2]> {
    let mut state: u64 = 42;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (state >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut rows: Vec<[f64; 2]> = (0..n)
        .map(|_| {
            let score = next();
            let active = next() < score * score * 0.2;
            [score, f64::from(u8::from(active))]
        })
        .collect();
    rows.sort_by(|a, b| b[0].total_cmp(&a[0]));
    rows
}

/// Times `f`, given the task's size, and saves the lines it returns.
fn task(bench: &mut Bench, name: &str, mut f: impl FnMut(usize) -> Vec<String>) {
    if bench.wants(name) {
        let n = size(name);
        let out = bench.timed(name, n, || f(n));
        save(name, &out);
    }
}

pub fn run(bench: &mut Bench, smiles: &[String], mols: &[Mol]) {
    task(bench, "recap", |n| {
        lines(&mols[..n], |m| {
            let hierarchy = recap_decompose(m)?;
            let root = hierarchy.root().unwrap();
            Ok(format!("{} | {}", names(root.get_all_children()), names(root.get_leaves())))
        })
    });

    task(bench, "hetero", |n| {
        lines(&mols[..n], |m| smiles_of(enumerate_heterocycles_with_depth(m, Some(2))))
    });

    if bench.wants("brics_build") {
        let mut fragments = BTreeSet::new();
        for m in &mols[..30] {
            fragments.extend(brics_decompose(m).unwrap());
        }
        let fragments: Vec<Mol> = fragments.iter().map(|s| mol_from_smiles(s).unwrap()).collect();
        task(bench, "brics_build", |n| {
            brics_build(&fragments, &mut Random::new(42))
                .take(n)
                .map(|m| mol_to_smiles(&m.unwrap()).unwrap())
                .collect()
        });
    }

    task(bench, "estate_fp", |n| {
        lines(&mols[..n], |m| {
            let (counts, sums) = fingerprint_mol(m)?;
            Ok(format!("{} | {}", fmt(counts), floats(&sums)))
        })
    });

    task(bench, "estate_types", |n| {
        lines(&mols[..n], |m| Ok(fmt(type_atoms(m)?.iter().map(|types| types.join(",")))))
    });

    task(bench, "satis", |n| lines(&mols[..n], |m| Ok(fmt(satis_types(m)?))));

    task(bench, "fraggle_frag", |n| {
        lines(&mols[..n], |m| Ok(fmt(generate_fraggle_fragmentation(m)?)))
    });

    // The similarity only: Python picks the best fragmentation among equals in its set's order.
    task(bench, "fraggle", |n| {
        lines(&(0..n).collect::<Vec<_>>(), |&i| {
            Ok(bits(get_fraggle_similarity(&mols[i], &mols[i + 1])?.0))
        })
    });

    task(bench, "fraggle_query", |n| {
        lines(&mols[1..=n], |m| Ok(bits(get_fraggle_similarity(&mols[0], m)?.0)))
    });

    task(bench, "torsion", |n| {
        lines(&mols[..n], |m| {
            let (bonds, rings) = calculate_torsion_lists(m)?;
            let weights = calculate_torsion_weights(m)?;
            Ok(format!("{} | {} | {}", torsions(&bonds), torsions(&rings), floats(&weights)))
        })
    });

    if bench.wants("tfd") || bench.wants("conf_rms") {
        let embedded = conformers(&mols[..size("tfd").max(size("conf_rms"))]);
        task(bench, "tfd", |n| lines(&embedded[..n], |m| Ok(floats(&get_tfd_matrix(m)?))));
        task(bench, "conf_rms", |n| {
            lines(&embedded[..n], |m| Ok(floats(&get_conformer_rms_matrix(&mut m.clone())?)))
        });
    }

    if bench.wants("salts") {
        let salted: Vec<Mol> = smiles[..size("salts")]
            .iter()
            .enumerate()
            .map(|(i, s)| match SALTS[i % SALTS.len()] {
                "" => mol_from_smiles(s).unwrap(),
                salt => mol_from_smiles(&format!("{s}.{salt}")).unwrap(),
            })
            .collect();
        let remover = SaltRemover::new();
        task(bench, "salts", |n| {
            lines(&salted[..n], |m| mol_to_smiles(&remover.strip_mol(m)?))
        });
    }

    task(bench, "maccs", |n| {
        lines(&mols[..n], |m| Ok(fmt(get_maccs_keys_fingerprint(m)?.get_on_bits())))
    });

    if bench.wants("func_groups") {
        let hierarchy = build_func_group_hierarchy().unwrap();
        task(bench, "func_groups", |n| {
            lines(&mols[..n], |m| Ok(fmt(create_mol_fingerprint(m, &hierarchy)?)))
        });
    }

    if bench.wants("frag_matcher") {
        let mut matcher = FragmentMatcher::default();
        matcher.init("C(=O)N").unwrap();
        matcher.add_exclusion("[S](=O)(=O)N").unwrap();
        matcher.add_exclusion("c1ccncc1").unwrap();
        task(bench, "frag_matcher", |n| {
            lines(&mols[..n], |m| {
                Ok(format!(
                    "{} {} {}",
                    u8::from(matcher.has_match(m)?),
                    matcher.get_matches(m)?.unwrap().len(),
                    fmt(matcher.get_match(m)?.unwrap())
                ))
            })
        });
    }

    if bench.wants("gobbi") {
        let factory = gobbi_pharm_2d::factory();
        task(bench, "gobbi", |n| {
            lines(&mols[..n], |m| match gen_2d_fingerprint(m, &factory)? {
                Signature::Bits(fp) => Ok(fmt(fp.get_on_bits())),
                _ => unreachable!("the Gobbi factory makes bits"),
            })
        });
    }

    task(bench, "murcko_generic", |n| {
        lines(&mols[..n], |m| mol_to_smiles(&make_scaffold_generic(&get_scaffold_for_mol(m)?)?))
    });

    task(bench, "murcko_chiral", |n| {
        lines(&smiles[..n], |s| murcko_scaffold_smiles_with_include_chirality(s, true))
    });

    if bench.wants("stereo") {
        let flat: Vec<Mol> = mols[..size("stereo")]
            .iter()
            .map(|m| {
                let mut mol = m.clone();
                remove_stereochemistry(&mut mol).unwrap();
                mol
            })
            .collect();
        task(bench, "stereo", |n| {
            lines(&flat[..n], |m| {
                let count = get_stereoisomer_count(m)?;
                if count > 64 {
                    return Ok(count.to_string());
                }
                Ok(format!("{count} {}", smiles_of(enumerate_stereoisomers(m)?)?))
            })
        });
    }

    task(bench, "reg_hash", |n| {
        lines(&mols[..n], |m| {
            let layers = get_mol_layers(m)?;
            let mut fields = vec![get_mol_hash(&layers)];
            fields.extend(layers.into_values());
            Ok(fields.join("\t"))
        })
    });

    task(bench, "sheridan", |n| {
        lines(&mols[..n], |m| {
            let pairs = get_bp_fingerprint(m)?.get_nonzero_elements();
            let torsions = get_bt_fingerprint(m)?.get_nonzero_elements();
            Ok(format!(
                "{} | {} | {}",
                assign_patty_types(m)?.join(","),
                fmt(pairs.iter().map(|(k, v)| format!("{k}:{v}"))),
                fmt(torsions.iter().map(|(k, v)| format!("{k}:{v}")))
            ))
        })
    });

    task(bench, "simmap", |n| {
        lines(&(0..n).collect::<Vec<_>>(), |&i| {
            let weights =
                get_atomic_weights_for_fingerprint(&mols[i], &mols[i + 1], |m, atom_id| {
                    get_morgan_fingerprint_with_params(
                        m,
                        &GetMorganFingerprintParams { atom_id, ..Default::default() },
                    )
                })?;
            Ok(floats(&weights))
        })
    });

    if bench.wants("desc_calc") {
        let names: Vec<&str> = desc_list().iter().map(|(name, _)| *name).collect();
        let calculator = MolecularDescriptorCalculator::new(&names);
        task(bench, "desc_calc", |n| {
            lines(&mols[..n], |m| Ok(floats(&calculator.calc_descriptors(m))))
        });
    }

    if bench.wants("scoring") {
        let rows = scores(size("scoring"));
        task(bench, "scoring", |_| {
            let roc = calc_roc(&rows, 1).unwrap();
            vec![
                bits(calc_auc(&rows, 1).unwrap()),
                bits(calc_bedroc(&rows, 1, 20.0).unwrap()),
                bits(calc_rie(&rows, 1, 20.0).unwrap()),
                floats(&calc_enrichment(&rows, 1, &[0.01, 0.05, 0.1]).unwrap()),
                format!("{} {}", bits(roc.fpr.iter().sum()), bits(roc.tpr.iter().sum())),
            ]
        });
    }

    if bench.wants("enum_library") {
        let matching = |smarts: &str| -> Vec<Mol> {
            let query = mol_from_smarts(smarts).unwrap();
            mols.iter()
                .filter(|m| m.has_substruct_match(&query).unwrap())
                .take(size("enum_library"))
                .cloned()
                .collect()
        };
        let sets = [matching("C(=O)[O;H1,-1]"), matching("[N;H2;!$(NC=O)]")];
        let mut reaction = reaction_from_smarts(
            "[C:1](=[O:2])[O;H1,-1].[N;H2;!$(NC=O):3]>>[C:1](=[O:2])[N:3]",
        )
        .unwrap();
        task(bench, "enum_library", |_| {
            enumerate_library_from_reaction(&mut reaction, &sets)
                .unwrap()
                .map(|products| mol_to_smiles(&products.unwrap()[0]).unwrap())
                .collect()
        });
    }
}
