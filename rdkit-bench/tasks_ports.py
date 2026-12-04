"""Tasks for the modules RDKit writes in Python, sized by tasks_ports.txt. Mirrors rust/src/ports.rs task for task."""

import random
import struct
from functools import reduce
from itertools import islice
from operator import add

from rdkit import Chem
from rdkit.Chem import (
    BRICS,
    SATIS,
    AllChem,
    Descriptors,
    FragmentMatcher,
    FunctionalGroups,
    MACCSkeys,
    Recap,
    RegistrationHash,
    SaltRemover,
    TorsionFingerprints,
    rdDeprotect,
    rdDistGeom,
    rdMMPA,
    rdMolInterchange,
    rdReducedGraphs,
)
from rdkit.Chem.AtomPairs import Sheridan
from rdkit.Chem.Draw import SimilarityMaps
from rdkit.Chem.EnumerateHeterocycles import EnumerateHeterocycles
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, GetStereoisomerCount
from rdkit.Chem.EState import AtomTypes, Fingerprinter
from rdkit.Chem.Fraggle import FraggleSim
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Pharm2D import Generate, Gobbi_Pharm2D
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.ML.Descriptors import MoleculeDescriptors
from rdkit.ML.Scoring import Scoring

SALTS = ["", "[Na+]", "Cl", "[K+].[Cl-]", "O=C(O)C(F)(F)F", "Br.Br"]
with open("tasks_ports.txt") as f:
    SIZES = {name: int(n) for name, n in (line.split() for line in f)}


def bits(v):
    """A float's bits, so that equal text means equal values."""
    return struct.pack(">d", v).hex()


def fmt(values):
    return " ".join(str(v) for v in values)


def floats(values):
    return fmt(bits(float(v)) for v in values)


def lines(items, line):
    """One output line per item; an item RDKit rejects is ERR, as on the Rust side."""
    out = []
    for item in items:
        try:
            out.append(line(item))
        except Exception:
            out.append("ERR")
    return out


def torsions(tors_list):
    return fmt(f"{'/'.join('-'.join(map(str, q)) for q in quartets)}:{bits(float(dev))}" for quartets, dev in tors_list)


def smiles_of(mols):
    return fmt(Chem.MolToSmiles(m) for m in mols)


def conformers(mols):
    out = []
    for m in mols:
        mol = Chem.AddHs(m)
        params = rdDistGeom.ETKDGv3()
        params.randomSeed = 42
        rdDistGeom.EmbedMultipleConfs(mol, 30, params)
        out.append(mol)
    return out


def scores(n):
    """Rows of (score, active), best score first: the same numbers as ports.rs makes."""
    state = 42
    mask = 2**64 - 1

    def draw():
        nonlocal state
        state = (state * 6364136223846793005 + 1442695040888963407) & mask
        return (state >> 11) / 2**53

    rows = []
    for _ in range(n):
        score = draw()
        rows.append([score, int(draw() < score * score * 0.2)])
    rows.sort(key=lambda row: -row[0])
    return rows


def salted(smiles):
    """Every molecule with one of SALTS added: the same molecules as ports.rs makes."""
    return [
        Chem.MolFromSmiles(f"{s}.{SALTS[i % len(SALTS)]}" if SALTS[i % len(SALTS)] else s) for i, s in enumerate(smiles)
    ]


def peptides(n):
    """Peptides of 40 residues: the same sequences as ports.rs makes."""
    state = 42
    out = []
    for _ in range(n):
        sequence = ""
        for _ in range(40):
            state = (state * 6364136223846793005 + 1442695040888963407) & (2**64 - 1)
            sequence += "ACDEFGHIKLMNPQRSTVWY"[(state >> 33) % 20]
        out.append(Chem.MolFromSequence(sequence))
    return out


def chain_bonds(mols, n):
    """The first five single bonds outside rings, for the molecules that have at least two."""
    out = []
    for m in mols:
        bonds = [b.GetIdx() for b in m.GetBonds() if b.GetBondType() == Chem.BondType.SINGLE and not b.IsInRing()][:5]
        if len(bonds) >= 2:
            out.append((m, bonds))
            if len(out) == n:
                break
    return out


def count_and_first(mols):
    """How many molecules, and the first one's SMILES."""
    return f"{len(mols)} {Chem.MolToSmiles(mols[0])}" if mols else "0"


def fraggle(query, ref):
    # The similarity only: Python picks the best fragmentation among equals in its set's order.
    return bits(FraggleSim.GetFraggleSimilarity(query, ref)[0])


def run(wants, timed, save, smiles, mols):
    def task(name, f):
        if wants(name):
            n = SIZES[name]
            save(name, timed(name, n, lambda: f(n)))

    def recap(m):
        root = Recap.RecapDecompose(m)
        return f"{fmt(root.GetAllChildren())} | {fmt(root.GetLeaves())}"

    task("recap", lambda n: lines(mols[:n], recap))

    task("hetero", lambda n: lines(mols[:n], lambda m: smiles_of(EnumerateHeterocycles(m, depth=2))))

    if wants("brics_build"):
        fragments = sorted(set().union(*(BRICS.BRICSDecompose(m) for m in mols[:30])))
        fragments = [Chem.MolFromSmiles(s) for s in fragments]

        def build(n):
            random.seed(42)
            return [Chem.MolToSmiles(m) for m in islice(BRICS.BRICSBuild(fragments), n)]

        task("brics_build", build)

    # Python keeps the EState indices, Fraggle's fragmentations, the similarity maps' fingerprints
    # and the descriptors' vectors on the molecule: those tasks describe a new copy each time.
    def estate_fp(m):
        counts, sums = Fingerprinter.FingerprintMol(Chem.Mol(m))
        return f"{fmt(int(c) for c in counts)} | {floats(sums)}"

    task("estate_fp", lambda n: lines(mols[:n], estate_fp))

    task("estate_types", lambda n: lines(mols[:n], lambda m: fmt(",".join(t) for t in AtomTypes.TypeAtoms(m))))

    task("satis", lambda n: lines(mols[:n], lambda m: fmt(SATIS.SATISTypes(m))))

    task(
        "fraggle_frag",
        lambda n: lines(mols[:n], lambda m: fmt(sorted(FraggleSim.generate_fraggle_fragmentation(m)))),
    )

    def fraggle_pairs(n):
        FraggleSim.modified_query_fps.clear()
        return lines(range(n), lambda i: fraggle(Chem.Mol(mols[i]), mols[i + 1]))

    task("fraggle", fraggle_pairs)

    def fraggle_query(n):
        FraggleSim.modified_query_fps.clear()
        query = Chem.Mol(mols[0])
        return lines(mols[1 : n + 1], lambda m: fraggle(query, m))

    task("fraggle_query", fraggle_query)

    def torsion(m):
        bonds, rings = TorsionFingerprints.CalculateTorsionLists(m)
        weights = TorsionFingerprints.CalculateTorsionWeights(m)
        return f"{torsions(bonds)} | {torsions(rings)} | {floats(weights)}"

    task("torsion", lambda n: lines(mols[:n], torsion))

    if wants("tfd") or wants("conf_rms"):
        embedded = conformers(mols[: max(SIZES["tfd"], SIZES["conf_rms"])])
        task("tfd", lambda n: lines(embedded[:n], lambda m: floats(TorsionFingerprints.GetTFDMatrix(m))))
        task("conf_rms", lambda n: lines(embedded[:n], lambda m: floats(AllChem.GetConformerRMSMatrix(Chem.Mol(m)))))

    if wants("salts"):
        salts = salted(smiles[: SIZES["salts"]])
        remover = SaltRemover.SaltRemover()
        task("salts", lambda n: lines(salts[:n], lambda m: Chem.MolToSmiles(remover.StripMol(m))))

    task("maccs", lambda n: lines(mols[:n], lambda m: fmt(MACCSkeys.GenMACCSKeys(m).GetOnBits())))

    if wants("func_groups"):
        hierarchy = FunctionalGroups.BuildFuncGroupHierarchy()
        task(
            "func_groups",
            lambda n: lines(mols[:n], lambda m: fmt(FunctionalGroups.CreateMolFingerprint(m, hierarchy))),
        )

    if wants("frag_matcher"):
        matcher = FragmentMatcher.FragmentMatcher()
        matcher.Init("C(=O)N")
        matcher.AddExclusion("[S](=O)(=O)N")
        matcher.AddExclusion("c1ccncc1")
        task(
            "frag_matcher",
            lambda n: lines(
                mols[:n],
                lambda m: f"{matcher.HasMatch(m)} {len(matcher.GetMatches(m))} {fmt(matcher.GetMatch(m))}",
            ),
        )

    task(
        "gobbi",
        lambda n: lines(mols[:n], lambda m: fmt(Generate.Gen2DFingerprint(m, Gobbi_Pharm2D.factory).GetOnBits())),
    )

    task(
        "murcko_generic",
        lambda n: lines(
            mols[:n],
            lambda m: Chem.MolToSmiles(MurckoScaffold.MakeScaffoldGeneric(MurckoScaffold.GetScaffoldForMol(m))),
        ),
    )

    task(
        "murcko_chiral",
        lambda n: lines(smiles[:n], lambda s: MurckoScaffold.MurckoScaffoldSmiles(smiles=s, includeChirality=True)),
    )

    if wants("stereo"):
        flat = [Chem.Mol(m) for m in mols[: SIZES["stereo"]]]
        for m in flat:
            Chem.RemoveStereochemistry(m)

        def stereo(m):
            count = GetStereoisomerCount(m)
            if count > 64:
                return str(count)
            return f"{count} {smiles_of(EnumerateStereoisomers(m))}"

        task("stereo", lambda n: lines(flat[:n], stereo))

    def reg_hash(m):
        layers = RegistrationHash.GetMolLayers(m)
        fields = [RegistrationHash.GetMolHash(layers)]
        return "\t".join(fields + [layers[k] for k in sorted(layers, key=lambda k: k.name)])

    task("reg_hash", lambda n: lines(mols[:n], reg_hash))

    def sheridan(m):
        pairs = Sheridan.GetBPFingerprint(m).GetNonzeroElements()
        tors = Sheridan.GetBTFingerprint(m).GetNonzeroElements()
        return (
            f"{','.join(Sheridan.AssignPattyTypes(m))} | {fmt(f'{k}:{v}' for k, v in sorted(pairs.items()))}"
            f" | {fmt(f'{k}:{v}' for k, v in sorted(tors.items()))}"
        )

    task("sheridan", lambda n: lines(mols[:n], sheridan))

    task(
        "simmap",
        lambda n: lines(
            range(n),
            lambda i: floats(
                SimilarityMaps.GetAtomicWeightsForFingerprint(
                    Chem.Mol(mols[i]), Chem.Mol(mols[i + 1]), SimilarityMaps.GetMorganFingerprint
                )
            ),
        ),
    )

    if wants("desc_calc"):
        calculator = MoleculeDescriptors.MolecularDescriptorCalculator([name for name, _ in Descriptors._descList])
        task("desc_calc", lambda n: lines(mols[:n], lambda m: floats(calculator.CalcDescriptors(Chem.Mol(m)))))

    if wants("scoring"):
        rows = scores(SIZES["scoring"])

        def scoring(_):
            fpr, tpr = Scoring.CalcROC(rows, 1)
            return [
                bits(Scoring.CalcAUC(rows, 1)),
                bits(Scoring.CalcBEDROC(rows, 1, 20.0)),
                bits(Scoring.CalcRIE(rows, 1, 20.0)),
                floats(Scoring.CalcEnrichment(rows, 1, [0.01, 0.05, 0.1])),
                # Python's sum() compensates for rounding; Rust's does not.
                f"{bits(reduce(add, fpr))} {bits(reduce(add, tpr))}",
            ]

        task("scoring", scoring)

    if wants("enum_library"):

        def matching(smarts):
            query = Chem.MolFromSmarts(smarts)
            return list(islice((m for m in mols if m.HasSubstructMatch(query)), SIZES["enum_library"]))

        sets = [matching("C(=O)[O;H1,-1]"), matching("[N;H2;!$(NC=O)]")]
        reaction = AllChem.ReactionFromSmarts("[C:1](=[O:2])[O;H1,-1].[N;H2;!$(NC=O):3]>>[C:1](=[O:2])[N:3]")
        task(
            "enum_library",
            lambda _: [Chem.MolToSmiles(p[0]) for p in AllChem.EnumerateLibraryFromReaction(reaction, sets)],
        )

    # The wrappers below return molecules RDKit has just made.
    if wants("frags_mols") or wants("frags_mols_raw"):
        mixtures = salted(smiles[: max(SIZES["frags_mols"], SIZES["frags_mols_raw"])])
        task("frags_mols", lambda n: lines(mixtures[:n], lambda m: smiles_of(Chem.GetMolFrags(m, asMols=True))))
        task(
            "frags_mols_raw",
            lambda n: lines(
                mixtures[:n],
                lambda m: fmt(f.GetNumAtoms() for f in Chem.GetMolFrags(m, asMols=True, sanitizeFrags=False)),
            ),
        )

    task(
        "renumber",
        lambda n: lines(
            mols[:n],
            lambda m: Chem.MolToSmiles(
                Chem.RenumberAtoms(m, list(range(m.GetNumAtoms() - 1, -1, -1))), canonical=False
            ),
        ),
    )

    def submol(m):
        sizes = []
        first = ""
        for atom in range(m.GetNumAtoms()):
            sub = Chem.PathToSubmol(m, Chem.FindAtomEnvironmentOfRadiusN(m, 2, atom))
            if atom == 0:
                first = Chem.MolToSmiles(sub)
            sizes.append(sub.GetNumAtoms())
        return f"{first} {fmt(sizes)}"

    task("submol", lambda n: lines(mols[:n], submol))

    if wants("split_residues"):
        chains = peptides(SIZES["split_residues"])
        task(
            "split_residues",
            lambda n: lines(
                chains[:n],
                lambda m: fmt(f"{name}:{r.GetNumAtoms()}" for name, r in sorted(Chem.SplitMolByPDBResidues(m).items())),
            ),
        )

    if wants("std_normalize"):
        normalizer = rdMolStandardize.Normalizer()
        task("std_normalize", lambda n: lines(mols[:n], lambda m: Chem.MolToSmiles(normalizer.normalize(m))))

    if wants("replace_substructs"):
        query = Chem.MolFromSmarts("[CH3]")
        replacement = Chem.MolFromSmiles("N")
        task(
            "replace_substructs",
            lambda n: lines(mols[:n], lambda m: count_and_first(Chem.ReplaceSubstructs(m, query, replacement))),
        )

    if wants("frag_some_bonds"):
        cut = chain_bonds(mols, SIZES["frag_some_bonds"])
        task(
            "frag_some_bonds",
            lambda n: lines(cut[:n], lambda c: count_and_first(Chem.FragmentOnSomeBonds(c[0], c[1], 2))),
        )

    def mmpa(m):
        pairs = rdMMPA.FragmentMol(m)
        if not pairs:
            return "0"
        core, side_chains = pairs[0]
        return f"{len(pairs)} {Chem.MolToSmiles(core) if core else '-'} {Chem.MolToSmiles(side_chains)}"

    task("mmpa", lambda n: lines(mols[:n], mmpa))

    if wants("json_mols"):
        json = [rdMolInterchange.MolToJSON(m) for m in mols[: SIZES["json_mols"]]]
        task(
            "json_mols",
            lambda n: lines(json[:n], lambda j: fmt(m.GetNumAtoms() for m in rdMolInterchange.JSONToMols(j))),
        )

    task("resonance", lambda n: lines(mols[:n], lambda m: count_and_first(list(Chem.ResonanceMolSupplier(m)))))

    def erg(m):
        graph = rdReducedGraphs.GenerateMolExtendedReducedGraph(m)
        return f"{graph.GetNumAtoms()} {graph.GetNumBonds()}"

    task("erg", lambda n: lines(mols[:n], erg))

    task("deprotect", lambda n: lines(mols[:n], lambda m: Chem.MolToSmiles(rdDeprotect.Deprotect(m))))
