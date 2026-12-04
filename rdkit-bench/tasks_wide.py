"""Python side of the wide comparison. Mirrors rust/src/wide.rs task for task."""

import struct
import sys

import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem, rdCIPLabeler, rdDepictor, rdDistGeom, rdFingerprintGenerator, rdFMCS, rdMolAlign
from rdkit.Chem import rdMolDescriptors, rdMolHash, rdSubstructLibrary
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions
from rdkit.Chem.MolStandardize import rdMolStandardize

SEP = "\x1e"
KINDS = {
    "AtomValenceException": "AtomValence",
    "AtomKekulizeException": "AtomKekulize",
    "KekulizeException": "Kekulize",
    "MolSanitizeException": "MolSanitize",
    "AtomSanitizeException": "MolSanitize",
    "IndexError": "Index",
    "KeyError": "Key",
    "ValueError": "Value",
    "RuntimeError": "Runtime",
    "OSError": "Os",
}
REACTIONS = [
    "[C:1](=[O:2])[NX3:3]>>[C:1](=[O:2])O.[N:3]",
    "[C:1](=[O:2])[OX2:3][#6:4]>>[C:1](=[O:2])O.[O:3][#6:4]",
    "[#6:1][N+:2](=O)[O-]>>[#6:1][NH2+0:2]",
    "[c:1][Cl,Br,I]>>[c:1]B(O)O",
]
COUPLING = "[C:1](=[O:2])[OX2H1].[NX3;H2:3][CX4:4]>>[C:1](=[O:2])[N:3][C:4]"
QUERIES = [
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
]
HASHES = [
    "AnonymousGraph", "ElementGraph", "CanonicalSmiles", "MurckoScaffold", "ExtendedMurcko", "MolFormula",
    "AtomBondCounts", "DegreeVector", "Mesomer", "HetAtomTautomer", "HetAtomProtomer", "RedoxPair", "Regioisomer",
    "NetCharge", "SmallWorldIndexBR", "SmallWorldIndexBRL", "ArthorSubstructureOrder", "HetAtomTautomerv2",
    "HetAtomProtomerv2",
]  # fmt: skip


def fmt(values):
    return " ".join(str(v) for v in values)


def err(e):
    return "ERR " + KINDS.get(type(e).__name__, type(e).__name__)


def line(fn, *args):
    """fn(*args), or the kind of error it raised."""
    try:
        return fn(*args)
    except Exception as e:
        return err(e)


def smi(mol):
    return "ERR Parse" if mol is None else Chem.MolToSmiles(mol)


def fbits(values):
    return fmt(struct.pack(">d", v).hex() for v in values)


def escape(text):
    return text.replace("\\", "\\\\").replace("\n", "\\n").replace("\r", "\\r")


def parse_bad(s):
    mol = Chem.MolFromSmiles(s)
    return None if mol is None else f"ok {mol.GetNumAtoms()} {line(smi, mol)}"


def error_kind(s):
    """Which error makes MolFromSmiles return None: the parser's, or the sanitization exception."""
    mol = Chem.MolFromSmiles(s, sanitize=False)
    if mol is None:
        return "ERR Parse"
    try:
        Chem.SanitizeMol(mol)
    except Chem.AtomValenceException as e:
        return f"ERR AtomValence {e.cause.GetAtomIdx()}"
    except Chem.AtomKekulizeException as e:
        return f"ERR AtomKekulize {e.cause.GetAtomIdx()}"
    except Chem.KekulizeException as e:
        return f"ERR Kekulize {fmt(e.cause.GetAtomIndices())}"
    except Exception as e:
        return err(e)
    return "ERR none"


def react(reactions, coupling, amine, m):
    def products(sets):
        return "|".join(".".join(smi(p) for p in ps) for ps in sets)

    out = [products(rxn.RunReactants((m,))) for rxn in reactions]
    out.append(products(coupling.RunReactants((m, amine))))
    return " ; ".join(out)


def mcs(text):
    params = rdFMCS.MCSParameters()
    params.Timeout = 60
    r = rdFMCS.FindMCS([Chem.MolFromSmiles(s) for s in text.split()], params)
    return f"{r.numAtoms} {r.numBonds} {str(r.canceled).lower()} {r.smartsString}"


def inchi(m):
    text = Chem.MolToInchi(m)
    return f"{text} {Chem.InchiToInchiKey(text)}"


def svg(m):
    d = rdMolDraw2D.MolDraw2DSVG(300, 300)
    d.DrawMolecule(m)
    d.FinishDrawing()
    return escape(d.GetDrawingText())


def isomers(m):
    return fmt(smi(i) for i in EnumerateStereoisomers(m, options=StereoEnumerationOptions(maxIsomers=16)))


def cip_labels(m):
    atoms = [f"a{a.GetIdx()}:{a.GetProp('_CIPCode')}" for a in m.GetAtoms() if a.HasProp("_CIPCode")]
    bonds = [f"b{b.GetIdx()}:{b.GetProp('_CIPCode')}" for b in m.GetBonds() if b.HasProp("_CIPCode")]
    return fmt(atoms + bonds)


def bits_sum(values):
    """The sum of the doubles' bit patterns modulo 2**64: equal only for identical lists, in practice."""
    return int(np.array(values, dtype=np.float64).view(np.uint64).sum(dtype=np.uint64))


def weighted_sum(data):
    """The sum of each byte times its 1-based position, modulo 2**64."""
    weights = np.arange(1, len(data) + 1, dtype=np.uint64)
    return int((np.frombuffer(data, dtype=np.uint8) * weights).sum(dtype=np.uint64))


def conformers(mols):
    """A hundred hydrogen-free molecules of at most 25 atoms with up to 6 ETKDG conformers each."""
    out = []
    for m in mols:
        if m.GetNumAtoms() > 25 or len(out) == 100:
            continue
        mol = Chem.AddHs(m)
        params = rdDistGeom.ETKDGv3()
        params.randomSeed = 42
        if len(rdDistGeom.EmbedMultipleConfs(mol, 6, params)) > 1:
            out.append(Chem.RemoveHs(mol))
    return out


def align(mol):
    rms = []
    rdMolAlign.AlignMolConformers(mol, RMSlist=rms)
    return rms


def best_rms(mol):
    probe = Chem.Mol(mol)
    return [rdMolAlign.GetBestRMS(probe, mol, prbId=c.GetId(), refId=0) for c in mol.GetConformers()]


def run(wants, timed, save, mols):
    if wants("bad"):
        with open("data/bad.txt", encoding="utf-8", newline="") as f:
            bad = f.read().split(SEP)
        out = timed("bad", len(bad), lambda: [parse_bad(s) for s in bad])
        save("bad", [o or error_kind(s) for s, o in zip(bad, out)])

    only = sys.argv[1] if len(sys.argv) > 1 else ""
    if only.startswith("bad_long_"):
        with open("data/bad_long.txt", encoding="utf-8", newline="") as f:
            s = f.read().split(SEP)[int(only.removeprefix("bad_long_"))]
        mol = Chem.MolFromSmiles(s)
        print(f"{only} parsed", file=sys.stderr)
        save(only, [error_kind(s) if mol is None else f"ok {mol.GetNumAtoms()} {len(smi(mol))}"])

    if wants("std_cleanup"):
        subset = mols[:5_000]
        save(
            "std_cleanup",
            timed(
                "std_cleanup",
                len(subset),
                lambda: [line(lambda m: smi(rdMolStandardize.Cleanup(m)), m) for m in subset],
            ),
        )

    if wants("std_tautomer"):
        subset = mols[:200]
        save(
            "std_tautomer",
            timed(
                "std_tautomer",
                len(subset),
                lambda: [line(lambda m: smi(rdMolStandardize.CanonicalTautomer(m)), m) for m in subset],
            ),
        )

    if wants("std_uncharge"):
        subset = mols[:50_000]
        uncharger = rdMolStandardize.Uncharger()
        save(
            "std_uncharge",
            timed("std_uncharge", len(subset), lambda: [line(lambda m: smi(uncharger.uncharge(m)), m) for m in subset]),
        )

    if wants("std_parent"):
        subset = mols[:5_000]
        save(
            "std_parent",
            timed(
                "std_parent",
                len(subset),
                lambda: [line(lambda m: smi(rdMolStandardize.FragmentParent(m)), m) for m in subset],
            ),
        )

    if wants("reactions"):
        subset = mols[:10_000]
        reactions = [AllChem.ReactionFromSmarts(s) for s in REACTIONS]
        coupling = AllChem.ReactionFromSmarts(COUPLING)
        amine = Chem.MolFromSmiles("CN")
        save(
            "reactions",
            timed("reactions", len(subset), lambda: [line(react, reactions, coupling, amine, m) for m in subset]),
        )

    if wants("fmcs"):
        with open("data/fmcs_sets.txt") as f:
            sets = f.read().split("\n")[:-1][:60]
        save("fmcs", timed("fmcs", len(sets), lambda: [line(mcs, s) for s in sets]))

    if wants("substruct_lib"):
        subset = mols[:30_000]

        def build():
            lib = rdSubstructLibrary.SubstructLibrary(
                rdSubstructLibrary.MolHolder(), rdSubstructLibrary.PatternHolder()
            )
            for m in subset:
                lib.AddMol(m)
            return lib

        lib = timed("ssl_build", len(subset), build)
        queries = [Chem.MolFromSmarts(q) for q in QUERIES]

        def search():
            return [
                (lib.CountMatches(q, numThreads=1), lib.GetMatches(q, numThreads=1, maxResults=len(subset)))
                for q in queries
            ]

        hits = timed("ssl_search", len(subset), search)
        save("substruct_lib", [f"{count} {sum(ids)} {fmt(ids[:50])}" for count, ids in hits])

    if wants("molblock"):
        subset = [Chem.Mol(m) for m in mols[:5_000]]
        timed("depict", len(subset), lambda: [rdDepictor.Compute2DCoords(m) for m in subset])
        blocks = timed("molblock_write", len(subset), lambda: [line(Chem.MolToMolBlock, m) for m in subset])
        back = timed(
            "molblock_read", len(subset), lambda: [line(lambda b: smi(Chem.MolFromMolBlock(b)), b) for b in blocks]
        )
        save("molblock", [f"{escape(b)}\t{s}" for b, s in zip(blocks, back)])

    if wants("sdf"):
        subset = [Chem.Mol(m) for m in mols[:10_000]]
        for i, m in enumerate(subset):
            rdDepictor.Compute2DCoords(m)
            m.SetProp("idx", str(i))

        def write():
            writer = Chem.SDWriter("out/py/sdf_file.txt")
            for m in subset:
                writer.write(m)
            writer.close()

        timed("sdf_write", len(subset), write)
        read = lambda: [
            f"{smi(m)} {m.GetProp('idx')}" if m else "None" for m in Chem.SDMolSupplier("out/py/sdf_file.txt")
        ]  # noqa: E731
        save("sdf", timed("sdf_read", len(subset), read))

    if wants("inchi"):
        subset = mols[:10_000]
        save("inchi", timed("inchi", len(subset), lambda: [line(inchi, m) for m in subset]))

    if wants("svg"):
        subset = mols[:3_000]
        save("svg", timed("svg", len(subset), lambda: [line(svg, m) for m in subset]))

    if wants("fps"):
        subset = mols[:10_000]
        rdk = rdFingerprintGenerator.GetRDKitFPGenerator()
        pairs = rdFingerprintGenerator.GetAtomPairGenerator()
        torsions = rdFingerprintGenerator.GetTopologicalTorsionGenerator()
        for name, fn in (
            ("fp_rdkit", rdk.GetFingerprint),
            ("fp_atompair", pairs.GetFingerprint),
            ("fp_torsion", torsions.GetFingerprint),
            ("fp_pattern", Chem.PatternFingerprint),
            ("fp_maccs", rdMolDescriptors.GetMACCSKeysFingerprint),
        ):
            fps = timed(name, len(subset), lambda: [fn(m) for m in subset])
            save(name, [fmt(fp.GetOnBits()) for fp in fps])
        counts = timed("fp_atompair_count", len(subset), lambda: [pairs.GetSparseCountFingerprint(m) for m in subset])
        save(
            "fp_atompair_count", [fmt(f"{k}:{v}" for k, v in sorted(fp.GetNonzeroElements().items())) for fp in counts]
        )

    if wants("bulk_sim"):
        generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
        fps = [generator.GetFingerprint(m) for m in mols[:20_000]]
        queries = fps[:500]
        sims = timed(
            "bulk_sim",
            len(queries) * len(fps),
            lambda: [
                (DataStructs.BulkTanimotoSimilarity(q, fps), DataStructs.BulkDiceSimilarity(q, fps)) for q in queries
            ],
        )
        save("bulk_sim", [f"{bits_sum(t)} {bits_sum(d)} {fbits([max(t), max(d)])}" for t, d in sims])

    if wants("stereo_enum"):
        subset = mols[:10_000]
        save("stereo_enum", timed("stereo_enum", len(subset), lambda: [line(isomers, m) for m in subset]))

    if wants("cip"):
        subset = [Chem.Mol(m) for m in mols[:20_000]]
        status = timed("cip", len(subset), lambda: [line(rdCIPLabeler.AssignCIPLabels, m) for m in subset])
        save("cip", [s or cip_labels(m) for s, m in zip(status, subset)])
        centers = lambda m: fmt(f"{i}:{c}" for i, c in Chem.FindMolChiralCenters(m, includeUnassigned=True))  # noqa: E731
        save("chiral_centers", timed("chiral_centers", len(subset), lambda: [line(centers, m) for m in subset]))

    if wants("hs"):
        subset = mols[:50_000]
        with_hs = timed("add_hs", len(subset), lambda: [Chem.AddHs(m) for m in subset])
        without = timed("remove_hs", len(subset), lambda: [Chem.RemoveHs(m) for m in with_hs])
        save("hs", [f"{h.GetNumAtoms()} {smi(m)}" for h, m in zip(with_hs, without)])

    if wants("molhash"):
        subset = mols[:3_000]
        functions = [rdMolHash.HashFunction.names[name] for name in HASHES]
        hashes = lambda m: "\t".join(rdMolHash.MolHash(m, f) for f in functions)  # noqa: E731
        save("molhash", timed("molhash", len(subset), lambda: [line(hashes, m) for m in subset]))

    if wants("pickle"):
        pickles = timed("pickle_write", len(mols), lambda: [m.ToBinary() for m in mols])
        back = timed("pickle_read", len(mols), lambda: [Chem.Mol(p) for p in pickles])
        save("pickle", [f"{len(p)} {weighted_sum(p)} {smi(m)}" for p, m in zip(pickles, back)])

    if wants("align"):
        confs = conformers(mols[:5_000])

        def repeat(passes, fn):
            """The calls take microseconds: enough passes over the molecules to time them."""
            return lambda: [[fn(m) for m in confs] for _ in range(passes)][-1]

        rms = timed("align_confs", 3000 * len(confs), repeat(3000, align))
        matrix = timed("rms_matrix", 300 * len(confs), repeat(300, AllChem.GetConformerRMSMatrix))
        best = timed("best_rms", 100 * len(confs), repeat(100, best_rms))
        save("align", [f"{fbits(a)} ; {fbits(b)} ; {fbits(c)}" for a, b, c in zip(rms, matrix, best)])
