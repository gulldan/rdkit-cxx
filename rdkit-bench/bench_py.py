"""Python side of the rdkit-cxx vs Python RDKit benchmark. Mirrors rust/src/main.rs task for task."""

import os
import sys
import time
from multiprocessing import Pool

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import BRICS, QED, Descriptors, rdDistGeom, rdFingerprintGenerator, rdForceFieldHelpers
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.ML.Cluster import Butina

import tasks_ports
import tasks_wide

PATTERNS = [
    "[OX2H]",
    "c1ccccc1",
    "C(=O)N",
    "[NX3;H2,H1;!$(NC=O)]",
    "[#6][CX3](=O)[OX2H0][#6]",
    "[F,Cl,Br,I]",
    "c1ccncc1",
    "[S](=O)(=O)N",
]
REPS = 3
ONLY = sys.argv[1] if len(sys.argv) > 1 else None
TIMES = []


def wants(task):
    return ONLY is None or ONLY == task


def timed(name, n, fn, fresh=None):
    """Runs fn REPS times, records each wall time, returns the last result. With fresh, a list of molecules, fn gets
    new copies of them in each run, made before its clock starts: RDKit reads back the distance matrix and descriptor
    values it cached on a molecule in the last run, which the crate clears after every call (CONVENTIONS.md U6, U8)."""
    for rep in range(REPS):
        args = () if fresh is None else ([Chem.Mol(m) for m in fresh],)
        start = time.perf_counter()
        value = fn(*args)
        secs = time.perf_counter() - start
        print(f"{name} rep{rep} n={n} {secs:.4f}s", file=sys.stderr)
        TIMES.append(f"{name}\t{rep}\t{secs:.6f}\t{n}")
    return value


def save(task, lines):
    with open(f"out/py/{task}.txt", "w") as f:
        f.write("\n".join(lines) + "\n")


def morgan():
    return rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def fmt(values):
    return " ".join(str(v) for v in values)


def coords(mol):
    return fmt(repr(float(v)) for v in mol.GetConformer().GetPositions().ravel())


def embed_one(m):
    mol = Chem.AddHs(m)
    params = rdDistGeom.ETKDGv3()
    params.randomSeed = 42
    if rdDistGeom.EmbedMolecule(mol, params) < 0:
        return "FAIL"
    status = rdForceFieldHelpers.MMFFOptimizeMolecule(mol)
    return f"{status} {coords(mol)}"


def confs(m, threads):
    mol = Chem.AddHs(m)
    params = rdDistGeom.ETKDGv3()
    params.randomSeed = 42
    params.numThreads = threads
    return str(len(rdDistGeom.EmbedMultipleConfs(mol, 32, params)))


def mt_parse(chunk):
    return sum(Chem.MolFromSmiles(s).GetNumAtoms() for s in chunk)


def mt_morgan(chunk):
    generator = morgan()
    return sum(generator.GetFingerprint(Chem.MolFromSmiles(s)).GetNumOnBits() for s in chunk)


def mt_substruct(chunk):
    queries = [Chem.MolFromSmarts(p) for p in PATTERNS]
    total = 0
    for s in chunk:
        mol = Chem.MolFromSmiles(s)
        total += sum(len(mol.GetSubstructMatches(q)) for q in queries)
    return total


def mt_qed(chunk):
    return sum(round(QED.qed(Chem.MolFromSmiles(s)) * 1e6) for s in chunk)


def chunks(items, parts):
    size = -(-len(items) // parts)
    return [items[i : i + size] for i in range(0, len(items), size)]


def main():
    os.makedirs("out/py", exist_ok=True)
    with open("data/smiles.txt") as f:
        smiles = f.read().split()
    mols = [Chem.MolFromSmiles(s) for s in smiles]

    if wants("parse"):
        save("parse", timed("parse", len(smiles), lambda: [Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in smiles]))

    if wants("morgan"):
        generator = morgan()
        fps = timed("morgan", len(mols), lambda: [generator.GetFingerprint(m) for m in mols])
        save("morgan", [fmt(fp.GetOnBits()) for fp in fps])

    if wants("substruct"):
        queries = [Chem.MolFromSmarts(p) for p in PATTERNS]
        save(
            "substruct",
            timed(
                "substruct",
                len(mols),
                lambda: [fmt(len(m.GetSubstructMatches(q)) for q in queries) for m in mols],
            ),
        )

    if wants("murcko"):
        save(
            "murcko",
            timed("murcko", len(mols), lambda: [MurckoScaffold.MurckoScaffoldSmiles(mol=m) for m in mols]),
        )

    if wants("qed"):
        subset = mols[:20_000]
        save("qed", timed("qed", len(subset), lambda: [repr(QED.qed(m)) for m in subset]))

    if wants("descriptors"):
        subset = mols[:5_000]
        rows = timed(
            "descriptors", len(subset), lambda ms: [Descriptors.CalcMolDescriptors(m) for m in ms], fresh=subset
        )
        out = ["\t".join(rows[0])]
        out += ["\t".join("None" if v is None else repr(float(v)) for v in row.values()) for row in rows]
        save("descriptors", out)

    if wants("desc_each"):
        # Each descriptor's share of CalcMolDescriptors: called per molecule in the list's order, as it calls them.
        subset = mols[:2_000]
        secs = [0.0] * len(Descriptors._descList)
        for m in subset:
            for i, (_, f) in enumerate(Descriptors._descList):
                start = time.perf_counter()
                try:
                    f(m)
                except Exception:
                    pass
                secs[i] += time.perf_counter() - start
        save("desc_each", [f"{name}\t{s / len(subset) * 1e6:.3f}" for (name, _), s in zip(Descriptors._descList, secs)])

    if wants("brics"):
        subset = mols[:5_000]
        save("brics", timed("brics", len(subset), lambda: [fmt(sorted(BRICS.BRICSDecompose(m))) for m in subset]))

    if wants("butina"):
        n = 4_000
        generator = morgan()
        fps = [generator.GetFingerprint(m) for m in mols[:n]]

        def distances():
            dists = []
            for i in range(1, n):
                dists.extend(1.0 - s for s in DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i]))
            return dists

        dists = timed("butina_dist", n, distances)
        clusters = timed("butina_cluster", n, lambda: Butina.ClusterData(dists, n, 0.35, isDistData=True))
        save("butina", [fmt(c) for c in clusters])

    if wants("embed"):
        subset = mols[:300]
        save("embed", timed("embed", len(subset), lambda: [embed_one(m) for m in subset]))

    for threads in (1, 8):
        task = f"confs_t{threads}"
        if wants(task):
            subset = mols[:20]
            save(task, timed(task, len(subset), lambda: [confs(m, threads) for m in subset]))

    if wants("threads"):
        subset = smiles[:20_000]
        for procs in (1, 4, 8, 16):
            parts = chunks(subset, procs)
            with Pool(procs) as pool:
                pool.map(mt_parse, chunks(subset[:2000], procs))  # start the workers before timing
                sums = [
                    timed(f"mt_{name}_t{procs}", len(subset), lambda: sum(pool.map(work, parts, chunksize=1)))
                    for name, work in (
                        ("parse", mt_parse),
                        ("morgan", mt_morgan),
                        ("substruct", mt_substruct),
                        ("qed", mt_qed),
                    )
                ]
            save(f"mt_t{procs}", [fmt(sums)])

    tasks_ports.run(wants, timed, save, smiles, mols)
    tasks_wide.run(wants, timed, save, mols)

    suffix = f"_{ONLY}" if ONLY else ""
    with open(f"out/py/timings{suffix}.tsv", "w") as f:
        f.write("\n".join(TIMES) + "\n")


if __name__ == "__main__":
    RDLogger.DisableLog("rdApp.*")
    main()
