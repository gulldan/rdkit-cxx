"""Data for the wide comparison, from ChEMBL 37's chemreps file. Run with `python -I` in the bench env.

Writes new files into data/ and never touches the existing ones:
  chembl.txt         about 100,000 SMILES RDKit parses: 90,000 at random, the rest picked per category
  chembl_meta.tsv    ChEMBL id and category of each line of chembl.txt
  chembl_short.txt   the lines of chembl.txt of at most 80 characters, for BRICS, which takes minutes on some others
  fmcs_sets.txt      sets of 3-4 similar molecules (Butina clusters) with a quick MCS search, one set per line
  bad.txt            bad input, separated by the ASCII record separator (0x1e)
  bad_long.txt       very long strings, same separator; each is run in its own process
"""

import gzip
import os
import random
import subprocess

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import rdFingerprintGenerator, rdFMCS
from rdkit.ML.Cluster import Butina

URL = "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/chembl_37_chemreps.txt.gz"
SOURCE = "data/chembl_src/chembl_37_chemreps.txt.gz"
SEED = 20261204
N_RANDOM = 90_000
PER_CATEGORY = 2_000
N_MUTANTS = 20_000
SEP = "\x1e"

NONMETALS = {0, 1, 2, 5, 6, 7, 8, 9, 10, 14, 15, 16, 17, 18, 33, 34, 35, 36, 52, 53, 54, 85, 86}
PEPTIDE = Chem.MolFromSmarts("N[CX4]C(=O)N[CX4]C(=O)")

# fmt: off
HAND_WRITTEN = [
    # empty and whitespace
    "", " ", "\t", "\n", " \t\n ", " CC", "CC ", "\tCC", "CC\n", "C C", "CC\r\n", "CC name", "CC\tname more",
    # syntax
    "C(", "C)", "()", "C()", "(C)", "C(C", "C((C))", "C(C)(", "[C", "C]", "[]", "[C]]", "[[C]]", "C[", "[CH", "[C@",
    "[C+", "=C", "C=", "C-", "-C", "C==C", "C#=C", "C=#C", "C##C", "C$C", "C$$C", "C~C", "C:C", "C!C", "C&C", "C,C",
    "C;C", ".", "..", "C.", ".C", "C..C", "C.C", "1", "1CC1", "C1", "C1CC", "C1CC2", "C12CC", "C11", "C1C1",
    "C12CC12", "C%", "C%1", "C%12CC%12", "C%(1000)CC%(1000)", "C%(100000)CC%(100000)", "C%(1)CC%(1)", "C%00CC%00",
    "C0CC0", "C=1CC1", "C=1CC=1", "C=1CC-1", "C/1CC/1", "c1ccccc", "c1ccccc1c", "C1CCCCC1C1",
    # atoms, charges, isotopes, classes
    "[Xx]", "[Zz]", "[Uue]", "[Og]", "[Mt]", "[U+6]", "[He]", "[H]", "[H+]", "[H-]", "[HH]", "[HH2]", "[2H]",
    "[3H][3H]", "[0C]", "[999C]", "[1000C]", "[99999C]", "[C+]", "[C++]", "[C+++]", "[C+9]", "[C+99]", "[C-9]",
    "[C-99]", "[C+-]", "[C:1]", "[C:0]", "[C:99999999]", "[C:99999999999]", "[CH5]", "[CH9]", "[CH10]", "[CHH]",
    "[C@@@H](F)(Cl)Br", "[C@TH1](F)(Cl)(Br)I", "[C@TH3](F)(Cl)(Br)I", "[C@SP1](F)(Cl)(Br)I", "[C@SP4](F)(Cl)(Br)I",
    "[C@TB1](F)(Cl)(Br)(I)N", "[C@TB21](F)(Cl)(Br)(I)N", "[C@OH1](F)(Cl)(Br)(I)(N)O", "[C@OH31](F)(Cl)(Br)(I)(N)O",
    "[C@AL1](F)(Cl)=C", "*", "[*]", "[#6]", "[#0]", "[#200]", "[R]", "[X4]", "[$(C)]", "[C,N]", "[!C]", "[C;H2]",
    "[c]", "c", "cc", "n", "[nH]", "[se]", "[te]", "[si]", "[as]", "b1ccccc1", "[Si]", "[SiH4]", "si", "Si", "Xx",
    "Q", "Z", "R", "A", "a", "X", "D", "T", "Cl", "Br", "cl", "br", "CL", "BR", "cL", "Cl1CC1",
    "ClC(Cl)=C1=CC=CC..1",
    # valence and kekulization
    "C(C)(C)(C)(C)C", "N(C)(C)(C)C", "O(C)(C)C", "F(C)C", "[H](C)C", "C=C=C=C=C(=C)=C", "C#C#C", "CC(=O)(=O)C",
    "[NH5]", "[OH3]", "B(C)(C)(C)C", "Cl(C)C", "[Na](C)C", "[Li](C)(C)C", "P(C)(C)(C)(C)(C)(C)C",
    "S(C)(C)(C)(C)(C)(C)C", "F[Xe](F)(F)(F)(F)F", "I(C)(C)(C)(C)(C)(C)(C)C", "c1ccc1", "c1cccc1", "c1ccccccc1",
    "n1cccc1", "c1ccnc1", "c1cc[n]c1", "c1ccoc1", "c1ccccc1(C)C", "c1ccccc1=O", "C1=CC=CC=C1c", "cC", "c=c", "c#c",
    "c1ccccc1#N", "o1cccc1o", "[nH]1cccc1[nH]", "c1ccc2ccccc2c1c", "C1=CC=C1c1ccccc1c", "[cH2]1cccc1", "c1c[n+]cc1",
    "c1cc[o+]cc1", "s1cccc1s",
    # stereo
    "F/C=C/F", "F/C=C/F/", "F/C=C\\", "/C=C/", "F//C=C/F", "F/\\C=C/F", "F/=C/F", "C/C=C/C=C\\C/", "[C@H](F)(Cl)Br",
    "[C@](F)(Cl)(Br)(I)N", "[C@@](F)Cl", "[C@@]", "[N@@](C)(CC)CCC", "[P@](C)(CC)(CCC)=O", "[S@](C)(CC)=O",
    "C[C@H]1CC[C@@H](C)CC1", "[C@@H]1(C)CC1", "C[C@@]12CC1C2", "[C@]1234.C1.C2.C3.C4",
    # dative, metals, radicals, extensions
    "N->[Pt]", "[NH3]->[Cu]", "[Cu]<-[NH3]", "C->C", "C<-C", "C<-", "->C", "C>>C", "C>C", "C>O>N", ">>", "C>>",
    ">>C", "CC.CC>>CCCC", "[CH3]", "[CH2]", "[CH]", "[C]", "[O]", "[O][O]", "[Fe]", "[Fe+2]",
    "[Fe](C)(C)(C)(C)(C)(C)(C)C", "C1=CC=C[CH-]1.C1=CC=C[CH-]1.[Fe+2]", "[Pt](Cl)(Cl)(N)N", "Cl[Pt@SP1](Cl)(N)N",
    "F[Co@OH1](Cl)(Br)(I)(N)O", "CC |$R1;$|", "CC |bad", "CC |", "CC ||", "C* |$;R1$|", "C[C@H](F)Cl |a:1|",
    "C[C@H](F)Cl |o1:1|", "C[C@H](F)Cl |&9:1|", "C[C@H](F)Cl |a:99|", "CC |(0,0,0;1,0,0)|", "CC |(0,0,0)|",
    "CC |^1:0|", "CC |^9:0|", "*c1ccccc1 |m:0:1.2.3|", "CCO |SgD:2:pKa:4.5|", "CC |c:0|", "CC |t:0|",
    "CC |atomProp:0.p.v|", "CC |atomProp:9.p.v|", "C1CCCCC1 |c:9|",
    # other formats and noise
    "InChI=1S/CH4/h1H4", "InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3", "CHEMBL25", "aspirin", "C6H6", "H2O", "CH4", "CO2",
    "NaCl", "c1ccccc1 benzene", "0", "-1", "1.5", "NaN", "null", "None", "true", "{}", "[]]", "<C>", "C{C}", "C'C",
    'C"C', "C`C", "C|C", "C||C", "C?C", "C^C", "C_C", "C*C", "C+C", "C++", "C--", "C@C", "C@@C", "C\\\\C", "C//C",
    "C#", "#", "@", "%", "$",
    # non-ASCII and control characters
    "\u0421", "C=\u041e", "\u0421\u0421", "\u0106", "\u00e9", "C\u00e9C", "\uff23\uff23", "C\uff08C\uff09C", "C\u00a0C", "CC\u200b", "\u200bCC", "C\u2212C", "C\u2013C", "C\u2261C", "\U0001f9ea",
    "CC\U0001f9ea", "\u6c34", "C\u0301", "\ufeffCC", "CC\u2028", "C\x00C", "\x00", "CC\x00", "\x00CC", "C\x01C", "C\x7fC", "C\x1bC",
    "C\x0bC", "C\x0cC", "CC\x1a",
]
# fmt: on


def category(mol):
    if any(a.GetAtomicNum() not in NONMETALS for a in mol.GetAtoms()):
        return "metal"
    charges = [a.GetFormalCharge() for a in mol.GetAtoms() if a.GetFormalCharge()]
    if sum(charges) != 0 or len(charges) >= 4:
        return "charged"
    if any(len(ring) >= 12 for ring in mol.GetRingInfo().AtomRings()):
        return "macrocycle"
    if len(mol.GetSubstructMatches(PEPTIDE)) >= 3:
        return "peptide"
    try:
        centers = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    except RuntimeError:  # the CIP labeler gives up on some molecules, which are stereo-heavy by any measure
        return "stereo"
    return "stereo" if len(centers) >= 8 else None


def mutate(rng, smiles):
    alphabet = "CNOSPFIBcnosp()[]=#@+-123456789%/\\.HlrR*:"
    i = rng.randrange(len(smiles))
    kind = rng.randrange(5)
    if kind == 0:
        return smiles[:i] + smiles[i + 1 :]
    if kind == 1:
        return smiles[:i] + rng.choice(alphabet) + smiles[i:]
    if kind == 2:
        return smiles[:i] + rng.choice(alphabet) + smiles[i + 1 :]
    if kind == 3:
        return smiles[:i]
    j = rng.randrange(len(smiles))
    chars = list(smiles)
    chars[i], chars[j] = chars[j], chars[i]
    return "".join(chars)


def quick_mcs(text):
    """Whether the set's MCS search ends within a second; for large, similar molecules it can run for minutes."""
    params = rdFMCS.MCSParameters()
    params.Timeout = 1
    return not rdFMCS.FindMCS([Chem.MolFromSmiles(s) for s in text.split()], params).canceled


def fmcs_sets(smiles):
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    fps = [generator.GetFingerprint(Chem.MolFromSmiles(s)) for s in smiles]
    dists = []
    for i in range(1, len(fps)):
        dists.extend(1.0 - s for s in DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i]))
    clusters = Butina.ClusterData(dists, len(fps), 0.5, isDistData=True)
    sets = [" ".join(smiles[i] for i in sorted(c)[:4]) for c in clusters if len(c) >= 3]
    return [s for s in sets if quick_mcs(s)]


def write_new(path, text):
    assert not os.path.exists(path), f"{path} exists; data files are never rewritten"
    with open(path, "w", encoding="utf-8", newline="") as f:
        f.write(text)


def main():
    RDLogger.DisableLog("rdApp.*")
    if not os.path.exists(SOURCE):
        os.makedirs(os.path.dirname(SOURCE), exist_ok=True)
        subprocess.run(
            [
                "curl",
                "-sSL",
                "--fail",
                "--retry",
                "10",
                "--retry-delay",
                "10",
                "--retry-connrefused",
                "-o",
                SOURCE,
                URL,
            ],
            check=True,
        )
    with gzip.open(SOURCE, "rt") as f:
        rows = [line.split("\t")[:2] for line in f][1:]
    print(len(rows), "ChEMBL rows")
    rng = random.Random(SEED)
    rng.shuffle(rows)

    picked, unparsable = [], []
    counts = {name: 0 for name in ("metal", "charged", "macrocycle", "peptide", "stereo")}
    for n, (chembl_id, smiles) in enumerate(rows):
        if n >= N_RANDOM and all(c >= PER_CATEGORY for c in counts.values()):
            break
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            unparsable.append(smiles)
        elif n < N_RANDOM:
            picked.append((smiles, chembl_id, "random"))
        else:
            name = category(mol)
            if name and counts[name] < PER_CATEGORY:
                counts[name] += 1
                picked.append((smiles, chembl_id, name))
    print("scanned", n, "rows; picked per category:", counts, "; unparsable:", len(unparsable))

    random_smiles = [s for s, _, name in picked if name == "random"]
    mutants = [mutate(rng, rng.choice(random_smiles)) for _ in range(N_MUTANTS)]
    sets = fmcs_sets(random_smiles[:6_000])
    rng.shuffle(picked)

    # fmt: off
    long_strings = [
        "C" * 5_000, "C" * 20_000, "C" * 100_000, "C" * 1_000_000, "C." * 100_000, "C1CC1" * 20_000,
        "c1ccccc1" * 10_000, "(" * 100_000 + "C", "C" + "(C" * 2_000 + ")" * 2_000,
        "C" + "(C" * 100_000 + ")" * 100_000, "C" + "=" * 100_000 + "C", "." * 100_000, " " * 1_000_000,
        "[" + "1" * 100_000 + "C]", "[C" + "+" * 100_000 + "]", "C%99" * 50_000, "C1" * 50_000, "\u00e9" * 100_000,
        "C" * 100_000 + "(", "N[C@@H](C)C(=O)" * 10_000 + "O", "[C@@H](F)(Cl)" * 30_000 + "Br",
        "C/C=C/" * 30_000 + "C", "C" * 100_000 + " |" + "$;" * 100_000 + "|",
    ]
    # fmt: on
    write_new("data/chembl.txt", "".join(s + "\n" for s, _, _ in picked))
    write_new("data/chembl_meta.tsv", "".join(f"{i}\t{name}\n" for _, i, name in picked))
    write_new("data/chembl_short.txt", "".join(s + "\n" for s, _, _ in picked if len(s) <= 80))
    write_new("data/fmcs_sets.txt", "".join(s + "\n" for s in sets))
    write_new("data/bad.txt", SEP.join(HAND_WRITTEN + unparsable + mutants))
    write_new("data/bad_long.txt", SEP.join(long_strings))
    print(len(picked), "molecules;", len(sets), "FMCS sets;", len(HAND_WRITTEN), "hand-written bad strings")


if __name__ == "__main__":
    main()
