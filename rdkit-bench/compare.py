"""Compares out/rust with out/py: output agreement and timings. Writes results.md."""

import glob
import math
import os

import rdkit

TEXT_TASKS = ["parse", "morgan", "substruct", "murcko", "brics", "butina", "confs_t1", "confs_t8"] + [
    f"mt_t{t}" for t in (1, 4, 8, 16)
]
with open("tasks_ports.txt") as f:
    TEXT_TASKS += [line.split()[0] for line in f]
report = []


def lines(side, task):
    with open(f"out/{side}/{task}.txt") as f:
        return f.read().split("\n")[:-1]


def have(task):
    return all(os.path.exists(f"out/{side}/{task}.txt") for side in ("rust", "py"))


def num(text):
    return None if text == "None" else float(text)


def diff(a, b):
    """Absolute and relative difference; two NaNs or two Nones agree."""
    if a is None or b is None:
        return (0.0, 0.0) if a is b else (math.inf, math.inf)
    if math.isnan(a) or math.isnan(b):
        return (0.0, 0.0) if math.isnan(a) and math.isnan(b) else (math.inf, math.inf)
    if a == b:
        return 0.0, 0.0
    return abs(a - b), abs(a - b) / max(abs(a), abs(b))


report += ["## Agreement of results", "", "| Task | Items | Identical | Note |", "|---|---|---|---|"]

for task in TEXT_TASKS:
    if not have(task):
        continue
    rust, py = lines("rust", task), lines("py", task)
    same = sum(r == p for r, p in zip(rust, py))
    bad = [i for i, (r, p) in enumerate(zip(rust, py)) if r != p][:2]
    note = "; ".join(f"line {i}: rust `{rust[i][:60]}` / py `{py[i][:60]}`" for i in bad)
    if len(rust) != len(py):
        note = f"line counts differ: rust {len(rust)}, py {len(py)}. " + note
    report.append(f"| {task} | {len(py)} | {same} ({same / len(py):.2%}) | {note} |")

if have("qed"):
    rust, py = lines("rust", "qed"), lines("py", "qed")
    diffs = [diff(float(r), float(p))[0] for r, p in zip(rust, py)]
    exact = sum(d == 0 for d in diffs)
    report.append(f"| qed | {len(py)} | {exact} ({exact / len(py):.2%}) | max abs diff {max(diffs):.3g} |")

if have("descriptors"):
    rust, py = lines("rust", "descriptors"), lines("py", "descriptors")
    names = py[0].split("\t")
    note = "" if rust[0] == py[0] else "DESCRIPTOR NAMES OR ORDER DIFFER. "
    total = exact = 0
    worst = (0.0, "")
    for r, p in zip(rust[1:], py[1:]):
        for name, a, b in zip(names, r.split("\t"), p.split("\t")):
            rel = diff(num(a), num(b))[1]
            total += 1
            exact += rel == 0
            worst = max(worst, (rel, name))
    note += f"{len(names)} descriptors; max rel diff {worst[0]:.3g} ({worst[1]})"
    report.append(f"| descriptors | {total} values | {exact} ({exact / total:.2%}) | {note} |")

if have("embed"):
    rust, py = lines("rust", "embed"), lines("py", "embed")
    same = sum(r == p for r, p in zip(rust, py))
    worst, status_differs = 0.0, 0
    for r, p in zip(rust, py):
        a, b = r.split(), p.split()
        if a[0] != b[0] or len(a) != len(b):
            status_differs += 1
            continue
        worst = max([worst] + [diff(float(x), float(y))[0] for x, y in zip(a[1:], b[1:])])
    note = f"max coordinate diff {worst:.3g} A; status differs for {status_differs}; failed to embed: {py.count('FAIL')}"
    report.append(f"| embed | {len(py)} | {same} ({same / len(py):.2%}) | {note} |")


def timings(side):
    best = {}
    for path in glob.glob(f"out/{side}/timings*.tsv"):
        with open(path) as f:
            for row in filter(None, f.read().split("\n")):
                name, _, secs, n = row.split("\t")
                best[name] = (min(float(secs), best.get(name, (math.inf,))[0]), int(n))
    return best


rust, py = timings("rust"), timings("py")
report += [
    "",
    "## Timings (best of 3 runs)",
    "",
    "| Task | Items | Python, s | Rust, s | Rust faster by | Python, us/item | Rust, us/item |",
    "|---|---|---|---|---|---|---|",
]
for name, (py_secs, n) in py.items():
    if name not in rust:
        continue
    rust_secs = rust[name][0]
    report.append(
        f"| {name} | {n} | {py_secs:.3f} | {rust_secs:.3f} | {py_secs / rust_secs:.2f}x "
        f"| {py_secs / n * 1e6:.1f} | {rust_secs / n * 1e6:.1f} |"
    )

if os.path.exists("out/machine.txt"):
    with open("out/machine.txt") as f:
        report = ["## Machine", "", "```", f.read().strip(), "```", ""] + report
text = f"# rdkit-cxx 2026.9.2 (Rust) vs RDKit {rdkit.__version__} (Python)\n\n" + "\n".join(report) + "\n"
with open("results.md", "w") as f:
    f.write(text)
print(text)
