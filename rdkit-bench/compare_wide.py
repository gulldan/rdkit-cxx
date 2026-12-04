"""Compares out/rust with out/py in the current folder, for every task either side wrote.

Prints three Markdown tables: agreement of the outputs, timings, and memory (peak RSS of each side from
`peak_rss.py`, and the Rust side's RSS after each round of the same work repeated in one process).
"""

import glob
import math
import os
import re
import struct


def lines(path):
    with open(path, encoding="utf-8", newline="") as f:
        return f.read().split("\n")[:-1]


def number(token):
    """A float written in decimal or, by fbits, as the 16 hex digits of its bits; None for other text."""
    try:
        if re.fullmatch(r"[0-9a-f]{16}", token):
            return struct.unpack(">d", bytes.fromhex(token))[0]
        return float(token)
    except ValueError:
        return None


def difference(a, b):
    """Relative difference of two lines that differ as text: 0 if every token is the same number written
    differently (1e-05 and 1e-5), inf if a token differs and is not a number."""
    xs, ys = a.split(), b.split()
    if len(xs) != len(ys):
        return math.inf
    worst = 0.0
    for x, y in zip(xs, ys):
        if x == y:
            continue
        p, q = number(x), number(y)
        if p is None or q is None:
            return math.inf
        if p != q and not (math.isnan(p) and math.isnan(q)):
            worst = max(worst, abs(p - q) / max(abs(p), abs(q)))
    return worst


def clip(text):
    return text if len(text) <= 70 else text[:67] + "..."


def agreement():
    out = ["| Task | Items | Identical | Note |", "|---|---|---|---|"]
    names = {os.path.basename(p)[:-4] for p in glob.glob("out/*/*.txt")}
    for task in sorted(n for n in names if not n.startswith(("mem_", "rss_"))):
        paths = [f"out/{side}/{task}.txt" for side in ("rust", "py")]
        if not all(map(os.path.exists, paths)):
            missing = "Rust" if not os.path.exists(paths[0]) else "Python"
            out.append(f"| {task} | | | NO OUTPUT FROM {missing.upper()} |")
            continue
        rust, py = map(lines, paths)
        diffs = [(i, difference(r, p)) for i, (r, p) in enumerate(zip(rust, py)) if r != p]
        bad = [(i, d) for i, d in diffs if d > 0]
        notes = []
        if len(rust) != len(py):
            notes.append(f"line counts differ: rust {len(rust)}, py {len(py)}")
        if task == "bad":
            status = sum(r.split(" ", 1)[0] != p.split(" ", 1)[0] for r, p in zip(rust, py))
            notes.append(f"parses on one side only: {status}")
        numeric = [d for _, d in bad if d < math.inf]
        if numeric:
            notes.append(f"{len(numeric)} lines differ only in numbers, max rel diff {max(numeric):.3g}")
        notes += [f"line {i}: rust `{clip(rust[i])}` / py `{clip(py[i])}`" for i, _ in bad[:2]]
        same = min(len(rust), len(py)) - len(bad)
        out.append(f"| {task} | {len(py)} | {same} ({same / max(len(py), 1):.2%}) | {'; '.join(notes)} |")
    return out


def timings(side):
    best = {}
    for path in glob.glob(f"out/{side}/timings*.tsv"):
        for row in filter(None, lines(path)):
            name, _, secs, n = row.split("\t")
            best[name] = (min(float(secs), best.get(name, (math.inf,))[0]), int(n))
    return best


def timing():
    out = [
        "| Task | Items | Python, s | Rust, s | Rust faster by | Python, us/item | Rust, us/item |",
        "|---|---|---|---|---|---|---|",
    ]
    rust, py = timings("rust"), timings("py")
    for name, (py_secs, n) in sorted(py.items()):
        if name in rust:
            secs = rust[name][0]
            out.append(
                f"| {name} | {n} | {py_secs:.3f} | {secs:.3f} | {py_secs / secs:.2f}x "
                f"| {py_secs / n * 1e6:.1f} | {secs / n * 1e6:.1f} |"
            )
    return out


def peak_mb(path):
    if not os.path.exists(path):
        return None
    with open(path) as f:
        text = f.read()
    ended = re.search(r"Command terminated by signal (\d+)|Exit status: ([1-9]\d*)", text)
    if ended:
        return f"signal {ended[1]}" if ended[1] else f"exit {ended[2]}"
    return int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", text)[1]) / 1024


def memory():
    out = [
        "| Task | Python peak, MB | Rust peak, MB | Rust / Python | Rust RSS after rounds 1, 2, 5, 10, MB | Growth per round, at most, MB |",
        "|---|---|---|---|---|---|",
    ]
    for path in sorted(glob.glob("out/py/mem_*.txt")):
        task = os.path.basename(path)[4:-4]
        py, rust = peak_mb(path), peak_mb(f"out/rust/mem_{task}.txt")
        show = [f"{v:.0f}" if isinstance(v, float) else str(v) for v in (py, rust)]
        ratio = f"{rust / py:.2f}" if isinstance(py, float) and isinstance(rust, float) else ""
        rounds, growth = "", ""
        if os.path.exists(f"out/rust/rss_{task}.txt"):
            rss = [int(row.split()[1]) / 1024 for row in lines(f"out/rust/rss_{task}.txt")]
            rounds = ", ".join(f"{rss[i]:.0f}" for i in (0, 1, 4, 9) if i < len(rss))
            # glibc now and then returns freed memory, so a round can end lower: the highest later round counts.
            if len(rss) > 1:
                growth = f"{(max(rss[1:]) - rss[0]) / (len(rss) - 1):+.1f}"
        out.append(f"| {task} | {show[0]} | {show[1]} | {ratio} | {rounds} | {growth} |")
    return out


print("\n".join(["## Agreement of results", ""] + agreement()))
print("\n".join(["", "## Timings (best of 3 runs)", ""] + timing()))
print("\n".join(["", "## Memory", ""] + memory()))
