#!/usr/bin/env python3
"""Checks the software: self test, sources equal to those of the experiments, every published method against a loop over all boxes, tables and figures from the result files.
Four to six minutes, most of it for the compiler."""
import importlib
import os
import pkgutil
import subprocess
import sys
import tempfile

import numpy as np

ROOT = os.path.dirname(os.path.abspath(__file__))
DONE = []


def check(name, good, more=""):
    DONE.append(bool(good))
    print(f"{'PASS' if good else 'FAIL'}  {name} {more}", flush=True)


def run(*cmd, cwd=ROOT):
    return subprocess.run([sys.executable, "-B", *cmd], cwd=cwd, capture_output=True, text=True, env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))


def text(*p):
    with open(os.path.join(ROOT, *p), encoding="utf-8") as f:
        return f.read()


def _near(a, b):
    """the same cells; numbers may differ in the last digits from one version of Python or numpy to the next"""
    A, B = ([line.rstrip("\n").split(",") for line in open(p, encoding="utf-8")] for p in (a, b))
    if len(A) != len(B) or any(len(x) != len(y) for x, y in zip(A, B)):
        return False
    for x, y in ((p, q) for u, v in zip(A, B) for p, q in zip(u, v) if p != q):
        try:
            if abs(float(x) - float(y)) > 1e-6 * max(1, abs(float(y))):
                return False
        except ValueError:
            return False
    return True


def main():
    r = run("-m", "kutu.selftest")
    check("self test", r.returncode == 0, r.stdout.strip().split("\n")[-1] + r.stderr[-400:])
    r = run("sync_metadata.py", "--check")
    check("name, author, version and addresses are the same in all files", r.returncode == 0, r.stdout.strip())
    import kutu as package
    names = [m.name for m in pkgutil.walk_packages(package.__path__, "kutu.") if not m.name.endswith("selftest")]
    check("every module of the package can be loaded", all(importlib.import_module(n) for n in names), f"{len(names)} modules")
    r = run("-m", "pytest", "-q", "-p", "no:cacheprovider", "tests")
    check("the index against brute force on small sets that hypothesis draws", r.returncode == 0, r.stdout.strip().split("\n")[-1] + (r.stdout[-800:] if r.returncode else ""))
    files = ["boxbits.hpp", "bbcli.cpp", *sorted("kit/" + f for f in os.listdir(os.path.join(ROOT, "study", "code", "kit")))]
    mine, theirs = ({f: text(*folder, f).split("\n") for f in files} for folder in (("kutu", "engine"), ("study", "code")))
    same = [f for f in files if mine[f] == theirs[f]]
    index = [(a, b) for a, b in zip(mine["boxbits.hpp"], theirs["boxbits.hpp"]) if a != b]      # the package adds up the pages of a trial in whole numbers, so that every run chooses the same of two settings that are level
    check("C++ sources equal those of the experiments, but for the sum of a trial in boxbits.hpp", set(files) - set(same) == {"boxbits.hpp"} and len(index) == 4 and len(mine["boxbits.hpp"]) == len(theirs["boxbits.hpp"]) and all("pages" in a and "pages" in b for a, b in index),
          f"{len(same)} files equal, {len(index)} lines changed in one")
    g = np.random.default_rng(5)
    low = g.random((30_000, 4), dtype=np.float32)
    high = low + g.exponential(0.01, low.shape).astype(np.float32)
    ask = lambda k: [{0: (x, x + 0.03), 3: (y, y + 0.1)} for x, y in g.random((k, 2))]      # noqa: E731
    log, later = ask(120), ask(60)
    for relation in ("intersects", "inside"):
        R = package.compare(low, high, log, later, bits=32, relation=relation)
        check(f"{relation}: {len(R)} methods against a loop over all boxes", len(R) == len(package.METHODS) and not any(r["wrong answers"] for r in R), "; ".join(f"{r['method']} {r['pages per query']:.1f}" for r in R) + " pages per query")
    lib = package.Index(low, high, log, bits=32).search(later, ids=False)
    check("the library finds as many boxes as the loop", abs(lib.counts.mean() - _answers(package, low, high, log, later)) < 0.006, f"{lib.counts.mean():.2f} boxes per query")
    with tempfile.TemporaryDirectory() as d:
        r = run("export_kutu_tables.py", "--out", d)
        check("tables", r.returncode == 0 and os.path.getsize(os.path.join(d, "tables.md")) > 300, r.stdout.strip())
        check("tables equal the stored ones", open(os.path.join(d, "tables.md"), encoding="utf-8").read() == text("results_kutu", "tables", "tables.md"))
    with tempfile.TemporaryDirectory() as d:
        r = subprocess.run(["bash", os.path.join(ROOT, "study", "code", "later_runs", "evaluate.sh"), d], capture_output=True, text=True, env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PATH=os.path.dirname(sys.executable) + os.pathsep + os.environ["PATH"]))
        there = sorted(f for f in os.listdir(os.path.join(ROOT, "study", "results", "csv_later")) if f.endswith(".csv"))
        same = [f for f in there if os.path.isfile(os.path.join(d, "csv", f)) and _near(os.path.join(d, "csv", f), os.path.join(ROOT, "study", "results", "csv_later", f))]
        check("all tables of the evaluation again from the raw counts", r.returncode == 0 and len(same) == len(there) > 30, f"{len(same)} of {len(there)} files equal the stored ones" + (r.stderr[-400:] if r.returncode else ""))
        r = run("plot_kutu_figures.py", "--out", d)
        check("figures", r.returncode == 0, f"{sum(f.endswith('.pdf') for f in os.listdir(d))} drawn" + (r.stdout[-600:] + r.stderr[-600:] if r.returncode else ""))
    print(f"{sum(DONE)} of {len(DONE)} checks passed")
    return 0 if all(DONE) else 1


def _answers(package, low, high, log, later):
    """boxes per query by the loop, in double precision"""
    l, h = low.astype(float), high.astype(float)
    return float(np.mean([np.logical_and.reduce([(l[:, j] <= b) & (h[:, j] >= a) for j, (a, b) in q.items()]).sum() for q in later]))


if __name__ == "__main__":
    sys.exit(main())
