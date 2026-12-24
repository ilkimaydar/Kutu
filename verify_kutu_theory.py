#!/usr/bin/env python3
"""Checks the statements behind the method by numbers with the programs of the experiments (study/theory/check_theory*.py), and the index against brute force with its own test
program (study/code/bbtest.cpp). Two to three minutes, half of it for the compiler."""
import os
import re
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.abspath(__file__))
SAYS = {"check_theory.py": "cost of separate codes, sizes of steps, wrong weights, length of the second corner", "check_theory2.py": "whole-number allocation against the relaxed optimum, sorted sides",
        "check_theory3.py": "closed forms of the savings", "check_theory4.py": "limits of the savings against simulation", "check_theory5.py": "one side per page never reads more than the share of the sides asks for"}


def main():
    bad = 0
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OMP_NUM_THREADS=str(min(4, os.cpu_count() or 1)))
    with tempfile.TemporaryDirectory() as d:
        for f, what in SAYS.items():
            r = subprocess.run([sys.executable, "-B", os.path.join(ROOT, "study", "theory", f)], cwd=d, env=env, capture_output=True, text=True)
            cases = [int(next(x for x in m if x)) for m in re.findall(r"cases +(\d+)|instances (\d+)|(\d+) cases|(\d+) settings", r.stdout)]
            wrong = [int(x) for x in re.findall(r"violations +(\d+)", r.stdout)]
            good = r.returncode == 0 and not any(wrong) and "FAIL" not in r.stdout and ("PASS" in r.stdout.strip().split("\n")[-1] or bool(wrong))
            bad += not good
            print(f"{'PASS' if good else 'FAIL'}  {what}: {len(cases)} statements, {sum(cases):,} cases, {sum(wrong)} violations" + ("" if good else "\n" + r.stdout[-600:] + r.stderr[-600:]), flush=True)
        exe, src = os.path.join(d, "bbtest"), os.path.join(ROOT, "study", "code", "bbtest.cpp")
        r = subprocess.run([os.environ.get("CXX", "g++"), "-O3", "-march=native", "-std=c++17", "-fopenmp", "-pthread", "-w", "-o", exe, src], capture_output=True, text=True)
        out = subprocess.run([exe, "6"], env=env, capture_output=True, text=True).stdout.strip() if not r.returncode else r.stderr[-600:]
        good = not r.returncode and out.endswith("RESULT: PASS")
        out = next((x for x in out.split("\n") if x.startswith("checks ")), out)
        bad += not good
        print(f"{'PASS' if good else 'FAIL'}  index against brute force: {out[:200]}")
    print("all statements hold" if not bad else f"{bad} programs failed")
    return bad


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
