"""Counts for PLAN_S6.md: how much of the design step on the GBIF records comes from records that lack a value. usage: runs4.py DATADIR OUTDIR --threads T [--stop MINUTES]
control    our own records: two rows of our index have to come out as stored (control.json)
gbifW      all records of the manuscript; only the mark of a missing value differs (marks.py), so that days and taxa are whole numbers. Our log and its 983 test requests, at 23 and 46 bits per box: our index by price and along a Hilbert curve, both rules with one weight per
           dimension in the three orders of the manuscript, and the learned weight on our blocks by price. Answers against a count over all boxes.
The program (bbcli, boxbits.hpp) is that of BOX-S2c_packing_order and BOX-S3_second_sample, unchanged. Stored: pages and read operations per request. No ratio is computed here."""
import argparse, hashlib, json, os, subprocess, threading, time
import numpy as np
A = argparse.ArgumentParser(allow_abbrev=False); [A.add_argument(x) for x in ("data", "out")]; A.add_argument("--threads", type=int, default=2); A.add_argument("--stop", type=float, default=30.0); a = A.parse_args(); os.makedirs(a.out, exist_ok=True)
T0 = float(os.environ.get("JOB_T0", time.time())); left = lambda: a.stop * 60 - (time.time() - T0); COL = 24; P = lambda s, e="": os.path.join(a.data, s + e); res = dict(facts={}, rows=[], checks={}, stages=[], stopped=[], failed=[]); arrays = {}
def say(*x): print(f"[{time.time() - T0:6.0f} s]", *x, flush=True)
def save(): res["seconds"] = round(time.time() - T0); json.dump(res, open(os.path.join(a.out, "result.json"), "w")); np.savez_compressed(os.path.join(a.out, "per_query.npz"), **arrays)
KEEP = ("method", "n", "d", "queries", "bits_per_box", "mem_bytes_per_box", "dir_bytes_per_box", "row_bytes_per_box", "answers", "open", "price", "prof_pages", "packed_pages", "packed_near", "col_pages", "col_near", "wrong", "kept", "code_build_s")
SHOW = (("bits", "bits_per_box"), ("bytes", "mem_bytes_per_box"), ("open", "open"), ("rows", "packed_pages"), ("cols", "col_pages"), ("s", "code_build_s"))
def bb(s, methods, tag, **o):
    if left() < 10: say("no time left:", tag); res["stopped"].append(tag); return [], {}
    nq = int(np.fromfile(P(s, ".te"), "<i8", 1)[0]); pq = P(tag, ".pq"); od = P("orders_" + s); os.makedirs(od, exist_ok=True); base = dict(out=pq, maxtrain=2048, reps=0, prof=1, dir=a.data, tune_blocks=2048, orderdir=od, tunefile=od + ".tuned"); base.update(o); R = []; t0 = time.time()
    p = subprocess.Popen(["./bbcli", P(s, ".box"), P(s, ".tr"), P(s, ".te"), ",".join(methods)] + [f"{k}={v}" for k, v in base.items()], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=dict(os.environ, OMP_NUM_THREADS=str(a.threads))); w = threading.Timer(max(5, left() + 80), p.kill); w.start()
    for l in p.stdout:
        if not l.startswith("{"): say("   ", tag, "|", l.rstrip()[:200]); continue
        r = json.loads(l); r = {k: r[k] for k in KEEP if k in r}; R.append(r); say(f"{tag:10s} {r['method']:16s}", " ".join(f"{k} {r[v]:.5g}" for k, v in SHOW if r.get(v)), r.get("kept", ""), "wrong", r["wrong"])
    rc = p.wait(); w.cancel(); raw = np.fromfile(pq) if os.path.exists(pq) else np.zeros(0); k = min(len(R), len(raw) // (nq * COL)); Q = raw[: k * nq * COL].reshape(k, nq, COL)
    if rc: (res["stopped"] if rc == -9 else res["failed"]).append([tag, rc, k, len(methods)]); say("STOPPED BY THE TIME LIMIT" if rc == -9 else "FAILED", tag, rc)
    say(f"   {tag}: {k} of {len(methods)} rows, {time.time() - t0:.0f} s"); res["stages"].append([tag, k, len(methods), round(time.time() - t0)]); return R[:k], {m: Q[i] for i, m in enumerate(methods[:k])}
def dt(d): return np.dtype([("pred", "u1"), ("has", "u1", (d,)), ("a", "<f4", (d,)), ("b", "<f4", (d,))])
def third(s, t):
    """the test requests of the manuscript: every third one of the newer 70 percent"""
    d = json.load(open(P(s, ".json")))["d"]; q = np.fromfile(P(s, ".te"), dt(d), offset=16)[::3]
    for e in (".box", ".tr"): os.path.exists(P(t, e)) or os.link(P(s, e), P(t, e))
    with open(P(t, ".te"), "wb") as f: np.array([len(q), d], "<i8").tofile(f); q.tofile(f)
C = json.load(open("control.json")); F = json.load(open(P("gbif8", ".json"))); same = {k: F[k] == C[k] for k in ("n", "sha256", "sha256_train", "sha256_test")}; third("gbif8", "gbif8c"); M = list(C["rows"]); R, z = bb("gbif8c", M, "control"); col = dict(fpages=7, rpages=14, rjoined=15, rnear=19, cpages=21, cjoined=22, cnear=23, fetch=18, fnear=20)
bad = [k for k, h in C["arrays"].items() if k.split("|")[1] not in z or hashlib.sha256(z[k.split("|")[1]][:, col[k.split("|")[2]]].astype(np.int32).tobytes()).hexdigest() != h]; res["checks"]["control"] = dict(same_data=same, rows=len(R), arrays=len(C["arrays"]), different=bad)
say("CHECK control: same records and requests as in the paper:", same, "| stored rows of our index:", len(C["arrays"]) - len(bad), "of", len(C["arrays"]), "arrays equal", "PASS" if not bad and all(same.values()) else "FAIL"); save()
K = json.load(open(P("gbifW", ".json"))); res["facts"] = {k: v for k, v in K.items()}; third("gbifW", "gbifWc"); ref = dict(reffile=P("gbifWc", ".ref")); S = (23, 46)
for tag, ms, o in (("ours_P", [f"P:auto:{b}:b" for b in S], dict(brute=1)), ("ours_H", [f"H:auto:{b}:b" for b in S], {}), ("rule_H", [f"H:{m}:{b}:b" for b in S for m in ("col2", "rot2")], {}), ("rule_P", [f"P:col2:{b}:b" for b in S], {}), ("rule_B", [f"B:{m}:{b}:b" for b in S for m in ("col2", "rot2")], {}), ("rule_R", [f"R:{m}:{b}:b" for b in S for m in ("col2", "rot2")], {})):
    R, z = bb("gbifWc", ms, tag, **ref, **o); res["rows"] += R
    for m, v in z.items():
        for n, c in (("rpages", 14), ("rnear", 19), ("cpages", 21), ("cnear", 23)): x = np.rint(v[:, c]); assert np.abs(x - v[:, c]).max() < 1e-6; arrays[f"gbifW|{m}|{n}"] = x.astype(np.int32)
        arrays["gbifW|answers"] = v[:, 6].astype(np.int32)
    save()
res["wrong"] = sum(r["wrong"] for r in res["rows"]); save(); say("rows", len(res["rows"]), "of 18 | wrong answers", res["wrong"], "| stopped", res["stopped"], "failed", res["failed"]); say("done")
