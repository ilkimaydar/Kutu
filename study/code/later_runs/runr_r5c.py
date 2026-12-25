"""Runs of the revision (plan: PLAN_R1.md): rivals with packed pages, filled caches and the full stream of requests, on the data, queries and memory sizes of BOX-S1a, S1b and S3.
usage: runr.py BIN DATADIR OUTDIR "stage:set,stage:set,..." --threads T [--stop MINUTES]
from_S.json holds, for every set, the memory of our index at each budget and the caches of the two indexes without codes, as those runs had them, and the checksums of boxes and queries, which must be the same.
stream   GBIF: the test file becomes the whole newer part of the list in the order of time, with every repeated request behind its first one; which = place of the 983 requests that are counted in the tables
main     R-tree with packed leaves and block index without codes, page caches filled up after the log (mean of five random fillings) and as the log left them; CR-tree, query-driven blocks, zone maps and byte scan with packed pages
         and the same cache; settings of the block index and of the published methods by the second half of the log on about one million boxes
curve    the two indexes without codes at the other budgets (sets that have them)
own      our index, blocks by the price and along the Hilbert curve, asked the same queries (only after stream: the numbers for the 983 requests stand already in BOX-S1a)
split    our codes with a fifth of the memory as a page cache"""
import argparse, json, os, struct, subprocess, threading, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
A = argparse.ArgumentParser(allow_abbrev=False); [A.add_argument(x) for x in ("bin", "data", "out", "plan")]; A.add_argument("--threads", type=int, default=2); A.add_argument("--stop", type=float, default=23.0); A.add_argument("--fill", type=int, default=5)
a = A.parse_args(); os.makedirs(a.out, exist_ok=True); T0 = float(os.environ.get("JOB_T0", time.time())); left = lambda: a.stop * 60 - (time.time() - T0); COL = 24; FIX = json.load(open("from_S.json")); P = lambda s, e: os.path.join(a.data, s + e)
res = dict(sets={}, facts={}, stages=[], stopped=[], failed=[], from_S=FIX, fill=a.fill); arrays, lock, log = {}, threading.Lock(), open(os.path.join(a.out, "tuning.txt"), "w", buffering=1)
def say(*x): print(f"[{time.time() - T0:6.0f} s]", *x, flush=True)
def save():
    with lock: res["seconds"] = round(time.time() - T0); json.dump(res, open(os.path.join(a.out, "result.json"), "w")); np.savez_compressed(os.path.join(a.out, "per_query.npz"), **arrays)
SHOW = (("bytes", "mem_bytes_per_box"), ("disk", "row_bytes_per_box"), ("open", "open"), ("pages", "prof_pages"), ("near", "near"), ("before", "packed_pages"), ("near", "packed_near"), ("cols", "col_pages"), ("near", "col_near"), ("fetch", "either_pages"), ("s", "code_build_s"))
KEEP = ("method", "n", "d", "queries", "bits_per_box", "mem_bytes_per_box", "dir_bytes_per_box", "row_bytes_per_box", "col_bytes_per_box", "prof_pages", "prof_joined", "near", "packed_pages", "packed_joined", "packed_near", "col_pages", "col_joined", "col_near", "either_pages", "either_joined", "either_near", "open", "wrong", "kept", "code_build_s", "order_s", "price", "answers")
def bb(s, methods, tag, threads, box=None, **o):
    """one run of the program; ended 80 s after the time limit, what is complete by then is kept"""
    methods = list(dict.fromkeys(methods)); box = box or s
    if left() < 10 or not methods: say("no time left:", tag); return [], {}
    nq = int(np.fromfile(P(box, ".te"), "<i8", 1)[0]); pq = P(tag, ".pq"); od = P("orders_", box); os.makedirs(od, exist_ok=True); t0 = time.time()
    base = dict(out=pq, maxtrain=2048, reps=0, prof=1, dir=a.data, tune_blocks=2048, orderdir=od, tunefile=od + ".tuned", fill=a.fill); base.update(o); cmd = [a.bin, P(box, ".box"), P(box, ".tr"), P(box, ".te"), ",".join(methods)] + [f"{k}={v}" for k, v in base.items() if v is not None]; R = []
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=dict(os.environ, OMP_NUM_THREADS=str(threads))); w = threading.Timer(max(5, left() + 80), p.kill); w.start()
    for l in p.stdout:
        if not l.startswith("{"): log.write(tag + " | " + l); l.startswith(("zone ", "kit packed ")) or say("   ", l.rstrip()[:200]); continue
        r = json.loads(l); r = {k: r[k] for k in KEEP if k in r}; R.append(r); say(f"{box:11s} {r['method']:30s}", " ".join(f"{k} {r[v]:.5g}" for k, v in SHOW if r.get(v)), r.get("kept", ""), "wrong", r["wrong"])
    rc = p.wait(); w.cancel(); raw = np.fromfile(pq) if os.path.exists(pq) else np.zeros(0); k = min(len(R), len(raw) // (nq * COL)); Q = raw[: k * nq * COL].reshape(k, nq, COL)
    if rc: (res["stopped"] if rc == -9 else res["failed"]).append([s, tag, rc, k, len(methods)]); say("STOPPED BY THE TIME LIMIT" if rc == -9 else "FAILED", tag, rc, f"{k} of {len(methods)} complete")
    say(f"   {tag}: {k} methods, {time.time() - t0:.0f} s"); return R[:k], {m: Q[i] for i, m in enumerate(methods[:k])}
def dt(d): return np.dtype([("pred", "u1"), ("has", "u1", (d,)), ("a", "<f4", (d,)), ("b", "<f4", (d,))])
def rq(p): d = int(np.fromfile(p, "<i8", 2)[1]); return np.fromfile(p, dt(d), offset=16)
def wq(p, q):
    with open(p, "wb") as f: np.array([len(q), q["has"].shape[1]], "<i8").tofile(f); q.tofile(f)
CNT = {}
def add(s, R, z, cached=True):
    """per query: pages, requests (neighbours together; gaps up to 128 KB read along); for caches also as the log left them (suffix 0); answers against the count of the loader, which is a program of its own"""
    res["sets"].setdefault(s, []).extend(R)
    for m, v in z.items():
        if cached: names = (("pages", 7), ("joined", 8), ("near", 12), ("pages0", 14), ("joined0", 15), ("near0", 19)) + ((("fetch", 10), ("fnear", 13), ("fetch0", 17), ("fnear0", 20)) if ":packed:" in m else ())
        elif ":k:" in m: names = (("pages", 7), ("joined", 8), ("near", 12))
        else: names = (("rpages", 14), ("rnear", 19), ("cpages", 21), ("cnear", 23))
        for nm, c in names: arrays[f"{s}|{m}|{nm}"] = v[:, c].astype(np.float32)
        if s in CNT and (m[0] == "K" or not cached): bad = int((v[:, 6].astype(np.int64) != CNT[s]).sum()); res.setdefault("answers_that_differ", {})[f"{s}|{m}"] = bad; bad and say("ANSWERS DIFFER", s, m, bad)
def facts(s):
    F = json.load(open(P(s, ".json"))); G = FIX[s]; same = dict(boxes=F["sha256"] == G["sha256"], queries=F["sha256_test"] == G["sha256_test"], n=F["n"] == G["n"]); res["facts"][s] = dict(n=F["n"], d=F["d"], train=F["train"], test=F["test"], sha256=F["sha256"], sha256_test=F["sha256_test"], same_as_before=same); say(s, "same boxes and queries as before:", same); return F
def stream(s):
    F = facts(s); J = json.load(__import__("gzip").open("gbif_queries.json.gz", "rt"))["queries"]; q = rq(P(s, ".te")); m = np.array([r[5] for r in J[len(J) - len(q):]]) if len(J) >= len(q) else np.ones(len(q), int)
    ix = np.repeat(np.arange(len(q)), m); first = np.r_[True, ix[1:] != ix[:-1]]; wq(P(s, ".te"), q[ix]); at = np.flatnonzero(first)[::3]; u = np.array(F["groups_test"])
    arrays[f"{s}|which"], arrays[f"{s}|request"], arrays[f"{s}|first"], arrays[f"{s}|unit"] = at.astype(np.int32), ix.astype(np.int32), first, u[ix].astype(np.int32); CNT[s] = np.array(F["answers_test"])[ix]
    res["facts"][s].update(stream=len(ix), different=len(q), counted=len(at), repeated=int(len(ix) - len(q))); say(f"{s}: stream of {len(ix)} requests, {len(q)} different, {len(at)} counted in the tables")
def sample(s, n, d):
    step = -(-n // (20_000 if os.environ.get("BOX_SMALL") == "1" else 1_000_000)); m = np.memmap(P(s, ".box"), np.float32, "r", 16, (n, 2 * d))[::step]; t = s + "_s"
    with open(P(t, ".box"), "wb") as f: np.array([len(m), d], np.int64).tofile(f); [np.asarray(m[i:i + (1 << 18)]).tofile(f) for i in range(0, len(m), 1 << 18)]
    if not os.path.exists(P(t, ".tr")): os.link(P(s, ".tr"), P(t, ".tr"))
    raw = open(P(s, ".te"), "rb").read(16 + 8 * (1 + 9 * d)); open(P(t, ".te"), "wb").write(struct.pack("<qq", min(8, (len(raw) - 16) // (1 + 9 * d)), d) + raw[16:]); return t
ZN = {}
def main(s):
    F = json.load(open(P(s, ".json"))); G = FIX[s]; s in res["facts"] or facts(s); n, d = F["n"], F["d"]
    if s not in CNT and "answers_test" in F and len(F["answers_test"]) == F["test"]: CNT[s] = np.array(F["answers_test"])
    if f"{s}|unit" not in arrays: arrays[f"{s}|unit"] = np.array(F["groups_test"], np.int32)
    ref = {}
    if s not in CNT: ref = dict(reffile=P(s, ".ref")); bb(s, ["R:packed:64"], "a_" + s, a.threads, brute=1, **ref)                                    # the gull tracks have no count of the loader: a count over all boxes here
    SS = [str(G["S2"]), str(G["S4"])]; mem = {S: G["memory"][S] for S in SS}; per = 8 * 4096 / G["L"]; big = n > (5_000 if os.environ.get("BOX_SMALL") == "1" else 2_000_000); th = max(1, a.threads // 4)
    def none():
        add(s, *bb(s, [G["bare"][S]["tree"] for S in SS], "c_" + s, 2 * th, **ref)); save(); zs = [f"Z:zone:{mem[S]:.3f}" for S in SS]
        if big:
            R, _ = bb(s, zs, "zs_" + s, 2 * th, box=sample(s, n, d)); k = {r["method"]: r["kept"].split(";")[0].split(":") for r in R}; zs = [f"{z}:{k[z][0]}:0:{k[z][2]}" for z in zs if z in k]
        ZN[s] = zs; add(s, *bb(s, zs, "z_" + s, 2 * th, **ref)); save()
    def kit(m, extra): add(s, *bb(s, [f"K:{m}:{mem[S] + extra:.3f}" for S in SS], f"k_{m}_{s}", th, kitpack=1, perpage=round(per, 1), **ref)); save()
    with ThreadPoolExecutor(5) as ex: [j.result() for j in [ex.submit(none), ex.submit(kit, "zonemap", 0), ex.submit(kit, "qdtree", 0), ex.submit(kit, "crtree", 0), ex.submit(kit, "colscan8", 2 * d)]]
def curve(s):
    G = FIX[s]; o = [S for S in G["bare"] if int(S) not in (G["S2"], G["S4"])]; add(s, *bb(s, [G["bare"][S]["tree"] for S in o], "cc_" + s, a.threads)); form = ZN[s][0].split(":")[3:] if ZN.get(s) else []; add(s, *bb(s, [":".join([f"Z:zone:{G['memory'][S]:.3f}", *form]) for S in o], "zc_" + s, a.threads))
def full(s):
    """PLAN_R5c.md: the two indexes without codes with the memory of the last two budgets of Fig. 3 plus the directory of our index, and once more with the memory of BOX-R1b"""
    facts(s); G = FIX[s]; ref = dict(reffile=P(s, ".ref")); R0, _ = bb(s, ["R:packed:64"], "a_" + s, a.threads, brute=1, **ref); own_dir = round(G["memory"]["179"] - float(G["bare"]["179"]["tree"].split(":")[3]), 3); arrays[f"{s}|unit"] = np.array(json.load(open(P(s, ".json")))["groups_test"], np.int32)
    M = [G["memory"]["179"]] + [(S + 5.17) / 8 for S in (179, 238)]; add(s, *bb(s, [f"R:packed:64:{m - own_dir:.3f}" for m in M], "ff_" + s, a.threads, **ref)); add(s, *bb(s, [f"Z:zone:{m:.3f}" for m in M], "fz_" + s, a.threads, **ref)); res["memory_bytes"] = M; save()
def own(s): G = FIX[s]; [add(s, *bb(s, [f"{t}:auto:{S}:b" for S in (G["S2"], G["S4"])], f"o{t}_{s}", a.threads, fill=0), cached=False) for t in "PH"]; save()
def split(s):
    G = FIX[s]
    for t in "HP":
        M = [f"{t}:auto:{round(.8 * S)}:k:{(S - round(.8 * S)) / 8:.4f}" for S in (G["S4"], G["S2"])]; add(s, *bb(s, M, f"s{t}_{s}", a.threads, cols=0), cached=False); save()
for step in [x for x in a.plan.split(",") if x]:
    st, s = step.split(":"); t0 = time.time()
    if left() < 20: say("SKIPPED", step); res["stages"].append([step, "skipped", round(time.time() - T0)]); save(); continue
    say("==", step, f"{left():.0f} s left")
    try: globals()[st](s); res["stages"].append([step, round(time.time() - t0), round(time.time() - T0)])
    except Exception as x: import traceback; traceback.print_exc(); res["failed"].append([step, repr(x)[:300]]); res["stages"].append([step, "failed", round(time.time() - T0)])
    save()
res["wrong"] = {s: sum(r.get("wrong", 0) for r in R) for s, R in res["sets"].items()}; save(); say("wrong answers:", res["wrong"], "answer counts that differ from the loader:", {k: v for k, v in res.get("answers_that_differ", {}).items() if v}, "stopped:", res["stopped"], "failed:", res["failed"]); say("stages:", res["stages"]); say("done")
