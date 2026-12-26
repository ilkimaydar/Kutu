"""Counts for the second sample of real GBIF requests (plan: PLAN_S3.md). usage: runs3.py DATADIR OUTDIR "stage:set,stage:set,..." --threads T [--stop MINUTES]
Sets, written by prep.py and second.py on the records of the manuscript (gbif8.box): gbifA (log: the logged year, test: the asked year) and gbifB (log: the year before, test: the logged year). Test requests stand in the order of time.
./bbcli    our codes and the other rules: the repeatable program of BOX-S2c_packing_order, unchanged
./bbcli_r  indexes without codes and published indexes with packed pages and filled caches: the program of BOX-R1a, unchanged
control    our own requests: two rows of our index have to come out as stored (control.json)
ours       our index, blocks grouped by price and along a Hilbert curve, at 46, 23 and 12 bits per box; its memory by price is the memory of every rival; answers against a count over all boxes, a random part against the loader
rules      equal bits and the two rules with one weight per dimension, three orders, three sizes
rivals     R-tree and block index without codes, CR-tree, zone maps, query-driven blocks: the memory of our index, a page cache that has seen the log, is filled up (mean of five fillings) and sees the test requests in the order of time
alone      our codes along the curve without the sorted side; older: eight older rules at 46 bits in two orders; whole: our index, the learned weight and the indexes without codes with the whole log in place of at most 2,048 of its requests
Stored: sums per calendar week for every row (weekly.npz) and pages per request for the main rows (per_query.npz). No ratio and no interval is computed here."""
import argparse, hashlib, json, os, struct, subprocess, threading, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
A = argparse.ArgumentParser(allow_abbrev=False); [A.add_argument(x) for x in ("data", "out", "plan")]; A.add_argument("--threads", type=int, default=2); A.add_argument("--stop", type=float, default=50.0)
a = A.parse_args(); os.makedirs(a.out, exist_ok=True); T0 = float(os.environ.get("JOB_T0", time.time())); left = lambda: a.stop * 60 - (time.time() - T0); SMALL = os.environ.get("BOX_SMALL") == "1"; COL, SIZES, L_ = 24, (46, 23, 12), 92.42; P = lambda s, e="": os.path.join(a.data, s + e)
MEM = {s: {int(b): v for b, v in m.items()} for s, m in json.load(open("mem.json"))["mem"].items()} if os.path.exists("mem.json") else {}      # BOX-S3b: memory of our index by price as BOX-S3 measured it (stage ours, not in this job)
MAIN = ("eqv", "rot2", "col2"); MORE = ("eqs", "iq", "asym", "atree", "var", "rotem", "all", "epr"); res = dict(sets={}, facts={}, stages=[], stopped=[], failed=[], checks={}); arrays, weekly, ST, lock = {}, {}, {}, threading.Lock()
def say(*x): print(f"[{time.time() - T0:6.0f} s]", *x, flush=True)
def save():
    with lock: res["seconds"] = round(time.time() - T0); json.dump(res, open(os.path.join(a.out, "result.json"), "w")); np.savez(os.path.join(a.out, "per_query.npz"), **arrays); np.savez(os.path.join(a.out, "weekly.npz"), **weekly)
SHOW = (("bits", "bits_per_box"), ("bytes", "mem_bytes_per_box"), ("dir", "dir_bytes_per_box"), ("open", "open"), ("pages", "prof_pages"), ("near", "near"), ("rows", "packed_pages"), ("cols", "col_pages"), ("s", "code_build_s"))
KEEP = ("method", "n", "d", "queries", "bits_per_box", "mem_bytes_per_box", "dir_bytes_per_box", "row_bytes_per_box", "answers", "open", "price", "prof_pages", "near", "packed_pages", "packed_near", "col_pages", "col_near", "wrong", "kept", "code_build_s", "order_s")
def bb(prog, s, methods, tag, threads=None, box=None, folder=None, **o):
    """one run of a program; ended 80 s after the time limit, what is complete by then is kept"""
    methods = list(dict.fromkeys(methods)); box = box or s
    if left() < 10 or not methods: say("no time left:", tag); return [], {}
    nq = int(np.fromfile(P(box, ".te"), "<i8", 1)[0]); pq = P(tag, ".pq"); od = P("orders_" + (folder or box) + ("_r" if prog.endswith("_r") else "")); os.makedirs(od, exist_ok=True); t0 = time.time()
    base = dict(out=pq, maxtrain=2048, reps=0, prof=1, dir=a.data, tune_blocks=2048, orderdir=od, tunefile=od + ".tuned"); base.update(o); cmd = [prog, P(box, ".box"), P(box, ".tr"), P(box, ".te"), ",".join(methods)] + [f"{k}={v}" for k, v in base.items()]; R = []
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=dict(os.environ, OMP_NUM_THREADS=str(threads or a.threads))); w = threading.Timer(max(5, left() + 80), p.kill); w.start()
    for l in p.stdout:
        if not l.startswith("{"): say("   ", tag, "|", l.rstrip()[:200]); continue
        r = json.loads(l); r = {k: r[k] for k in KEEP if k in r}; R.append(r); say(f"{tag:12s} {r['method']:24s}", " ".join(f"{k} {r[v]:.5g}" for k, v in SHOW if r.get(v)), r.get("kept", ""), "wrong", r["wrong"])
    rc = p.wait(); w.cancel(); raw = np.fromfile(pq) if os.path.exists(pq) else np.zeros(0); k = min(len(R), len(raw) // (nq * COL)); Q = raw[: k * nq * COL].reshape(k, nq, COL)
    if rc: (res["stopped"] if rc == -9 else res["failed"]).append([s, tag, rc, k, len(methods)]); say("STOPPED BY THE TIME LIMIT" if rc == -9 else "FAILED", tag, rc, f"{k} of {len(methods)} complete")
    say(f"   {tag}: {k} methods, {time.time() - t0:.0f} s"); return R[:k], {m: Q[i] for i, m in enumerate(methods[:k])}
CODE = (("rpages", 14), ("rnear", 19), ("cpages", 21), ("cnear", 23)); BARE = (("pages", 7), ("near", 12))                # whole boxes in a page, one side in a page; indexes with a cache: mean of five fillings
def add(s, R, z, names, per_query, mark=""):
    X = state(s)
    with lock:
        res["sets"].setdefault(s, []).extend(dict(r, mark=mark) if mark else r for r in R)
        for m, v in z.items():
            for nm, c in names:
                weekly[f"{s}|{m}{mark}|{nm}"] = np.bincount(X["ix"], v[:, c], X["U"])
                if nm in per_query: x = v[:, c] * (5 if names is BARE else 1); r = np.rint(x); assert np.abs(x - r).max() < 1e-2; arrays[f"{s}|{m}|{nm}" + ("5" if names is BARE else "")] = r.astype(np.int32)      # "5": five times the value, a whole number
def state(s):
    if s not in ST:
        F = json.load(open(P(s, ".json"))); wk, ix = np.unique(F["weeks"], return_inverse=True); ST[s] = dict(F=F, ix=ix, U=len(wk), mem=dict(MEM.get(s, {}))); weekly[s + "|week"], weekly[s + "|requests"] = wk, np.bincount(ix, minlength=len(wk))
        for k in ("limited", "first", "logged", "delivered"): arrays[f"{s}|{k}"] = np.array(F[k], np.int64 if k == "delivered" else np.int32)
        arrays[s + "|week"] = np.array(F["weeks"], np.int32); res["facts"][s] = {k: v for k, v in F.items() if k not in ("weeks", "limited", "delivered", "first", "logged", "check", "answers_check")}
    return ST[s]
def ranks(v): _, i, c = np.unique(v, return_inverse=True, return_counts=True); return (np.cumsum(c) - (c - 1) / 2)[i]
def ours(s):
    X = state(s); F = X["F"]; ref = dict(reffile=P(s, ".ref")); R, z = bb("./bbcli", s, [f"P:auto:{b}:b" for b in SIZES], "oP_" + s, brute=1, **ref); add(s, R, z, CODE, ("rpages", "rnear", "cpages", "cnear")); X["mem"] = {int(r["method"].split(":")[2]): r["mem_bytes_per_box"] for r in R}; n = z[f"P:auto:{SIZES[0]}:b"][:, 6].astype(np.int64); arrays[s + "|answers"] = n.astype(np.int32)
    bad = int((n[F["check"]] != np.array(F["answers_check"])).sum()); de = np.array(F["delivered"]); w = (n > 0) & (de > 0); rho = float(np.corrcoef(ranks(n[w]), ranks(de[w]))[0, 1]) if w.sum() > 2 else None
    res["checks"][s] = dict(answers_of_the_loader=len(F["check"]), that_differ=bad, requests_without_an_answer=int((n == 0).sum()), rank_correlation_with_the_records_delivered=rho, of=int(w.sum())); say("CHECK", s, "answers against the loader:", len(F["check"]) - bad, "of", len(F["check"]), "equal", "PASS" if not bad else "FAIL", "| no answer:", int((n == 0).sum()), "| rank correlation with the records that GBIF delivered:", rho)
    save(); add(s, *bb("./bbcli", s, [f"H:auto:{b}:b" for b in SIZES], "oH_" + s, **ref), CODE, ("rpages", "rnear", "cpages", "cnear")); save()
def rules(s):
    for t in "HBR": add(s, *bb("./bbcli", s, [f"{t}:{m}:{b}:b" for b in SIZES for m in MAIN], f"r{t}_{s}", reffile=P(s, ".ref")), CODE, ("rpages", "cpages")); save()
def alone(s): add(s, *bb("./bbcli", s, [f"H:autou:{b}:b" for b in SIZES], "u_" + s, reffile=P(s, ".ref")), CODE, ()); save()
def older(s): add(s, *bb("./bbcli", s, [f"{t}:{m}:46:b" for t in "HR" for m in MORE], "m_" + s, reffile=P(s, ".ref")), CODE, ()); save()
def whole(s):
    """BOX-S3b: the rows of BOX-S3 in another order: our index by price (with a count over all boxes for the reference answers, which the stage ours wrote in BOX-S3), then the indexes without codes (they were missing), then the other three again"""
    def code(t, m, **o): add(s, *bb("./bbcli", s, [f"{t}:{m}:{b}:b" for b in SIZES], f"w{t}{m}_{s}", folder=s + "_whole", maxtrain=1000000, reffile=P(s, ".ref"), **o), CODE, (), " whole log"); save()
    code("P", "auto", **({} if os.path.exists(P(s, ".ref")) else dict(brute=1))); bare(s, " whole log", (), maxtrain=1000000)
    for t, m in (("H", "auto"), ("H", "col2"), ("B", "col2")): code(t, m)
def sample(s, n, d):
    """about one million boxes, evenly spaced, with the same log: the block index chooses form and order there (as in BOX-R1a)"""
    step = -(-n // (20_000 if SMALL else 1_000_000)); m = np.memmap(P(s, ".box"), np.float32, "r", 16, (n, 2 * d))[::step]; t = s + "_s"
    with open(P(t, ".box"), "wb") as f: np.array([len(m), d], np.int64).tofile(f); [np.asarray(m[i:i + (1 << 18)]).tofile(f) for i in range(0, len(m), 1 << 18)]
    if not os.path.exists(P(t, ".tr")): os.link(P(s, ".tr"), P(t, ".tr"))
    raw = open(P(s, ".te"), "rb").read(16 + 8 * (1 + 9 * d)); open(P(t, ".te"), "wb").write(struct.pack("<qq", min(8, (len(raw) - 16) // (1 + 9 * d)), d) + raw[16:]); return t
def bare(s, mark="", keep=("pages", "near"), th=None, **o):
    """indexes without codes: R-tree and block index with the memory of our index by price as directory and page cache"""
    X = state(s); F = X["F"]; n, d, mem = F["n"], F["d"], X["mem"]; own = .195; o = dict(reffile=P(s, ".ref"), fill=5, folder=s + ("_whole" if mark else ""), **o)                      # own: bytes of the R-tree's directory in the manuscript; put right if the settings of this log give another one
    for turn in range(2):
        R, z = bb("./bbcli_r", s, [f"R:packed:64:{max(.01, mem[b] - own):.3f}" for b in SIZES], "c_" + s + mark[:2].strip(), th, **o)
        if not R or abs(R[0]["dir_bytes_per_box"] - own) < .002: break
        own = R[0]["dir_bytes_per_box"]; say("directory of the R-tree:", own)
    add(s, [dict(r, size=b) for r, b in zip(R, SIZES)], {f"tree:{b}": v for b, v in zip(SIZES, z.values())}, BARE, keep, mark); save(); zs = [f"Z:zone:{mem[b]:.3f}" for b in SIZES]
    if n > (5_000 if SMALL else 2_000_000): R, _ = bb("./bbcli_r", s, zs, "zs_" + s + mark[:2].strip(), th, box=sample(s, n, d), **{k: v for k, v in o.items() if k != "reffile"}); k = {r["method"]: r["kept"].split(";")[0].split(":") for r in R}; zs = [f"{m}:{k[m][0]}:0:{k[m][2]}" for m in zs]
    R, z = bb("./bbcli_r", s, zs, "z_" + s + mark[:2].strip(), th, **o); add(s, [dict(r, size=b) for r, b in zip(R, SIZES)], {f"zone:{b}": v for b, v in zip(SIZES, z.values())}, BARE, keep, mark); save()
def rivals(s):
    X = state(s); mem = X["mem"]; th = max(1, a.threads // 4)
    if set(mem) != set(SIZES): raise RuntimeError("the memory of our index is missing")
    def kit(m): R, z = bb("./bbcli_r", s, [f"K:{m}:{mem[b]:.3f}" for b in SIZES], f"k_{m}_{s}", th, kitpack=1, perpage=round(8 * 4096 / L_, 1), reffile=P(s, ".ref"), fill=5); add(s, [dict(r, size=b) for r, b in zip(R, SIZES)], {f"{m}:{b}": v for b, v in zip(SIZES, z.values())}, BARE, ("pages", "near")); save()
    with ThreadPoolExecutor(4) as ex: [j.result() for j in [ex.submit(bare, s, th=2 * th), ex.submit(kit, "zonemap"), ex.submit(kit, "qdtree"), ex.submit(kit, "crtree")]]
def dt(d): return np.dtype([("pred", "u1"), ("has", "u1", (d,)), ("a", "<f4", (d,)), ("b", "<f4", (d,))])
def control(s):
    C = json.load(open("control.json")); F = json.load(open(P(s, ".json"))); d = F["d"]; same = {k: F[k] == C[k] for k in ("n", "sha256", "sha256_train", "sha256_test")}; q = np.fromfile(P(s, ".te"), dt(d), offset=16)[::3]; t = s + "c"
    for e in (".box", ".tr"): os.path.exists(P(t, e)) or os.link(P(s, e), P(t, e))
    with open(P(t, ".te"), "wb") as f: np.array([len(q), d], "<i8").tofile(f); q.tofile(f)
    M = list(C["rows"]); R, z = bb("./bbcli", t, M, "x_" + s); col = dict(fpages=7, rpages=14, rjoined=15, rnear=19, cpages=21, cjoined=22, cnear=23, fetch=18, fnear=20); bad = [k for k, h in C["arrays"].items() if k.split("|")[1] not in z or hashlib.sha256(z[k.split("|")[1]][:, col[k.split("|")[2]]].astype(np.int32).tobytes()).hexdigest() != h]
    res["checks"]["control"] = dict(same_data=same, rows=len(R), arrays=len(C["arrays"]), different=bad); say("CHECK control: same records and requests as in the paper:", same, "| stored rows of our index:", len(C["arrays"]) - len(bad), "of", len(C["arrays"]), "arrays equal", "PASS" if not bad and all(same.values()) else "FAIL")
for step in [x for x in a.plan.split(",") if x]:
    st, s = step.split(":"); t0 = time.time()
    if left() < 30: say("SKIPPED", step, f"{left():.0f} s left"); res["stages"].append([step, "skipped", round(time.time() - T0)]); save(); continue
    say("==", step, f"{left():.0f} s left")
    try: globals()[st](s); res["stages"].append([step, round(time.time() - t0), round(time.time() - T0)])
    except Exception as x: import traceback; traceback.print_exc(); res["failed"].append([step, repr(x)[:300]]); res["stages"].append([step, "failed", round(time.time() - T0)])
    save()
res["wrong"] = {s: sum(r.get("wrong", 0) for r in R) for s, R in res["sets"].items()}; save(); say("wrong answers, all rows and requests:", res["wrong"], "| rows:", {s: len(R) for s, R in res["sets"].items()}); say("stages:", res["stages"]); say("stopped by the limit:", res["stopped"], "failed:", res["failed"]); say("done")
