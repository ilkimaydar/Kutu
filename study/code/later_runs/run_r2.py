"""Cold disk for the revision (PLAN_R1.md, part b): as run_s2.py of BOX-S2, with our codes on blocks along the Hilbert curve beside those on blocks grouped by the price, and with page caches that are filled up after the log. One other code (the
better one of the sample), equal bits, the packed R-tree; the block index is left out. Budget, sample, queries, filler and control read as before.
usage: run_r2.py BIN DATADIR OUTDIR DISKDIR SET --size L --threads T --filler GB [--stop MINUTES] [--cold_s SECONDS]
1. Sample: about one million boxes, evenly spaced, the same log, the 300 test queries of the cold run. There the two best other codes (rule, order, rows or columns) and the best equal bits are chosen by the reading that these 300 queries need (requests with gaps
   read along + pages / 40, a rule that favors the rivals); our form, the settings of the packed R-tree and of the block index by column are chosen by the logged queries.
2. All boxes: every index is built with its own page file, a filler larger than the memory follows, then every query runs once on every index, the starting index moves on.
3. Sixteen of the queries are counted again in the boxes themselves with separate code (numpy)."""
import argparse, json, os, struct, subprocess, sys, threading, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
A = argparse.ArgumentParser(allow_abbrev=False); [A.add_argument(x) for x in ("bin", "data", "out", "disk", "set")]
for k, v in dict(size=100.0, threads=2, filler=0.05, stop=28.3, cold_s=45.0, coldq=300, sample=1_000_000).items(): A.add_argument("--" + k, type=type(v), default=v)
a = A.parse_args(); os.makedirs(a.out, exist_ok=True); os.makedirs(a.disk, exist_ok=True); T0 = float(os.environ.get("JOB_T0", time.time())); left = lambda: a.stop * 60 - (time.time() - T0); s = a.set; P = lambda e, n=None: os.path.join(a.data, (n or s) + e); COL = 24
def say(*x): print(f"[{time.time() - T0:6.0f} s]", *x, flush=True)
SHOW = (("bits", "bits_per_box"), ("bytes", "mem_bytes_per_box"), ("disk", "row_bytes_per_box"), ("open", "open"), ("rows", "packed_pages"), ("near", "packed_near"), ("cols", "col_pages"), ("near", "col_near"), ("pages", "prof_pages"), ("reads", "disk_reads"), ("dpages", "disk_pages"), ("us", "us_mean"), ("med", "us_median"), ("p95", "us_p95"), ("order", "order_s"), ("code", "code_build_s"))
res = dict(set=s, started=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), build_seconds={}, criteria=[]); arrays = {}
def save(): res["seconds"] = round(time.time() - T0); json.dump(res, open(os.path.join(a.out, "result.json"), "w")); np.savez_compressed(os.path.join(a.out, "per_query.npz"), **arrays)
def bb(name, methods, tag, te, **o):
    od = P("", "orders_" + name); os.makedirs(od, exist_ok=True); pq = P(".pq", tag); base = dict(out=pq, maxtrain=2048, reps=0, orderdir=od, tunefile=od + ".tuned"); base.update(o); cmd = [a.bin, P(".box", name), P(".tr", name), te, ",".join(methods)] + [f"{k}={v}" for k, v in base.items()]; R = []; last = time.time()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=dict(os.environ, OMP_NUM_THREADS=str(a.threads))); w = threading.Timer(max(5, left()), p.kill); w.start()
    for l in p.stdout:
        if l.startswith("prepared "): m = l.split(",")[0][9:]; res["build_seconds"][m] = round(time.time() - last, 1); last = time.time()
        if l.startswith("filler "): res["filler_seconds"] = round(time.time() - last, 1)
        if not l.startswith("{"): say("   ", l.rstrip()[:230]); continue
        r = json.loads(l); R.append(r); say(f"{name:9s} {r['method']:30s}", " ".join(f"{k} {r[v]:.5g}" for k, v in SHOW if r.get(v) not in (None, 0, -1)), r.get("kept", ""), "wrong", r["wrong"]) if "method" in r else say(r)
    rc = p.wait(); w.cancel()
    if rc: say("FAILED OR STOPPED", tag, rc); res["failed"] = [tag, rc]; save(); raise SystemExit(1)
    return R, np.fromfile(pq)
F = json.load(open(P(".json"))); d, n = F["d"], F["n"]; res["facts"] = {k: v for k, v in F.items() if k not in ("answers_test", "groups_test", "groups_cold", "seen_test", "ndims_test")}; w = 1 + 9 * d; raw = open(P(".te"), "rb").read(); nt = (len(raw) - 16) // w; unit = np.array(F["groups_test"])
if s.startswith("gbif"): J = json.load(open("cold_requests.json")); ix = np.array([i for i in J["index"] if i < nt]); res["queries_from"] = J["what"]
else: ans = np.array(F["answers_test"]); ok = np.flatnonzero((ans >= 1) & (ans <= .01 * n)); ix = np.sort(np.random.default_rng(5).permutation(ok)[:a.coldq]); res["queries_from"] = "1 answer up to 1 percent of the boxes, drawn with seed 5, in the order of the log"
ix = ix[:a.coldq]; open(P(".tc"), "wb").write(struct.pack("<qq", len(ix), d) + b"".join(raw[16 + w * i:16 + w * (i + 1)] for i in ix)); L = a.size; S = round(L / 2); arrays["unit"], arrays["index"] = unit[ix].astype(np.int32), ix.astype(np.int32)
ss, step = s + "_s", max(1, n // a.sample); B = np.memmap(P(".box"), np.float32, "r", 16, (n, 2 * d)); m = B[::step]
with open(P(".box", ss), "wb") as f: np.array([len(m), d], np.int64).tofile(f); [np.asarray(m[i:i + (1 << 16)]).tofile(f) for i in range(0, len(m), 1 << 16)]
if not os.path.exists(P(".tr", ss)): os.link(P(".tr"), P(".tr", ss))
say(f"{s}: {n} boxes, budget {S} bits = half of {L}; {len(ix)} queries; sample of {len(m)} boxes")
R0, _ = bb(ss, ["R:packed:64"], "s0", P(".tc"), brute=1, prof=0, reffile=P(".ref", ss)); key = next(l.split() for l in open(P("", "orders_" + ss) + ".tuned") if l.startswith("Rpacked64")); leaf = 64 if int(key[1]) == 64 else round(4096 * 8 / L); own_dir = R0[0]["dir_bytes_per_box"]          # best order and group of the packed tree for the log
RULES = [f"{t}:{m_}" for t in "BHR" for m_ in ("eqv", "rot2", "col2")]; M = [f"P:auto:{S}:b", f"H:auto:{S}:b"] + [f"{x}:{S}:b" for x in RULES]; R1, q = bb(ss, M, "s1", P(".tc"), prof=1, reffile=P(".ref", ss)); q = q.reshape(len(M), -1, COL); mem = R1[0]["mem_bytes_per_box"]
cost = sorted((float((q[i][:, near] + q[i][:, pg] / 40).mean()), x, form) for i, x in enumerate(["P:auto", "H:auto"] + RULES) for form, near, pg in (("p", 19, 14), ("c", 23, 21)) if i > 1); codes = []
for c, x, form in cost:                                                                    # two different combinations of rule and order, each in its better form
    if x not in [y[0] for y in codes]: codes.append((x, form))
eq = next((x, form) for c, x, form in cost if ":eqv" in x); RZ = []; ours, curve = (f"{t}:auto:{S}:{'c' if R1[i]['kept'][:4] == 'cols' else 'p'}" for i, t in enumerate("PH")); name = lambda y: f"{y[0]}:{S}:{y[1]}"
part = dict(ours=ours, curve=curve, other=[name(y) for y in codes[:1]], equal=name(eq), none=[f"R:packed:64:{max(.01, mem - own_dir):.3f}"]); M = list(dict.fromkeys([ours, curve, *part["other"], part["equal"], *part["none"]])); res.update(budget=S, L_given=L, sample=int(len(m)), cost_on_the_sample=[[round(c, 3), x, f_] for c, x, f_ in cost[:9]], sample_rows=[{k: r[k] for k in ("method", "bits_per_box", "mem_bytes_per_box", "dir_bytes_per_box", "row_bytes_per_box", "open", "packed_pages", "packed_near", "col_pages", "col_near", "prof_pages", "kept", "wrong", "price", "order_s", "code_build_s") if k in r} for r in R0 + R1 + RZ], part=part, memory_of_ours_on_the_sample=mem, packed_tree=[key[2], leaf]); say("chosen:", json.dumps(part), "packed tree:", key[1:3], leaf); save()
od = P("", "orders_" + s); open(od + ".tuned", "a").write(f"Rpacked64 {leaf} {key[2]} 0 0 0 0 4\n")
R, z = bb(s, M, "cold", P(".tc"), mode="cold", fill=1, dir=a.disk, filler_gb=a.filler, coldq=a.coldq, cold_s=a.cold_s, join=1, gap=32); z = z.reshape(len(M), -1, 5); k = z.shape[1]; res["control"] = {**R[0], **R[1]}; res["rows"] = R[2:]; res["queries"] = k; arrays["answers"] = z[0][:, 2].astype(np.int64)
for i, m_ in enumerate(M): arrays[m_ + "|us"], arrays[m_ + "|requests"], arrays[m_ + "|pages"] = z[i][:, 0].astype(np.float32), z[i][:, 3].astype(np.int32), z[i][:, 1].astype(np.int32)
res["part"] = part; res["wrong"] = sum(r["wrong"] for r in R[2:]) + sum(r["wrong"] for r in R0 + R1 + RZ); save()
[say(f"     {m_:40s} ms {z[i][:, 0].mean() / 1e3:9.3f} median {np.median(z[i][:, 0]) / 1e3:9.3f} requests {z[i][:, 3].mean():9.2f} pages {z[i][:, 1].mean():10.1f} built in {res['build_seconds'].get(m_)} s") for i, m_ in sorted(enumerate(M), key=lambda t: z[t[0]][:, 0].mean())]
def recount(sel):
    """the queries sel counted in the boxes themselves, separate code: predicate 0 intersects, 1 contained in the query, 2 contains it; 4: one predicate per dimension"""
    D = np.dtype([("pred", "u1"), ("has", "u1", (d,)), ("a", "<f4", (d,)), ("b", "<f4", (d,))]); q_ = np.fromfile(P(".tc"), D, offset=16)[sel]
    def chunk(i):
        x = np.asarray(B[i:i + (1 << 19)]); out = []
        for u in q_:
            ok_ = np.ones(len(x), bool)
            for j in np.flatnonzero(u["has"] & 3): lo, hi = x[:, j], x[:, d + j]; g, v = u["has"][j] & 1, u["has"][j] & 2; pr = int(u["has"][j] >> 2) if u["pred"] == 4 else int(u["pred"]); ok_ &= (((hi if pr == 0 else lo) >= u["a"][j]) if pr != 2 else (lo <= u["a"][j])) if g else True; ok_ &= (((lo if pr == 0 else hi) <= u["b"][j]) if pr != 2 else (hi >= u["b"][j])) if v else True
            out.append(int(ok_.sum()))
        return out
    with ThreadPoolExecutor(a.threads) as ex: return np.sum(list(ex.map(chunk, range(0, n, 1 << 19))), axis=0)
if left() > 40 and k: sel = np.unique(np.linspace(0, k - 1, 16).astype(int)); got = recount(sel); bad = int((got != arrays["answers"][sel]).sum()); res["recounted"] = dict(queries=len(sel), differ=bad, answers=[int(x) for x in got]); say(f"{len(sel)} queries counted again in the boxes themselves: {bad} differ"); save()
say("done", s)
