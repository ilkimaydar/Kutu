"""Exact boxes in pages that are packed without loss. usage: run2b.py BIN DATADIR OUTDIR DISKDIR [--times a,b] [--cold a,b --filler GB] --threads T
times: latency in memory (boxes as floats); cold: latency from a cold disk
L = bits per box of the exact boxes in packed pages, measured first; the budgets are L/4 and L/2. A cache starts with the pages that the logged requests left in it."""
import argparse, json, os, struct, subprocess, sys, time
import numpy as np
A = argparse.ArgumentParser(allow_abbrev=False); [A.add_argument(x) for x in ("bin", "data", "out", "disk")]; [A.add_argument("--" + x, default="") for x in ("times", "cold")]
for k, v in dict(filler=0.0, threads=2, reps=3, coldq=300, colds=60, boot=10000).items(): A.add_argument("--" + k, type=type(v), default=v)
a = A.parse_args(); os.makedirs(a.out, exist_ok=True); T0 = time.time(); SMALL = os.environ.get("BOX_SMALL") == "1"; COL = 21; OPEN, ANS, PAGES, JOINED, ANSP, EITHER, EJOIN, NEAR, ENEAR = 2, 6, 7, 8, 9, 10, 11, 12, 13
def say(*x): print(f"[{time.time() - T0:6.0f} s]", *x, flush=True)
SHOW = (("bits", "bits_per_box"), ("bytes", "mem_bytes_per_box"), ("rows", "row_bytes_per_box"), ("open", "open"), ("pages", "pages"), ("P", "prof_pages"), ("joined", "prof_joined"), ("near", "near"), ("ansp", "answer_pages"), ("either", "either_pages"), ("ejoined", "either_joined"), ("enear", "either_near"), ("reads", "disk_reads"), ("dpages", "disk_pages"), ("along", "read_along"), ("us", "us_mean"), ("med", "us_median"), ("p95", "us_p95"), ("qps", "qps_T"), ("order", "order_s"), ("code", "code_build_s"))
def bb(name, methods, tag, te=".te", **o):
    os.makedirs(os.path.join(a.data, "orders_" + name), exist_ok=True)
    pq = os.path.join(a.data, tag + ".pq"); cmd = [a.bin] + [os.path.join(a.data, name + e) for e in (".box", ".tr", te)] + [",".join(methods), "out=" + pq, "maxtrain=2048", "tunefile=" + os.path.join(a.data, name + ".tuned"), "orderdir=" + os.path.join(a.data, "orders_" + name)] + [f"{k}={v}" for k, v in o.items()]; R = []
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=dict(os.environ, OMP_NUM_THREADS=str(a.threads)))
    for l in p.stdout:
        if not l.startswith("{"): say("   ", l.rstrip()); continue
        r = json.loads(l); R.append(r); say(f"{name:9s} {r['method']:22s}", " ".join(f"{k} {r[v]:.5g}" for k, v in SHOW if v in r), "wrong", r["wrong"]) if "method" in r else say(r)
    if p.wait() != 0: raise SystemExit(f"bbcli failed on {name}")
    return R, pq
def ratio(x, y, unit, seed=1):
    """ratio of means x / y with a 95 percent percentile interval, units (log pages, windows) drawn with replacement"""
    g = np.random.default_rng(seed); u, ix = np.unique(unit, return_inverse=True); U = len(u); W = g.multinomial(U, np.full(U, 1 / U), size=a.boot); X, Y = np.bincount(ix, x, U), np.bincount(ix, y, U); r = (W @ X) / np.maximum(W @ Y, 1e-9)
    return [round(min(float(v), 999.0), 4) for v in (x.sum() / max(y.sum(), 1e-9), *np.quantile(r, (.025, .975)))] + [U]
res = dict(times={}, cold={}, facts={}, criteria=[]); arrays = {}
def crit(k, w, v, ok): res["criteria"].append(dict(id=k, what=w, value=v, passed=bool(ok))); say("PASS" if ok else "FAIL", k, w, v)
def save(): res["seconds"] = round(time.time() - T0); json.dump(res, open(os.path.join(a.out, "result.json"), "w")); np.savez_compressed(os.path.join(a.out, "per_query.npz"), **arrays)
def facts(s): F = json.load(open(os.path.join(a.data, s + ".json"))); res["facts"].setdefault(s, {k: v for k, v in F.items() if k not in ("answers_test", "groups_test", "groups_cold", "seen_test", "ndims_test")}); return F
def rows(pq, M): Q = np.fromfile(pq).reshape(len(M), -1, COL); return {m: Q[i] for i, m in enumerate(M)}
def wrong(s, what, R): k = sum(r["wrong"] for r in R if "method" in r); crit("OK", f"{s} {what}: answers that differ", k, k == 0)
for s in [x for x in a.times.split(",") if x]:                                                                                          # memory only, boxes as floats, no claim
    F = facts(s); d = F["d"]; c, e = 8 * d, 16 * d; EX = ["R:exact:64:64", "R:exact:128:64", "R:exact:256:64", "C:exact:128:64"]; TM = [f"R:{m}:{S}" for S in (c, e) for m in ("eqv", "col2", "autou", "auto")] + EX + ["scan", "sketch"]; R, pq = bb(s, TM, "ram_" + s, reps=a.reps, qps_threads=a.threads); res["times"][s] = R; q = rows(pq, TM); t = {r["method"]: r for r in R}; x = min(EX, key=lambda m: t[m]["us_mean"]); wrong(s, "in memory, all methods among themselves", R)
    for m in TM: arrays[f"{s}|{m}|us"] = (q[m][:, 0] / 1e3).astype(np.float32)
    arrays[s + "|unit"] = np.array(F["groups_test"], np.int32); [say(f"{s}: memory, {S} bits against the fastest exact tree {x}: time, sorted {t[f'R:auto:{S}']['us_mean'] / t[x]['us_mean']:.2f}, not sorted {t[f'R:autou:{S}']['us_mean'] / t[x]['us_mean']:.2f}, bytes {t[f'R:auto:{S}']['mem_bytes_per_box'] / t[x]['mem_bytes_per_box']:.3f} (no claim, reported)") for S in (c, e)]; save()
def pick_queries(s, F, ans):
    """at most coldq test queries with 1 answer up to 1 percent of the boxes, in the order of the log -> .tc"""
    ok = np.flatnonzero((ans >= 1) & (ans <= .01 * F["n"])); ix = np.sort(np.random.default_rng(5).permutation(ok)[:a.coldq]); d = F["d"]; w = 1 + 9 * d; raw = open(os.path.join(a.data, s + ".te"), "rb").read(); assert len(raw) == 16 + w * len(ans)
    with open(os.path.join(a.data, s + ".tc"), "wb") as f: f.write(struct.pack("<qq", len(ix), d) + b"".join(raw[16 + w * i:16 + w * (i + 1)] for i in ix))
    return ix
for s in [x for x in a.cold.split(",") if x]:
    F = facts(s); H = ["R:packed:64"]; R, pq = bb(s, H, "d0_" + s, reps=1, prof=1); L = 8 * R[0]["row_bytes_per_box"]; own_dir = R[0]["dir_bytes_per_box"]; S4, S2 = round(L / 4), round(L / 2); q = rows(pq, H); C = [f"R:{m}:{S}:p" for S in (S4, S2) for m in ("eqv", "rot2", "col2", "autou", "auto")]; R1, pq = bb(s, C, "d1_" + s, reps=1, prof=1); q.update(rows(pq, C)); by = {r["method"]: r for r in R + R1}; wrong(s, "all rules among themselves", R + R1)
    unit = np.array(F["groups_test"]); ans = q[H[0]][:, ANS]; ix = pick_queries(s, F, ans); mem = {S: by[f"R:auto:{S}:p"]["mem_bytes_per_box"] for S in (S4, S2)}; cache = {S: f"R:packed:64:{mem[S] - own_dir:.3f}" for S in (S4, S2)}; R3, _ = bb(s, [f"R:auto:{S2}:p"], "d2_" + s, te=".tc", reps=1, brute=1); wrong(s, f"{len(ix)} queries against brute force", R3); arrays[s + "|unit"], arrays[s + "|answers"] = unit.astype(np.int32), ans.astype(np.int32)
    for m, x in q.items(): arrays[f"{s}|{m}|pages"], arrays[f"{s}|{m}|joined"], arrays[f"{s}|{m}|near"], arrays[f"{s}|{m}|us"] = x[:, PAGES].astype(np.int32), x[:, JOINED].astype(np.int32), x[:, NEAR].astype(np.int32), (x[:, 0] / 1e3).astype(np.float32)
    M = C + ["R:packed:64", cache[S4], cache[S2], f"R:auto:{S2}", "R:exact:0:64", f"R:exact:0:64:{mem[S2]:.3f}"]; R, pq = bb(s, M, "cold_" + s, te=".tc", mode="cold", dir=a.disk, filler_gb=a.filler, coldq=a.coldq, cold_s=5 if SMALL else a.colds, join=1, gap=32); W = np.fromfile(pq).reshape(len(M), -1, 5); k = W.shape[1]; z = {m: W[i] for i, m in enumerate(M)}; by = {r["method"]: r for r in R if "method" in r}; ctl = {**R[0], **R[1]}; uc = unit[ix][:k]; wrong(s, "cold disk, all methods among themselves", R)
    res["cold"][s] = dict(L=L, budgets=[S4, S2], queries=k, control=ctl, rows=R, counts=R1, us_mean={m: round(float(z[m][:, 0].mean()), 1) for m in M}, us_median={m: round(float(np.median(z[m][:, 0])), 1) for m in M}, requests={m: round(float(z[m][:, 3].mean()), 3) for m in M}); arrays[f"{s}|cold|unit"] = uc.astype(np.int32); crit("CTL", f"{s} control read in microseconds: before the filler, after it, after the queries", [ctl["control_us_before_filler"], ctl["control_us_after_filler"], ctl["control_us_end"]], ctl["control_us_after_filler"] > 200)
    for m in M: arrays[f"{s}|cold|{m}|us"], arrays[f"{s}|cold|{m}|requests"], arrays[f"{s}|cold|{m}|pages"] = z[m][:, 0].astype(np.float32), z[m][:, 3].astype(np.int32), z[m][:, 1].astype(np.int32)
    for S, tag in ((S4, "L/4"), (S2, "L/2")):
        us = {m: z[f"R:{m}:{S}:p"][:, 0] for m in ("eqv", "rot2", "col2", "autou", "auto")}; b = min(("eqv", "rot2", "col2"), key=lambda m: us[m].mean()); r1, r2 = ratio(us["auto"], us[b], uc), ratio(us["auto"], z[cache[S]][:, 0], uc); gate = S == S2
        crit("H2" if gate else "H2 (reported)", f"{s} cold disk, {tag} = {S} bits, {k} queries: time of ours / best other code ({b}), ours / packed R-tree with a cache of the same bytes; ours / equal bits {ratio(us['auto'], us['eqv'], uc)}; ours / packed R-tree without cache {ratio(us['auto'], z['R:packed:64'][:, 0], uc)}; sorted / not sorted {ratio(us['auto'], us['autou'], uc)}", [r1, r2], r1[0] <= (.8 if gate else .9) and r2[0] <= (.5 if gate else 1.0))
    say(f"{s}: packed pages against pages of floats, ours at L/2 {ratio(z[f'R:auto:{S2}:p'][:, 0], z[f'R:auto:{S2}'][:, 0], uc)}, exact R-tree {ratio(z['R:packed:64'][:, 0], z['R:exact:0:64'][:, 0], uc)}; ours at L/2 / exact R-tree with float pages and a cache {ratio(z[f'R:auto:{S2}:p'][:, 0], z[M[-1]][:, 0], uc)}"); save()
save(); say("done")
