"""Stored runs split into returning and other requests (PLAN_T0.md). usage: eval_returning.py OUT.csv      reads results/R2x, S1a and second_sample and the frozen lists of requests; no new run"""
import csv, gzip, json, lzma, os, sys
import numpy as np
L = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..") + "/"; R = L + "results/"; JOB = L + "code/"; rows = []; fmt = lambda t: f"{t[0]:.2f} [{t[1]:.2f}, {t[2]:.2f}]"; clear = lambda t: "neither reads" if t[0] != t[0] else "clearly below" if t[2] < 1 else "clearly above" if t[1] > 1 else "not clear"
def flags(log, test):
    """returning, every place logged; boxes as dictionaries, taxon as numbers or names"""
    t = lambda b: json.dumps(b["taxon"]) if "taxon" in b else None; g = lambda b: json.dumps([b.get("lon"), b.get("lat")]) if "lon" in b or "lat" in b else None; T, G = {t(b) for b in log} - {None}, {g(b) for b in log} - {None}
    a = np.array([t(b) in T for b in test]); c = np.array([g(b) in G for b in test]); nt, ng = np.array([t(b) is None for b in test]), np.array([g(b) is None for b in test]); return a | c, (a | c) & (a | nt) & (c | ng)
def boots(u, k=10000, seed=1): v, i = np.unique(u, return_inverse=True); return i, len(v), np.random.default_rng(seed).multinomial(len(v), np.full(len(v), 1 / len(v)), size=k).astype(float)
def table(part, sample, bits, i, U, W, G, meas):
    """meas: {name: (grouping, curve)} per request; ratios for every group and the ratio of the ratios"""
    for g, c in G.items():
        for m, (p, h) in meas.items(): x, y = np.bincount(i[c], p[c], U), np.bincount(i[c], h[c], U); r = (W @ x) / np.maximum(W @ y, 1e-12); t = (x.sum() / y.sum() if y.sum() else float("nan") if not x.sum() else float("inf"), *np.quantile(r, [.025, .975])); rows.append(dict(part=part, sample=sample, bits=bits, group=g, measure=m, requests=int(c.sum()), grouping=x.sum() / c.sum(), curve=y.sum() / c.sum(), ratio=t[0], low=t[1], high=t[2], verdict=clear(t))); print(f"{part} {sample:6s} {bits} bits {g:19s} {int(c.sum()):5d} {m:16s} grouping {x.sum() / c.sum():9.3f} curve {y.sum() / c.sum():9.3f}  {fmt(t)} {clear(t)}")
    for m, (p, h) in meas.items(): q = [np.bincount(i[c], v[c], U) for c in (G["returning"], G["others"]) for v in (p, h)]; w = [W @ x for x in q]; r = (w[0] / np.maximum(w[1], 1e-12)) / np.maximum(w[2] / np.maximum(w[3], 1e-12), 1e-12); t = ((q[0].sum() / q[1].sum()) / (q[2].sum() / q[3].sum()), *np.quantile(r, [.025, .975])); rows.append(dict(part="D", sample=sample, bits=bits, group="returning over others", measure=m, ratio=t[0], low=t[1], high=t[2], verdict=clear(t))); print(f"D {sample:6s} {bits} bits returning over others    {m:16s} {fmt(t)} {clear(t)}")
# ---- first sample: list of the manuscript, oldest 30 percent are the log
Q = json.load(gzip.open(JOB + "gbif_queries.json.gz", "rt"))["queries"]; k = int(round(.3 * len(Q))); F1, S1 = flags([r[4] for r in Q[:k]], [r[4] for r in Q[k:]]); page = np.array([r[2] for r in Q[k:]]); lim = np.array([len(r[4]) for r in Q[k:]]); print(f"first sample: {len(F1)} test requests, returning {F1.sum()}, every place logged {S1.sum()}")
z = np.load(R + "R2x/gbif50/per_query.npz"); ix = z["index"]; assert (z["unit"] == page[ix]).all(); i, U, W = boots(z["unit"]); G = {"returning": F1[ix], "others": ~F1[ix], "every place logged": S1[ix], "all": np.ones(len(ix), bool)}; P, H = "P:auto:53:c", "H:auto:53:c"
table("A", "first", 53, i, U, W, G, {"time (ms)": (z[P + "|us"] / 1e3, z[H + "|us"] / 1e3), "read operations": (z[P + "|requests"].astype(float), z[H + "|requests"].astype(float)), "pages": (z[P + "|pages"].astype(float), z[H + "|pages"].astype(float))})
def slope(t, r):
    c = np.flatnonzero((r >= 1) & (r <= 40)); a, b = np.triu_indices(len(c), 1); d = r[c][b] - r[c][a]; ok = d != 0; return float(np.median((t[c][b] - t[c][a])[ok] / d[ok])) if ok.any() else 0.0
def work(t, r, s): return np.where(r > 0, np.maximum(t - s * r, 0), t)
T = {o: (z[m + "|us"] / 1e3, z[m + "|requests"].astype(float)) for o, m in (("grouping", P), ("curve", H))}; full = {o: slope(*T[o]) for o in T}; print("B slopes, ms per read operation:", {o: round(v, 2) for o, v in full.items()}); GRID = (0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50)
for g, c in G.items():
    v = {o: (work(*T[o], full[o])[c].mean(), T[o][1][c].mean()) for o in T}; star = (v["grouping"][0] - v["curve"][0]) / (v["curve"][1] - v["grouping"][1]) if v["curve"][1] != v["grouping"][1] else np.inf; by = [np.flatnonzero(i == u) for u in range(U)]; rg = np.random.default_rng(1); S, C = [], {a: [] for a in GRID}
    for _ in range(2000):
        q = np.concatenate([by[u] for u in rg.integers(0, U, U)]); qc = q[c[q]]
        if len(qc) < 2: continue
        w = {o: (work(T[o][0][qc], T[o][1][qc], slope(T[o][0][q], T[o][1][q])).mean(), T[o][1][qc].mean()) for o in T}; dw, dr = w["grouping"][0] - w["curve"][0], w["curve"][1] - w["grouping"][1]; S.append(dw / dr if dr > 0 and dw > 0 else np.inf if dr <= 0 else 0.0); [C[a].append((w["grouping"][0] + a * w["grouping"][1]) / (w["curve"][0] + a * w["curve"][1])) for a in GRID]
    lo, hi = np.quantile(S, [.025, .975], method="nearest"); at = {a: ((v["grouping"][0] + a * v["grouping"][1]) / (v["curve"][0] + a * v["curve"][1]), *np.quantile(C[a], [.025, .975])) for a in GRID}; rows.append(dict(part="B", sample="first", bits=53, group=g, measure="change point (ms per read operation)", requests=int(c.sum()), grouping=v["grouping"][0], curve=v["curve"][0], ratio=star, low=lo, high=hi, verdict=f"never in {np.mean(np.isinf(S)):.3f} of the samples", **{f"at_{a}": fmt(at[a]) for a in GRID}))
    print(f"B {g:19s} {int(c.sum()):4d} work in memory {v['grouping'][0]:.2f} / {v['curve'][0]:.2f} ms, reads {v['grouping'][1]:.2f} / {v['curve'][1]:.2f}; change point {star:.1f} [{lo:.1f}, {hi:.1f}] ms, never {np.mean(np.isinf(S)):.3f} | " + "; ".join(f"{a}: {fmt(at[a])}" for a in GRID))
# ---- counts, first sample: every third request
A = np.load(R + "S1a/per_query.npz"); J = json.load(open(R + "S1a/result.json")); kept = {r["method"]: r["kept"] for r in J["sets"]["gbif8"] if "kept" in r}; t3 = np.arange(0, len(F1), 3); assert (A["gbif8|unit"] == page[t3]).all() and (A["gbif8|limited"] == lim[t3]).all(); i, U, W = boots(page[t3]); G = {"returning": F1[t3], "others": ~F1[t3], "every place logged": S1[t3], "all": np.ones(len(t3), bool)}
def col(Z, s, kept, m, what): return Z[f"{s}|{m}|{'c' if kept[m][:4] == 'cols' else 'r'}{what}"].astype(float)
for b in (11, 22, 43):
    if all(f"{t}:auto:{b}:b" in kept for t in "PH"): table("C", "first", b, i, U, W, G, {n: tuple(col(A, "gbif8", kept, f"{t}:auto:{b}:b", w) for t in "PH") for n, w in (("read operations", "near"), ("pages", "pages"))})
    else: print("C first", b, "bits: not stored for both orders")
# ---- counts, second sample: which requests of the lists were kept follows from week, number of limits and records delivered, in the order of time
D = []
for f in ("later_runs/last_runs/second_sample/requests.json.xz",): D += json.loads(lzma.open(JOB + f).read())["requests"]
B = np.load(R + "second_sample/per_query.npz"); J = json.load(open(R + "second_sample/result.json")); week = lambda s: (int(np.datetime64(s[:10], "D").astype(np.int64)) + 3) // 7
def match(w, s):
    X = sorted((r for r in D if r[0] == w and r[2] == -1), key=lambda r: (r[3], r[1])); a = [(week(r[3]), len(r[5]), int(r[4])) for r in X]; b = list(zip(B[s + "|week"].tolist(), B[s + "|limited"].tolist(), B[s + "|delivered"].tolist())); up, j = [], 0
    for q in b:
        while a[j] != q: j += 1
        up.append(j); j += 1
    dn, j = [], len(a) - 1
    for q in reversed(b):
        while a[j] != q: j -= 1
        dn.append(j); j -= 1
    dn.reverse(); print(f"second sample, {w}: {len(b)} of {len(a)} requests found again, {sum(x == y for x, y in zip(up, dn))} in one place only"); return X, up, dn
(XL, u1, d1), (XT, u2, d2) = match("logged", "gbifB"), match("asked", "gbifA"); fa = [flags([XL[j][5] for j in l], [XT[j][5] for j in t]) for l, t in ((u1, u2), (d1, d2))]; print("the rule by the first and by the last possible place differs for", int((fa[0][0] != fa[1][0]).sum()), "requests"); F2, S2 = fa[0]; same = (B["gbifA|logged"] == 1); print("requests whose whole box was logged:", int(same.sum()), ", of these returning by the rule:", int(F2[same].sum())); i, U, W = boots(B["gbifA|week"]); G = {"returning": F2, "others": ~F2, "every place logged": S2, "all": np.ones(len(F2), bool)}; kept = {r["method"]: r["kept"] for r in J["sets"]["gbifA"] if "kept" in r}
for b in (11, 22, 43): table("C", "second", b, i, U, W, G, {n: tuple(col(B, "gbifA", kept, f"{t}:auto:{b}:b", w) for t in "PH") for n, w in (("read operations", "near"), ("pages", "pages"))})
head = list(dict.fromkeys(k for r in rows for k in r))
with open(sys.argv[1], "w", newline="") as h: w = csv.DictWriter(h, head, restval=""); w.writeheader(); w.writerows(rows)
print(len(rows), "rows ->", sys.argv[1])
