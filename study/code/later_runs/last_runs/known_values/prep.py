"""Boxes and queries of one public source -> engine files, through the loaders of the data step. usage: prep.py PART OUTDIR
Writes <set>.box (int64 n, int64 d, float32 rows: d lows, d highs), <set>.tr, <set>.te (queries), <set>.tc (120 test queries for the cold disk) and <set>.json (facts with checksums).
Values stay in physical units; a dimension that holds whole numbers or a fixed number of decimals is stored as whole numbers."""
import hashlib, json, os, sys, time
import numpy as np
import loaders as L
import box_probe as P
part, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True); t0 = time.time()
WANT = ("gbif8", "ais9", "ais_tw17", "av2", "flow15", "smart43", "osmcs5", "scenes5", "era5_4x2x2", "era5_4x4x4", "neowise_zones", "clickbench_zones_128", "era5_levels")
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""): h.update(b)
    return h.hexdigest()
def write_queries(path, a, b, g, rel, idx):
    with open(path, "wb") as f:
        np.array([len(idx), a.shape[1]], np.int64).tofile(f)
        for i in idx:
            r = np.unique(rel[i][g[i] > 0]); one = len(r) <= 1; pred = np.uint8((r[0] if len(r) else 0) if one else 4); has = g[i] if one else (g[i] | (rel[i] << 2))
            f.write(pred.tobytes() + has.astype(np.uint8).tobytes() + a[i].astype(np.float32).tobytes() + b[i].astype(np.float32).tobytes())
def whole_scale(x):
    """smallest s in 1, 10, 100, 1000 for which all x * s are whole numbers (up to float32 rounding) below 2^24, else 0"""
    x = x.astype(np.float64)
    for s in (1.0, 10.0, 100.0, 1000.0):
        y = x * s; tol = np.maximum(1e-9, 2.5e-7 * np.abs(y))
        if tol.max() < 0.02 and np.abs(y).max() < 2 ** 24 and (np.abs(y - np.rint(y)) <= tol).all(): return s
    return 0.0
def raw(box, Q):
    """boxes and queries in physical units; whole numbers exactly; missing values just below the valid range"""
    lo, hi = np.empty((box.n, box.d), np.float32), np.empty((box.n, box.d), np.float32); ql, qh, rel = Q.arrays(); g = np.zeros(ql.shape, np.uint8); info = []
    for j in range(box.d):
        D = box.dims[j]; ok = np.ones(box.n, bool) if D["null"] is None else box.lo[j] != np.float32(D["null"]); l, h = box.lo[j][ok], box.hi[j][ok]; u, v = np.isfinite(ql[:, j]), np.isfinite(qh[:, j]); g[:, j] = u * 1 + v * 2
        if not ok.any(): lo[:, j] = hi[:, j] = 0; info.append(dict(name=D["name"], unit=D["unit"], whole_scale=1.0, missing=int(box.n))); ql[u, j] = 1; qh[v, j] = 1; continue
        s = whole_scale(l); s = max(s, whole_scale(h)) if s and whole_scale(h) else 0.0
        if s: l, h = np.rint(l.astype(np.float64) * s), np.rint(h.astype(np.float64) * s); miss = l.min() - 1
        else: miss = float(l.min()) - max(1e-3, 0.05 * (float(h.max()) - float(l.min())))
        vmin = float(l.min()); lo[ok, j], hi[ok, j] = l, h; lo[~ok, j] = hi[~ok, j] = np.float32(miss)
        for q, m, f in ((ql, u, L.f32_down), (qh, v, L.f32_up)):
            x = q[m, j] * (s or 1.0); r = np.rint(x); x = np.where(np.abs(x - r) <= 1e-9 * np.maximum(1, np.abs(x)), r, x) if s else x
            q[m, j] = f(np.maximum(x, vmin) if q is ql and D["null"] is not None else x)
        if D["null"] is not None: z = v & ~u; ql[z, j] = vmin; g[z, j] |= 1                                    # an upper limit alone must not let missing values in
        info.append(dict(name=D["name"], unit=D["unit"], whole_scale=s, missing=int((~ok).sum())))
    return lo, hi, np.where(g & 1, ql, 0).astype(np.float32), np.where(g & 2, qh, 0).astype(np.float32), g, rel, info
# ---- queries of the vessel and weather sets with new places and times in the test part. Limits set by a law or a definition (10 knots, 0 degrees) may repeat.
def ais_new(box, day0, hours=None):
    """Three families of the data step's list (the speed rule 50 CFR 224.105 and two of ours) in the ten zones of the rule, each in 48 windows that start at a random minute and last 10 to 240 minutes.
    Five zones give the training queries, the other five the test queries."""
    g = np.random.default_rng(20261224); Q = L.Queries(box); names = sorted(L.SMA_ZONES); known = {names[i] for i in g.permutation(len(names))[:5]}; known = set(names) - known if os.environ.get("BOX_SWAP") == "1" else known; Q.split, Q.unit = [], []                    # BOX_SWAP: the halves change places
    for z in names:
        x0, y0, x1, y1 = L.SMA_ZONES[z]
        for k in range(8 if SMALL else 48):
            m = int(round(np.exp(g.uniform(np.log(10), np.log(240))))); a = int(g.integers(0, (120 if SMALL else 1440) - min(m, 100))); w = dict(time=(day0 + 60 * a, day0 + 60 * (a + m)), lon=(x0, x1), lat=(y0, y1))
            for f, c in (("speed", dict(sog=(10.0, None), length=(19.8, None))), ("stopped", dict(sog=(0.0, 0.5), vtype=(70, 89))), ("deep", dict(draft=(10.0, None)))): Q.add(f, dict(w, **c), f"{z}/{k}"); Q.split.append(z in known); Q.unit.append(f"{z}/{k}")
    print("zones of the training part:", ", ".join(sorted(known)), flush=True); return Q
def era5_new(box, regions, window_h=720):
    """Published event limits x IPCC regions x windows of 30 days that start on a random day; half of the regions give the training queries, the other half the test queries."""
    g = np.random.default_rng(20261224); Q = L.Queries(box); have = {x["name"] for x in box.dims}; ev = {k: c for k, (c, _) in L.ERA5_EVENTS.items() if set(c) <= have}; names = sorted(regions); known = {names[i] for i in g.permutation(len(names))[: len(names) // 2]}; parts = [(r, k, b) for r in names for k, b in enumerate(regions[r])]
    days = int(float(box.hi[box.index("time")].max()) // 24); win = window_h // 24; m = max(1, 4000 // (len(ev) * len(parts))); Q.split, Q.unit = [], []
    for e, c in ev.items():
        for r, k, (x0, y0, x1, y1) in parts:
            for _ in range(m): t = 24.0 * int(g.integers(0, max(days - win, 0) + 1)); Q.add(e, dict(c, time=(t, t + window_h - 1), lon=(x0, x1), lat=(y0, y1)), f"{r}.{k}/{int(t)}"); Q.split.append(r in known); Q.unit.append(r)
    print(len(ev), "events,", len(names), "regions, windows per event and region:", m, "| regions of the training part:", ", ".join(sorted(known)), flush=True); return Q
SMALL = os.environ.get("BOX_SMALL") == "1"; L.ais_queries, L.era5_queries = ais_new, era5_new
def grab(box, Q, o, res, tag, keep_matrix=40, write=True, rows=None):
    if tag.startswith("era5") and box.d > 30: tag = "era5_levels"                                               # 59 dimensions with pressure levels
    if tag not in WANT or Q is None or not len(Q.family): return
    m = len(Q.family); k = int(round(0.3 * m)); perm = np.arange(m) if tag == "gbif8" else np.random.default_rng(0).permutation(m)
    te, tr = (perm[k:], perm[:k]) if rows else (perm[: m - k], perm[m - k:]) if tag == "gbif8" else (np.sort(perm[k:]), np.sort(perm[:k])); split = getattr(Q, "split", None)
    if split is not None: known = np.array(split); tr = np.flatnonzero(known); te = np.flatnonzero(~known); w = [Q.unit[i].split('/')[0] for i in tr]; o = {x: i for i, x in enumerate(np.random.default_rng(0).permutation(sorted(set(w))))}; tr = tr[np.argsort([o[x] for x in w], kind='stable')]       # the log place by place: zone or region
    R = L.eval_queries(box, Q); lo, hi, a, b, g, rel, info = raw(box, Q); p = os.path.join(out, tag)
    skip = [j for j in range(box.d) if tag == "gbif8" and box.dims[j]["name"] == "taxon"]; keep = [j for j in range(box.d) if j not in skip]      # queries of one series: same limits apart from the taxon
    key = [hashlib.md5(b"".join(x.tobytes() for x in (a[i, keep], b[i, keep], g[i, keep])) + bytes([int(any(g[i, j] for j in skip))])).hexdigest() for i in range(m)]; ids = {x: i for i, x in enumerate(dict.fromkeys(key))}; grp = np.array([ids[x] for x in key]); seen = set(grp[tr].tolist()); boot = np.array([x["page"] for x in rows]) if rows else np.unique(np.array(Q.unit), return_inverse=True)[1] if split is not None else grp                 # bootstrap over pages of the download log if there are any
    cnt = np.asarray(R["count"]); few = [int(i) for i in te if 0 < cnt[i] <= 0.01 * box.n]; cold = np.sort(np.random.default_rng(5).permutation(np.array(few, np.int64))[:120])     # cold disk: selective queries with an answer
    with open(p + ".box", "wb") as f:
        np.array([box.n, box.d], np.int64).tofile(f)
        for s in range(0, box.n, 1 << 18): np.concatenate([lo[s:s + (1 << 18)], hi[s:s + (1 << 18)]], 1).tofile(f)
    write_queries(p + ".tr", a, b, g, rel, tr); write_queries(p + ".te", a, b, g, rel, te); write_queries(p + ".tc", a, b, g, rel, cold)
    lim = [set(), set()]
    for i in tr: lim[0].update((j, c, float(x[i, j])) for j in range(box.d) for c, x in ((0, a), (1, b)) if g[i, j] >> c & 1)
    new = [(j, c, float(x[i, j])) for i in te for j in range(box.d) for c, x in ((0, a), (1, b)) if g[i, j] >> c & 1]
    facts = dict(limits_test=len(new), limits_known_from_training=round(float(np.mean([x in lim[0] for x in new])), 4) if new else None, n=int(box.n), d=int(box.d), dims=info, queries=int(m), train=int(len(tr)), test=int(len(te)), answers_test=[int(x) for x in R["count"][te]], groups_test=[int(x) for x in boot[te]], ndims_test=[int(x) for x in (g[te] > 0).sum(1)], groups_cold=[int(x) for x in boot[cold]], seen_test=[int(x in seen) for x in grp[te]], asked={x["name"]: round(float(y), 4) for x, y in zip(info, R["constrained"].mean(0))},
                 dims_per_query={int(x): int(y) for x, y in zip(*np.unique(R["constrained"].sum(1), return_counts=True))}, bytes=os.path.getsize(p + ".box"), sha256=sha(p + ".box"), sha256_train=sha(p + ".tr"), sha256_test=sha(p + ".te"), sources=res.get("files"), log={k: v for k, v in (res.get("log") or {}).items() if k in ("newest", "oldest", "log_total", "with_predicate", "used")})
    json.dump(facts, open(p + ".json", "w")); print(tag, "n", box.n, "d", box.d, "train", len(tr), "test", len(te), "groups in test", len(set(boot[te].tolist())), "cold", len(cold), "limits of the test part known from training", facts["limits_known_from_training"], "sha256", facts["sha256"], f"{time.time() - t0:.0f} s"); print("   dimensions:", ", ".join(f"{x['name']}{' whole x' + str(int(x['whole_scale'])) if x['whole_scale'] else ''}" for x in info[:60]), flush=True)
def gbif_frozen(tmp, res):
    """The 27 snapshot files of the runs BOX-DATA-01, -06 and -09 (same seed, same order) with the frozen list of real requests."""
    snap, host = "2026-12-01", "gbif-open-data-us-east-1.s3.us-east-1.amazonaws.com"; keys = [k for k in P.s3_list(host, f"occurrence/{snap}/occurrence.parquet/") if k[1] > 0]; pick, tot = [], 0
    for i in np.random.default_rng(20261223).permutation(len(keys)):
        pick.append(keys[i]); tot += keys[i][1]
        if tot >= 7.0e8: break
    loc = lambda k: os.path.join(tmp, "g_" + k[0].rsplit("/", 1)[1] + ".parquet")
    with P.ThreadPoolExecutor(4) as ex: res["files"] = list(ex.map(lambda k: P.fetch(f"https://{host}/{k[0]}", loc(k)), pick))
    B, info = L.gbif_boxes([loc(k) for k in pick], max_rows=12_000_000, verbose=P.say); B.check(); Q, rows = L.read_query_list("gbif_queries.json.gz", B); print("frozen list:", len(rows), "requests,", rows[0]["created"], "to", rows[-1]["created"], flush=True)
    grab(B, Q, tmp, res, "gbif8", rows=rows)
    import known; known.write(os.path.join(out, "gbif8"), os.path.join(out, "gbifK"), sha)                                                      # PLAN_S4.md: the same records without those that lack a day, a place or a taxon
P.finish = grab
if os.environ.get("BOX_SMALL") != "1" or os.environ.get("BOX_FROZEN_TEST"): P.PARTS["gbif"] = gbif_frozen
if part not in P.PARTS:
    import box_probe2 as M2
    P.PARTS.update(av2=M2.part_av2, flows=M2.part_flows, osm=M2.part_osm, smart=M2.part_smart, scenes=M2.part_scenes)
res = {}; tmp = os.path.join(out, "raw_" + part); os.makedirs(tmp, exist_ok=True); P.PARTS[part](tmp, res)
