"""Evaluation of the short set (BOX-S1a, S1b, S3: counts of runs.py; BOX-S2: cold disk of run_s2.py; BOX-02b: cold disk of engine 9) by the rules of PLAN_SHORT.md. Written, tested on mock data and hashed before the first result was read.
usage: eval_short.py CSVDIR FOLDER [FOLDER ...]     every result.json below the folders is read; missing sets and stages stay out and are named
Sets of the manuscript: GBIF records (gbif8), Ship tracks (ais9 and ais9s pooled query by query), Ship windows (ais_tw17), Gull tracks (three draws pooled), synthetic sets.
Ours: the form (rows, columns) that the logged queries chose. A rival: rule, order and form with the fewest pages (or requests, if requests are compared) on the pooled test queries. Ratio of means, 95 percent percentile bootstrap, 10,000 samples of units
(log pages, windows of a zone, queries); p: share of the samples with a ratio of at least 1 (or, for "at least 1.25" and so on, nothing: the verdict rests on the limits of the plan)."""
import csv, json, os, sys
import numpy as np
OUT, DIRS = sys.argv[1], sys.argv[2:]; os.makedirs(OUT, exist_ok=True); ORD = "BHR"; WEIGHT = ("rot2", "col2"); OLD = ("eqs", "iq", "asym", "atree", "var", "rotem", "all", "epr"); TAGS = ("L/4", "L/2"); C, COLD, COLD9, T, V = {}, {}, {}, {}, {}
for top in DIRS:
    for d, _, fs in sorted(os.walk(top)):
        if "result.json" not in fs: continue
        J = json.load(open(os.path.join(d, "result.json"))); z = np.load(os.path.join(d, "per_query.npz")) if "per_query.npz" in fs else {}; z = {k: z[k] for k in z.files} if z else {}
        if "budgets" in J and "stages" in J: [C.__setitem__(s, (J, z)) for s in J["budgets"] if "L/2" in J["budgets"][s]]; [C.setdefault("ends", (J, z)) for _ in [0] if J.get("ends")]
        elif "part" in J and "rows" in J: COLD[J["set"]] = (J, z)
        elif J.get("cold"): [COLD9.__setitem__(s, (J, z)) for s in J["cold"]]
def row(name, **k): T.setdefault(name, []).append(k)
def boot(x, y, unit, k=10000, seed=1):
    x, y = np.asarray(x, float), np.asarray(y, float); g = np.random.default_rng(seed); u, ix = np.unique(unit, return_inverse=True); U = len(u); W = g.multinomial(U, np.full(U, 1 / U), size=k); r = (W @ np.bincount(ix, x, U)) / np.maximum(W @ np.bincount(ix, y, U), 1e-9); cap = lambda v: min(float(v), 999.0)
    return dict(ours=float(x.mean()), other=float(y.mean()), ratio=cap(x.sum() / max(y.sum(), 1e-9)), low=cap(np.quantile(r, .025)), high=cap(np.quantile(r, .975)), units=U, queries=len(x), p=round(float((1 + (r >= 1).sum()) / (k + 1)), 5))
def mean_ci(x, unit, k=10000, seed=1): x = np.asarray(x, float); g = np.random.default_rng(seed); u, ix = np.unique(unit, return_inverse=True); U = len(u); W = g.multinomial(U, np.full(U, 1 / U), size=k); m = (W @ np.bincount(ix, x, U)) / np.maximum(W @ np.bincount(ix, minlength=U), 1); return [float(x.mean()), *map(float, np.quantile(m, (.025, .975)))]
def cross(b, y, goal=1.0):
    for i in range(len(b) - 1):
        if y[i] >= goal >= y[i + 1]: u, v = np.log(max(y[i], 1e-9)), np.log(max(y[i + 1], 1e-9)); return b[i] + (b[i + 1] - b[i]) * (u - np.log(goal)) / (u - v) if u > v else b[i]
    return np.nan if y[-1] > goal else b[0]
class Set:
    def __init__(self, name, parts):
        self.name, self.h = name, [s for s in parts if s in C]; self.B = {s: C[s][0]["budgets"][s] for s in self.h}; self.by = {s: {r["method"]: r for r in C[s][0]["sets"].get(s, [])} for s in self.h}; self.n = max(C[s][0]["facts"][s]["n"] for s in self.h) if self.h else 0; self.whole = len(self.h) == len(parts)
        self.unit = np.concatenate([C[s][1][s + "|unit"] + 100_000 * i for i, s in enumerate(self.h)]) if self.h else np.zeros(0); self.ans = np.concatenate([C[s][1][s + "|answers"] for s in self.h]).astype(float) if self.h else np.zeros(0); self.lim = np.concatenate([C[s][1][s + "|limited"] for s in self.h]) if self.h else np.zeros(0)
    def cat(self, f): return np.concatenate([np.asarray(f(s), float) for s in self.h])
    def z(self, s, m, nm): return C[s][1].get(f"{s}|{m}|{nm}")
    def S(self, s, tag): return self.B[s][tag] if tag in self.B[s] else max(C[s][0]["facts"][s]["d"], round(self.B[s]["L"] * float(tag)))
    def code(self, t, m, tag, fm, meas):
        """pages, joined or near of one rule in one form (r rows, c columns), None if a part is missing"""
        x = [self.z(s, f"{t}:{m}:{self.S(s, tag)}:b", fm + meas) for s in self.h]; return np.concatenate(x).astype(float) if x and all(v is not None for v in x) else None
    def kept(self, t, m, tag, meas):
        """the form that the log chose, on each part"""
        x = []
        for s in self.h:
            r = self.by[s].get(f"{t}:{m}:{self.S(s, tag)}:b"); v = self.z(s, f"{t}:{m}:{self.S(s, tag)}:b", ("c" if r and r["kept"][:4] == "cols" else "r") + meas)
            if v is None: return None
            x.append(v)
        return np.concatenate(x).astype(float) if x else None
    def best(self, rules, tag, meas):
        c = {(t, m, fm): self.code(t, m, tag, fm, meas) for t in ORD for m in rules for fm in "rc"}; c = {k: v for k, v in c.items() if v is not None}; w = min(c, key=lambda k: c[k].mean()) if c else None; return (f"{w[0]}:{w[1]} {'columns' if w[2] == 'c' else 'rows'}", c[w]) if w else (None, None)
    def bare(self, what, tag, meas):
        x = []
        for s in self.h:
            nm = self.B[s].get("bare", {}).get(str(self.S(s, tag)), {}); nm = nm.get("kit", {}).get(what) if what not in ("tree", "zone") else nm.get(what); v = self.z(s, nm, meas) if nm else None
            if v is None: return None
            x.append(v)
        return np.concatenate(x).astype(float) if x else None
SETS = [Set("GBIF records", ["gbif8"]), Set("Ship tracks", ["ais9", "ais9s"]), Set("Ship windows", ["ais_tw17"]), Set("Gull tracks", ["gull_f", "gull_g", "gull_h"])]; SETS = [X for X in SETS if X.h]; by_name = {X.name: X for X in SETS}; WHO = dict(tree="R-tree, page cache", zone="block index by column, page cache"); KIT = dict(crtree="CR-tree", qdtree="query-driven blocks", zonemap="zone maps", colscan8="byte scan"); R = {}
for X in SETS:
    if not X.whole: print("NOTE", X.name, "is not complete, only", X.h)
    for s in X.h: F, B = C[s][0]["facts"][s], X.B[s]; row("sets.csv", set=X.name, part=s, boxes=F["n"], dims=F["d"], logged=F["train"], test=len(C[s][1][s + "|unit"]), units=len(set(C[s][1][s + "|unit"].tolist())), packed_bits=B["L"], quarter=B["L/4"], half=B["L/2"], mean_answers=float(C[s][1][s + "|answers"].mean()), wrong_answers=sum(r.get("wrong", 0) for r in X.by[s].values()), methods=len(X.by[s]), differ_from_loader=F.get("answers_that_differ_from_the_loader", ""), sha256=F.get("sha256", ""))
    for tag in TAGS:
        wide = {}
        for meas in ("pages", "joined", "near"):
            o = X.kept("P", "auto", tag, meas)
            if o is None: print("NOTE", X.name, tag, "ours is missing"); break
            eq, w1, other = X.best(("eqv",), tag, meas), X.best(WEIGHT, tag, meas), X.best(("eqv",) + WEIGHT + OLD, tag, meas); bare = {k: X.bare(k, tag, meas) for k in WHO}; bare = {k: v for k, v in bare.items() if v is not None}; b = min(bare, key=lambda k: bare[k].mean()) if bare else None; kit = {k: X.bare(k, tag, meas) for k in KIT}; kit = {k: v for k, v in kit.items() if v is not None}; pub = {k: v for k, v in kit.items() if k != "colscan8"}; p = min(pub, key=lambda k: pub[k].mean()) if pub else None
            against = [("equal bits", *eq), ("one weight per dimension", *w1), ("best other code", *other), *[(WHO[k], WHO[k], v) for k, v in bare.items()], *([("no codes", WHO[b], bare[b])] if b else []), *[(KIT[k], KIT[k], v) for k, v in kit.items()], *([("best published method", KIT[p], pub[p])] if p else [])]
            for nm, which, y in against:
                if y is None: continue
                t = boot(o, y, X.unit); row("ratios.csv", set=X.name, share=tag, measure=dict(pages="pages", joined="requests, neighbors joined", near="requests, gaps up to 128 KB read along")[meas], against=nm, which=which, **t); R[X.name, tag, meas, nm] = t
                if meas == "pages" and nm in ("equal bits", "best other code", "no codes"):
                    few = X.ans <= .01 * X.n
                    if few.sum() > 10 and y[few].sum() > 0: row("selective.csv", set=X.name, share=tag, against=nm, which=which, queries_with_at_most_1_percent=int(few.sum()), **boot(o[few], y[few], X.unit[few]))
                    for k in sorted(set(X.lim.tolist())): i = X.lim == k; (y[i].sum() > 0 and i.sum() > 10) and row("by_limited.csv", set=X.name, share=tag, against=nm, limited=int(k), **boot(o[i], y[i], X.unit[i]))
            wide[meas] = dict(ours=o.mean(), equal=eq[1].mean() if eq[0] else "", code=w1[1].mean() if w1[0] else "", other=other[1].mean() if other[0] else "", bare=bare[b].mean() if b else "", **{dict(crtree="crtree", qdtree="blocks", zonemap="zonemaps", colscan8="scan")[k]: v.mean() for k, v in kit.items()}, other_name=other[0] or "", code_name=w1[0] or "", equal_name=eq[0] or "", bare_name=WHO[b] if b else "")
        for meas, w in wide.items(): row("main_wide.csv" if meas == "pages" else f"main_wide_{meas}.csv", set=X.name, share=tag[2:].join(("1/", "")), budget=X.S(X.h[0], tag), packed_size=round(X.B[X.h[0]]["L"], 1), memory_bits=X.B[X.h[0]].get("bare", {}).get(str(X.S(X.h[0], tag)), {}).get("memory_bits", ""), status="final", **w)
    for tag in TAGS:                                                                    # what each part adds: share of equal bits in the same order R (its better form); parts of ours in the form that the log chose
        e = [X.code("R", "eqv", tag, f, "pages") for f in "rc"]
        if any(v is None for v in e): continue
        e = min(e, key=lambda v: v.mean())
        for step, t, m in (("sides", "R", "asep"), ("corner", "R", "autou"), ("sorted", "R", "auto"), ("blocks", "P", "auto"), ("Hilbert curve, bits per side and block, sorted side", "H", "auto"), ("blocks by price, not sorted", "P", "autou"), ("blocks by price, best weight per dimension", "P", "col2"), ("blocks by price, equal bits", "P", "eqv")):
            v = X.kept(t, m, tag, "pages"); v is not None and row("parts.csv", set=X.name, share="1/" + tag[2:], step=step, **{k: x for k, x in boot(v, e, X.unit).items() if k != "ratio"}, percent=100 * boot(v, e, X.unit)["ratio"], status="final")
    fl = {}
    for s in X.h:                                                                       # lower bounds: open tests per query, ours and rivals, and the least number that any choice of codes of the same size over the same blocks leaves
        for r in C[s][0].get("floors", {}).get(s, []):
            S_ = int(r["method"].split(":")[2]); tag = next((t for t in TAGS if X.S(s, t) == S_), None); rule = {"auto": "ours", "eqv": "equal"}.get(r["method"].split(":")[1], "code"); fl.setdefault((tag, rule), []).append(r)
    for (tag, rule), q in fl.items(): f = lambda k: float(np.mean([r.get(k) or 0 for r in q])); row("floor.csv", set=X.name, share="1/" + tag[2:], rule=rule, method=q[0]["method"], open_tests=f("open_sides"), floor=f("floor_with_sorted"), floor_unsorted=f("floor_all_codes"), floor_apart=f("floor_sides"), open_boxes=f("open"), parts=len(q), status="final")
    s = X.h[0]; B = X.B[s]; q1 = Set(X.name, [s]); pts = sorted([(b, X.by[s]) for b in dict.fromkeys([*B.get("curve", []), B["L/4"], B["L/2"]])], key=lambda t: t[0]); nm = {"ours": "P:auto:0:b", "equal": B.get("equal"), "code": B.get("weight")}
    if B.get("curve"):                                                                  # first part of the set: seven budgets, pages when the query counts and when it returns the boxes
        at = lambda m, S_: ":".join([*m.split(":")[:2], str(S_), "b"]); val = {}; bits = {}
        for rule, m in nm.items():
            for S_, by in pts:
                r = by.get(at(m, S_)); v = [q1.z(s, at(m, S_), f + "pages") for f in "rc"]
                if r is None or v[0] is None: continue
                y = v[1 if r["kept"][:4] == "cols" else 0] if rule == "ours" else min(v, key=lambda x: x.mean()); val[rule, S_] = y.astype(float); bits[rule, S_] = r["bits_per_box"]; row("memory.csv", set=X.name, kind="counting", rule=rule, share=S_ / B["L"], budget=S_, pages=float(y.mean()), status="final"); row("memory.csv", set=X.name, kind="fetching", rule=rule, share=S_ / B["L"], budget=S_, pages=r.get("packed_either", 0), requests=r.get("packed_either_joined", 0), status="final")
        for S_, by in pts:
            b = B.get("bare", {}).get(str(S_), {}); tr, zo = by.get(b.get("tree")), by.get(b.get("zone")); one = {k: r.get("prof_pages", 0) for k, r in (("tree", tr), ("zone", zo)) if r}
            for k, v in one.items(): row("memory.csv", set=X.name, kind="counting", rule=k, share=S_ / B["L"], budget=S_, pages=v, status="final")
            if one: row("memory.csv", set=X.name, kind="counting", rule="bare", share=S_ / B["L"], budget=S_, pages=min(one.values()), status="final")
            if tr: row("memory.csv", set=X.name, kind="fetching", rule="bare", share=S_ / B["L"], budget=S_, pages=tr.get("either_pages", 0), requests=tr.get("either_joined", 0), status="final")
        u, ix = np.unique(q1.unit, return_inverse=True); U = len(u); W = np.vstack([np.ones(U, int), np.random.default_rng(2).multinomial(U, np.full(U, 1 / U), size=2000)]); N = np.bincount(ix, minlength=U); need = {}
        for rule in nm: b = [S_ for S_, _ in pts if (rule, S_) in val]; Y = np.stack([np.bincount(ix, val[rule, S_], U) for S_ in b]) if b else np.zeros((0, U)); need[rule] = np.array([cross([bits[rule, S_] for S_ in b], (Y @ w) / max(N @ w, 1)) for w in W]) if len(b) > 1 else np.full(len(W), np.nan)
        def three(v): g = v[1:][np.isfinite(v[1:])]; return dict(bits=float(v[0]), bits_lo=float(np.quantile(g, .025)) if len(g) else np.nan, bits_hi=float(np.quantile(g, .975)) if len(g) else np.nan)
        for rule, v in need.items(): row("need.csv", set=X.name, part=s, boxes=X.n, rule=rule, **three(v), status="final")
        row("need.csv", set=X.name, part=s, boxes=X.n, rule="packed", bits=B["L"], status="final")
        for rule in ("equal", "code"): g = need["ours"] / need[rule]; f = g[1:][np.isfinite(g[1:])]; t = dict(ours=float(need["ours"][0]), other=float(need[rule][0]), ratio=float(g[0]), low=float(np.quantile(f, .025)) if len(f) else np.nan, high=float(np.quantile(f, .975)) if len(f) else np.nan, units=U); row("need_ratios.csv", set=X.name, against=rule, **t); R[X.name, "need", rule] = t
        G = C[s][0].get("growth", {}).get(s)
        if G:                                                                           # growth: bits for one page on nested subsets, the same draws of units for all sizes
            line = {(X.n, r): v for r, v in need.items()}; size = {X.n: B["L"]}
            for m, g in sorted(G.items(), key=lambda t: int(t[0])):
                gb = {r["method"]: r for r in g["rows"]}; sub = next((f"{s}_g{h}" for h in range(1, 8) if X.n >> h == int(m)), None); size[int(m)] = g["L"]
                for rule in nm:
                    b, ys = [], []
                    for S_ in sorted(g["budgets"]):
                        m_ = at({"ours": "P:auto:0:b", "equal": g["equal"], "code": g["weight"]}[rule], S_); r = gb.get(m_); v = [C[s][1].get(f"{sub}|{m_}|{f}pages") for f in "rc"]
                        if r is None or v[0] is None: continue
                        b.append(r["bits_per_box"]); ys.append(np.bincount(ix, (v[1 if r["kept"][:4] == "cols" else 0] if rule == "ours" else min(v, key=lambda x: x.mean())).astype(float), U))
                    if len(b) > 1: Y = np.stack(ys); line[int(m), rule] = np.array([cross(b, (Y @ w) / max(N @ w, 1)) for w in W])
            for (n_, rule), v in sorted(line.items()): row("growth.csv", set=X.name, boxes=n_, rule=rule, **three(v), status="final")
            for n_, l in sorted(size.items()): row("growth.csv", set=X.name, boxes=n_, rule="packed", bits=l, bits_lo=l, bits_hi=l, status="final")
            for rule in nm:
                ns = sorted(n_ for n_, r in line if r == rule); x = np.log2(ns)
                if len(ns) < 3: continue
                Y = np.stack([line[n_, rule] for n_ in ns]); x = x - x.mean(); sl = (x @ Y) / (x @ x); row("growth_slopes.csv", set=X.name, rule=rule, sizes=len(ns), **{k.replace("bits", "bits_per_doubling"): v for k, v in three(sl).items()})
            ns = sorted(size); x = np.log2(ns); len(ns) > 2 and row("growth_slopes.csv", set=X.name, rule="packed", sizes=len(ns), bits_per_doubling=float(np.polyfit(x, [size[n_] for n_ in ns], 1)[0]))
if "GBIF records" in by_name and C["gbif8"][0].get("years"):                               # H4, natural change: the old log against the requests of the other half of the test pages
    J, z = C["gbif8"]; X = by_name["GBIF records"]
    for tag in TAGS:
        S_ = X.S("gbif8", tag)
        for t, nm in (("P", "ours"), ("H", "ours on a Hilbert curve")):
            m = f"{t}:auto:{S_}:b"; old = X.kept(t, "auto", tag, "pages"); a, b, u = [], [], []
            for h, rows in J["years"].items():
                r = next((r for r in rows if r["method"] == m), None); i = z.get(f"gbif8|years{h}|which"); v = z.get(f"gbif8|years{h}|{m}|{'c' if r and r['kept'][:4] == 'cols' else 'r'}pages")
                if v is None or old is None: continue
                a.append(old[i]); b.append(v); u.append(X.unit[i])
            if len(a) == 2: t_ = boot(np.concatenate(a), np.concatenate(b), np.concatenate(u)); row("change.csv", set="GBIF records", share="1/" + tag[2:], what="log of 2015 to 2022 / requests of the test years", index=nm, **t_, status="final"); R["years", tag, nm] = t_
for s in [s for s in ("ais9", "ais9s") if s in C and C[s][0].get("dims", {}).get(s)]:       # H4, forced change: a log of one family of queries, asked with the others
    J, z = C[s]; X = Set("Ship tracks", [s]); D = J["dims"][s]
    for tag in TAGS:
        S_ = X.S(s, tag); eq = [X.code("H", "eqv", tag, f, "pages") for f in "rc"]; right = X.kept("P", "auto", tag, "pages"); eq = min(eq, key=lambda v: v.mean()) if all(v is not None for v in eq) else None
        for t, nm in (("P", "ours"), ("H", "ours on a Hilbert curve")):
            m = f"{t}:auto:{S_}:b"; a, b, c, u = [], [], [], []
            for h, g in D.items():
                r = next((r for r in g["rows"] if r["method"] == m), None); i = z.get(f"{s}|dims{h}|which"); v = z.get(f"{s}|dims{h}|{m}|{'c' if r and r['kept'][:4] == 'cols' else 'r'}pages")
                if v is None or eq is None: continue
                a.append(v); b.append(eq[i]); c.append(right[i]); u.append(X.unit[i])
            if len(a) == len(D) and a: A_, E_, G_, U_ = map(np.concatenate, (a, b, c, u)); t_ = boot(A_, E_, U_); row("change.csv", set="Ship tracks", share="1/" + tag[2:], what="log of one family, asked with the others / equal bits on a Hilbert curve", index=nm, **t_, status="final"); R["dims", tag, nm] = t_; t == "P" and row("change.csv", set="Ship tracks", share="1/" + tag[2:], what="right log / equal bits on a Hilbert curve, same queries", index=nm, **boot(G_, E_, U_), status="final")
if "ends" in C:
    J, z = C["ends"]
    for e in J["ends"]:
        s = e["set"]; F = J["facts"][s]; by = {r["method"]: r for r in J["sets"][s]}; S_ = F["S4"]; g = lambda m, f: z.get(f"{s}|{m}|{f}pages"); m = f"P:auto:{S_}:b"; o = g(m, "c" if by[m]["kept"][:4] == "cols" else "r"); cand = {(t, r, f): g(f"{t}:{r}:{S_}:b", f) for t in ORD for r in ("eqv",) + WEIGHT for f in "rc"}; cand = {k: v for k, v in cand.items() if v is not None}
        if o is None or not cand: continue
        b = min(cand, key=lambda k: cand[k].mean()); q = min((k for k in cand if k[1] == "eqv"), key=lambda k: cand[k].mean()); u = np.arange(len(o)); x, y = boot(o, cand[b], u), boot(o, cand[q], u); row("ends.csv", panel=e["sweep"], x=e["value"], boxes=F["n"], packed_bits=F["L"], budget=S_, answers=F["answers"], best_other=":".join(b[:2]), ours=x["ours"], other=x["other"], over_best=x["ratio"], over_best_low=x["low"], over_best_high=x["high"], equal=y["other"], over_equal=y["ratio"], over_equal_low=y["low"], over_equal_high=y["high"], status="final")
NAMES = dict(gbif50="GBIF, 50 million", ais9="Ship tracks", gbif100="GBIF, 100 million")
def cold(set_, engine, n, d, rows, roles, z, unit, ctl, build, share):
    ours = roles["ours"]; o = z[ours] / 1000
    for role, m in roles.items():
        if m not in z: continue
        x = z[m] / 1000; r = rows[m]; ms, lo, hi = mean_ci(x, unit); t = boot(o, x, unit); row("cold.csv", set=set_, engine=engine, share=share, rule=role, method=m, ms=ms, ms_lo=lo, ms_hi=hi, ms_median=float(np.median(x)), requests=r["disk_reads"], pages=r["disk_pages"], queries=len(x), units=t["units"], memory_bytes_per_box=r["mem_bytes_per_box"], disk_bytes_per_box=r["row_bytes_per_box"], build_seconds=build.get(m, ""), control_ms=ctl["control_us_after_filler"] / 1000, control_ms_end=ctl["control_us_end"] / 1000, ours_over_this=t["ratio"], low=t["low"], high=t["high"], p=t["p"], wrong=r["wrong"], status="final")
for s, (J, z) in COLD.items():
    P = J["part"]; us = {k[:-3]: z[k].astype(float) for k in z if k.endswith("|us")}; rows = {r["method"]: r for r in J["rows"]}; codes = [*P["other"], P["equal"]]; w = [m for m in codes if ":eqv:" not in m]; b, e = min(codes, key=lambda m: us[m].mean()), P["equal"]; none = P["none"]; nb = min(none, key=lambda m: us[m].mean()); roles = {"ours": P["ours"], "code": min(w, key=lambda m: us[m].mean()) if w else b, "equal": e, "tree": none[0], "zone": none[1], "bare": nb, "best other code": b, "curve": P.get("curve")}
    F = J["facts"]; cold(NAMES.get(s, s), 11, F["n"], F["d"], rows, roles, us, z["unit"], J["control"], J["build_seconds"], "1/2"); warm = J["control"]["control_us_after_filler"] > 200; o = us[P["ours"]]; R["H2", s] = (boot(o / 1000, us[b] / 1000, z["unit"]), boot(o / 1000, us[nb] / 1000, z["unit"]), warm, b, nb); sm = {r["method"]: r for r in J["sample_rows"]}; oz = z[P["ours"] + "|requests"], z[P["ours"] + "|pages"]
    for m, nm in ((b, "best other code"), (nb, "no codes")): row("cold_ratios.csv", set=NAMES.get(s, s), against=nm, method=m, measure="requests", **boot(oz[0], z[m + "|requests"], z["unit"])); row("cold_ratios.csv", set=NAMES.get(s, s), against=nm, method=m, measure="pages", **boot(oz[1], z[m + "|pages"], z["unit"])); row("cold_ratios.csv", set=NAMES.get(s, s), against=nm, method=m, measure="time", **boot(o, us[m], z["unit"]))
    full = next(r for r in J["rows"] if r["method"] == P["none"][0]); row("cost.csv", set=NAMES.get(s, s), boxes=F["n"], build_ours_s=J["build_seconds"].get(P["ours"], ""), build_code_s=J["build_seconds"].get(roles["code"], ""), build_equal_s=J["build_seconds"].get(e, ""), build_tree_s=J["build_seconds"].get(none[0], ""), build_zone_s=J["build_seconds"].get(none[1], ""), memory_ours_bytes=rows[P["ours"]]["mem_bytes_per_box"], disk_ours_bytes=rows[P["ours"]]["row_bytes_per_box"], packed_bytes=full["row_bytes_per_box"], packed_bits=8 * full["row_bytes_per_box"], budget_bits=J["budget"], uncompressed_bytes=8 * F["d"], memory_ours_gb=rows[P["ours"]]["mem_bytes_per_box"] * F["n"] / 1e9, uncompressed_gb=8 * F["d"] * F["n"] / 1e9, filler_s=J.get("filler_seconds", ""), recounted=json.dumps(J.get("recounted", {}).get("queries", "")), recount_differs=J.get("recounted", {}).get("differ", ""), threads=8, status="final")
for s, (J, z) in COLD9.items():                                                            # engine 9: blocks of an R-tree split, whole boxes in a page, a page scan that tested box by box (its R-tree times are not used)
    K = J["cold"][s]; S4, S2 = K["budgets"]; us = {k.split("|")[2]: z[k].astype(float) for k in z if k.startswith(f"{s}|cold|") and k.endswith("|us")}; rows = {r["method"]: r for r in K["rows"] if "method" in r}
    for S_, sh in ((S4, "1/4"), (S2, "1/2")): c = min((f"R:rot2:{S_}:p", f"R:col2:{S_}:p"), key=lambda m: us[m].mean()); cold(NAMES.get(s, s), 9, J["facts"][s]["n"], J["facts"][s]["d"], rows, {"ours": f"R:auto:{S_}:p", "code": c, "equal": f"R:eqv:{S_}:p"}, us, z[f"{s}|cold|unit"], K["control"], {}, sh)
def pick(h): return [(X, R.get(k)) for X, k in h]
print("\nRATIOS (ours / rival), pages"); [print(f"  {k[0]:13s} {k[1]} {k[3]:36s} ours {t['ours']:.4g} other {t['other']:.4g} ratio {t['ratio']:.3f} [{t['low']:.3f}, {t['high']:.3f}] units {t['units']}") for k, t in R.items() if len(k) == 4 and k[2] == "pages"]
G_, A_, W_ = "GBIF records", "Ship tracks", "Ship windows"
for tag in TAGS:
    q = {s: R.get((s, tag, "pages", "best other code")) for s in (G_, A_, W_)}; whole = all(s in by_name and by_name[s].whole for s in (G_, A_, W_)); r = {s: t["ratio"] for s, t in q.items() if t}
    V[f"P1 {tag}"] = "FAILURE" if r.get(G_, 0) > .95 or (r.get(A_, 0) > .95 and r.get(W_, 0) > .95) else "SUCCESS" if len(r) == 3 and whole and max(r.values()) <= .80 else "open, sets missing: " + ", ".join(s for s in q if not q[s] or not by_name[s].whole) if len(r) < 3 or not whole else "not reached: " + ", ".join(f"{s} {v:.2f}" for s, v in r.items() if v > .80)
    for h, nm in (("P2", "no codes"), ("P3", "best published method")): r = {s: R[s, tag, "pages", nm]["ratio"] for s in (G_, A_) if (s, tag, "pages", nm) in R}; V[f"{h} {tag}"] = "FAILURE" if any(v > .90 for v in r.values()) else "SUCCESS" if len(r) == 2 and max(r.values()) <= .5 else "open, sets missing" if len(r) < 2 else "not reached: " + ", ".join(f"{s} {v:.2f}" for s, v in r.items() if v > .5)
    y, d_ = R.get(("years", tag, "ours")), R.get(("dims", tag, "ours")); V[f"H4 years {tag}"] = "open" if not y else "FAILURE" if y["ratio"] > 2 else "SUCCESS" if y["ratio"] <= 1.25 else "not reached"; V[f"H4 dims {tag}"] = "open" if not d_ else "FAILURE" if d_["ratio"] > 1.5 else "SUCCESS" if d_["ratio"] <= 1.25 else "not reached"
for s in COLD: b, n_, warm, m1, m2 = R["H2", s]; V[f"H2 {NAMES.get(s, s)}"] = "does not count, the disk was warm" if not warm else "FAILURE" if b["ratio"] > .95 else "SUCCESS" if b["ratio"] <= .80 and n_["ratio"] <= .50 else "not reached"; V[f"H2 {NAMES.get(s, s)}"] += f" (ours / best other code {m1} {b['ratio']:.3f} [{b['low']:.3f}, {b['high']:.3f}], / no codes {m2} {n_['ratio']:.3f} [{n_['low']:.3f}, {n_['high']:.3f}])"
q = {s: (R.get((s, "need", "equal")), R.get((s, "need", "code"))) for s in (G_, A_, "Gull tracks")}; q = {s: v for s, v in q.items() if v[0] and np.isfinite(v[0]["ratio"])}; V["H3 (short form)"] = "open" if not q else ("FAILURE" if any(e["ratio"] > .95 for e, _ in q.values()) else "SUCCESS" if len(q) == 3 and all(e["ratio"] <= .85 and w["ratio"] < 1 for e, w in q.values()) else "not reached or sets missing") + ": " + "; ".join(f"{s} {e['ours']:.0f} bits, equal {e['other']:.0f}, one weight {w['other']:.0f}" for s, (e, w) in q.items())
print(); [print(f"VERDICT {k}: {v}") for k, v in V.items()]; [row("verdicts.csv", hypothesis=k, verdict=v) for k, v in V.items()]
print("\nCHANGE"); [print("  ", r["set"], r["share"], r["index"], "|", r["what"], f"{r['ratio']:.3f} [{r['low']:.3f}, {r['high']:.3f}]") for r in T.get("change.csv", [])]
bad = sum(r["wrong_answers"] for r in T.get("sets.csv", [])); print("\nwrong answers in all counts:", bad, "| cold:", {s: J.get("wrong") for s, (J, z) in COLD.items()}, "| stopped or failed:", [(s, C[s][0].get("stopped"), C[s][0].get("failed")) for s in C if C[s][0].get("stopped") or C[s][0].get("failed")][:4])
for name, rows in T.items():
    head = list(dict.fromkeys(k for r in rows for k in r))
    with open(os.path.join(OUT, name), "w", newline="") as f: w = csv.DictWriter(f, head, restval=""); w.writeheader(); w.writerows(rows)
print("written:", {k: len(v) for k, v in T.items()}, "to", OUT)
