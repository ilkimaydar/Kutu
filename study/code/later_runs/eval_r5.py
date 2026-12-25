"""Evaluation of BOX-R5a and BOX-R5b (PLAN_R5.md, PLAN_R5b.md): in Fig. 3, in the bits for one page and in the growth of these bits every rival gets its best order, rule and page format at every size of the memory.
usage: eval_r5.py CSVDIR MERGED R5A [R5A ...] R5B R5C    CSVDIR holds the tables of eval_short_r.py; here the rows of the other codes in memory.csv are replaced, need.csv, need_ratios.csv, growth.csv, growth_slopes.csv are written anew for the gull tracks,
and best_by_memory.csv is new: for every set, size and kind of query the chosen rules and the ratios of our index with intervals (the bootstrap of eval_short.py: whole units, 10,000 samples, seed 1).
On the gull tracks our codes use at most 167.4 bits (0.70 of the packed size), so that our line ends there; the index without codes gets the memory of the last two budgets from BOX-R5c (PLAN_R5c.md) and not that of our index.
Check first: every array of the new runs that stands in MERGED already is the same, query by query (our own index is not taken from the new runs)."""
import csv, json, os, sys
import numpy as np
D, M, *RA, RB, RC = sys.argv[1:]; SETS = {"GBIF records": ("S1a", "gbif8"), "Gull tracks": ("S3", "gull_f")}; ORD, W, E = "BHR", ("rot2", "col2"), ("eqv",)
def load(p): p = p if os.path.exists(f"{p}/result.json") else p + "/out"; z = np.load(f"{p}/per_query.npz"); return json.load(open(f"{p}/result.json")), {k: z[k] for k in z.files}
def rows(n): return list(csv.DictReader(open(f"{D}/{n}", newline="")))
def write(n, r):
    head = list(dict.fromkeys(k for x in r for k in x))
    with open(f"{D}/{n}", "w", newline="") as h: w = csv.DictWriter(h, head, restval=""); w.writeheader(); w.writerows(r)
def boot(x, y, unit, k=10000, seed=1):
    x, y = np.asarray(x, float), np.asarray(y, float); g = np.random.default_rng(seed); u, ix = np.unique(unit, return_inverse=True); U = len(u); w = g.multinomial(U, np.full(U, 1 / U), size=k); r = (w @ np.bincount(ix, x, U)) / np.maximum(w @ np.bincount(ix, y, U), 1e-9)
    return dict(ratio=float(x.sum() / max(y.sum(), 1e-9)), low=float(np.quantile(r, .025)), high=float(np.quantile(r, .975)))
def cross(b, y, goal=1.0):
    for i in range(len(b) - 1):
        if y[i] >= goal >= y[i + 1]: u, v = np.log(max(y[i], 1e-9)), np.log(max(y[i + 1], 1e-9)); return b[i] + (b[i + 1] - b[i]) * (u - np.log(goal)) / (u - v) if u > v else b[i]
    return np.nan if y[-1] > goal else b[0]
OLD = {f: load(f"{M}/{f}") for f, _ in SETS.values()}; NEW = {}
for p in RA:
    J, z = load(p)
    for n, (f, s) in SETS.items():
        if s not in J["sets"]: continue
        oj, oz = OLD[f]; F, G = J["facts"][s], oj["facts"][s]; assert F["sha256"] == G["sha256"] and F["sha256_test"] == G["sha256_test"], "other boxes or queries"; k = [x for x in z if x.startswith(s + "|") and x.count("|") == 2 and x in oz]; bad = [x for x in k if not np.array_equal(z[x], oz[x])]
        by, bo = ({r["method"]: r for r in j["sets"][s]} for j in (J, oj)); fd = [m for m in by if m in bo and by[m].get("packed_either") != bo[m].get("packed_either")]; print(f"{p}, {s}: {len(k)} arrays of the first runs come out again, {len(bad)} do not {bad[:4]}; pages of fetching queries differ for {len(fd)} methods; wrong answers {sum(r['wrong'] for r in J['sets'][s])}"); assert not bad and not fd
        NEW[n] = (by, z, J["budgets"][s])
def pick(by, z, s, S, rules):
    """counting queries: rule, order and page format with the fewest pages on the test queries"""
    c = {(t, r, f): z[f"{s}|{t}:{r}:{S}:b|{f}pages"] for t in ORD for r in rules for f in "rc" if f"{s}|{t}:{r}:{S}:b|{f}pages" in z}; k = min(c, key=lambda k: c[k].mean()); return k, c[k].astype(float), by[f"{k[0]}:{k[1]}:{S}:b"]["bits_per_box"]
def fetch(by, S, rules): return min(((by[m]["packed_either"], by[m]["packed_either_joined"], m) for t in ORD for r in rules for m in [f"{t}:{r}:{S}:b"] if m in by), key=lambda v: v[0])
MEM = rows("memory.csv"); best = []; PT = {}; JC, zc = load(RC); cc = {r["method"]: r for r in JC["sets"]["gull_f"]}; mc = JC["memory_bytes"]
def full(i): t_ = next(m for m in cc if m.startswith("R:packed:64:") and abs(float(m.split(":")[3]) - (mc[i] - .44)) < 2e-3); return t_, f"Z:zone:{mc[i]:.3f}"        # .44 bytes: the directory of the R-tree itself, as in runs.py
for m in full(0): assert all(np.allclose(zc[f"gull_f|{m}|{c}"], OLD["S3"][1][f"gull_f|{m}|{c}"]) for c in ("pages", "fetch") if f"gull_f|{m}|{c}" in zc), "BOX-R5c does not give the numbers of BOX-R1b again"
fetched = lambda m: (float(zc[f"gull_f|{m}|fetch"].mean()), float(zc[f"gull_f|{m}|fnear"].mean()))
BIG = {179: full(1), 238: full(2)}; print("caches with the full memory:", {S: {m: float(zc[f"gull_f|{m}|pages"].mean()) for m in v} for S, v in BIG.items()}, "fetching:", {S: fetched(v[0])[0] for S, v in BIG.items()})
for n, (by, z, B) in NEW.items():
    f, s = SETS[n]; oj, oz = OLD[f]; bo = {r["method"]: r for r in oj["sets"][s]}; unit = oz[s + "|unit"]; bare = oj["budgets"][s]["bare"]
    for S in sorted({B["L/4"], B["L/2"], *B["curve"]}):
        m = f"P:auto:{S}:b"; o = oz[f"{s}|{m}|{'c' if bo[m]['kept'][:4] == 'cols' else 'r'}pages"].astype(float); PT[n, "ours", S] = (o, bo[m]["bits_per_box"]); row = dict(set=n, kind="counting", budget=S, share=S / B["L"], ours=o.mean())
        for rule, rs in (("equal", E), ("code", W)):
            k, y, bits = pick(by, z, s, S, rs); PT[n, rule, S] = (y, bits); t = boot(o, y, unit); row.update({rule: y.mean(), rule + "_which": f"{k[0]}:{k[1]} {'columns' if k[2] == 'c' else 'rows'}", **{f"ours_over_{rule}{e}": t[c] for e, c in (("", "ratio"), ("_low", "low"), ("_high", "high"))}}); fe = fetch(by, S, rs)
            for r in MEM:
                if r["set"] == n and r["rule"] == rule and int(r["budget"] or -1) == S: r.update(pages=y.mean() if r["kind"] == "counting" else fe[0], requests="" if r["kind"] == "counting" else fe[1], order=f"{k[0]}:{k[1]}" if r["kind"] == "counting" else fe[2].rsplit(":", 2)[0])
        if n == "Gull tracks" and S in BIG: q = {w: zc[f"{s}|{m_}|pages"].astype(float) for w, m_ in zip(("tree", "zone"), BIG[S])}
        else: q = {w: oz[f"{s}|{bare[str(S)][w]}|pages"].astype(float) for w in ("tree", "zone") if f"{s}|{bare[str(S)].get(w)}|pages" in oz}
        if n == "Gull tracks" and S in BIG:
            for r in MEM:
                if r["set"] == n and r["rule"] in ("tree", "zone", "bare") and int(r["budget"] or -1) == S: r.update(pages=(q[r["rule"]].mean() if r["rule"] in q else min(v.mean() for v in q.values())) if r["kind"] == "counting" else fetched(BIG[S][0])[0], requests="" if r["kind"] == "counting" else fetched(BIG[S][0])[1])
        w = min(q, key=lambda v: q[v].mean()); t = boot(o, q[w], unit) if q[w].sum() else dict(ratio="", low="", high=""); row.update(bare=q[w].mean(), bare_which=w, **{f"ours_over_bare{e}": t[c] for e, c in (("", "ratio"), ("_low", "low"), ("_high", "high"))}); best.append(dict(row, status="final"))
        ef, cf = fetch(by, S, E), fetch(by, S, W); fb = next(float(r["pages"]) for r in MEM if (r["set"], r["kind"], r["rule"]) == (n, "fetching", "bare") and int(r["budget"]) == S); best.append(dict(set=n, kind="fetching", budget=S, share=S / B["L"], ours=bo[m]["packed_either"], equal=ef[0], equal_which=ef[2], code=cf[0], code_which=cf[2], bare=fb, status="final"))
used = OLD["S3"][0]["budgets"]["gull_f"]["L"]; sh = {S: next(r["bits_per_box"] for r in OLD["S3"][0]["sets"]["gull_f"] if r["method"] == f"P:auto:{S}:b") / used for S in BIG}; assert max(sh.values()) == min(sh.values()) and .69 < sh[179] < .71          # our codes: the same index at both budgets
MEM = [dict(r, share=sh[179]) if (r["set"], r["rule"], r["budget"]) == ("Gull tracks", "ours", "179") else r for r in MEM if (r["set"], r["rule"], r["budget"]) != ("Gull tracks", "ours", "238")]
write("memory.csv", MEM); write("best_by_memory.csv", best)
for r in best: print(" ", r["set"], r["kind"], r["budget"], f"{r['share']:.3f} ours {r['ours']:.4g} | equal {r['equal']:.4g} {r['equal_which']} | weight {r['code']:.4g} {r['code_which']} | no codes {r['bare']:.4g}", *(f"| ours/{k} {r[f'ours_over_{k}']:.2f} [{r[f'ours_over_{k}_low']:.2f}, {r[f'ours_over_{k}_high']:.2f}]" for k in ("equal", "code", "bare") if r.get(f"ours_over_{k}")))
# ---------------------------------------------------------------- bits for one page and their growth (gull tracks): the best rule, order and form at every budget, then the interpolation and the samples of eval_short.py
n, (f, s) = "Gull tracks", SETS["Gull tracks"]; JB, zb = load(RB); oj, oz = OLD[f]; by, z, B = NEW[n]; u, ix = np.unique(oz[s + "|unit"], return_inverse=True); U = len(u); Wt = np.vstack([np.ones(U, int), np.random.default_rng(2).multinomial(U, np.full(U, 1 / U), size=2000)]); N = np.bincount(ix, minlength=U); RULES = ("ours", "equal", "code")
def line(pt): b, y = zip(*[(bits, np.bincount(ix, v, U)) for v, bits in pt]); Y = np.stack(y); return np.array([cross(b, (Y @ w) / max(N @ w, 1)) for w in Wt])
def three(v, nm="bits"): g = v[1:][np.isfinite(v[1:])]; return {nm: float(v[0]), nm + "_lo": float(np.quantile(g, .025)), nm + "_hi": float(np.quantile(g, .975))}
nall = oj["facts"][s]["n"]; Ss = sorted({B["L/4"], B["L/2"], *B["curve"]}); L = {(nall, r): line([PT[n, r, S] for S in Ss]) for r in RULES}; size = {nall: B["L"]}; diff = []; sub = [x for x in zb if x.split("|")[0].startswith(s + "_g")]; diff = [x for x in sub if x in oz and not np.array_equal(zb[x], oz[x])]; print("growth: arrays of the first run that come out again", sum(x in oz for x in sub) - len(diff), "others", diff); assert all("P:auto" in x for x in diff), "a rival of the first run does not come out again"
for h in (1, 2, 3):
    m = nall >> h; nm = f"{s}_g{h}"; G, g = JB["growth"][s][str(m)], oj["growth"][s][str(m)]; assert G["budgets"] == g["budgets"] and sum(r["wrong"] for r in G["rows"]) == 0; bg = {r["method"]: r for r in G["rows"]}; bg0 = {r["method"]: r for r in g["rows"]}; size[m] = G["L"]
    L[m, "ours"] = line([(oz[f"{nm}|P:auto:{S}:b|{'c' if bg0[f'P:auto:{S}:b']['kept'][:4] == 'cols' else 'r'}pages"].astype(float), bg0[f"P:auto:{S}:b"]["bits_per_box"]) for S in G["budgets"]])
    for r, rs in (("equal", E), ("code", W)): L[m, r] = line([pick(bg, zb, nm, S, rs)[1:] for S in G["budgets"]])
keep = lambda name, col="set": [r for r in rows(name) if r[col] != n]
write("need.csv", keep("need.csv") + [dict(set=n, part=s, boxes=nall, rule=r, **three(L[nall, r]), status="final") for r in RULES] + [dict(set=n, part=s, boxes=nall, rule="packed", bits=B["L"], status="final")])
def ratio_(r): g = L[nall, "ours"] / L[nall, r]; v = g[1:][np.isfinite(g[1:])]; return dict(set=n, against=r, ours=float(L[nall, "ours"][0]), other=float(L[nall, r][0]), ratio=float(g[0]), low=float(np.quantile(v, .025)), high=float(np.quantile(v, .975)), units=U)
NR = [ratio_("equal"), ratio_("code")]; write("need_ratios.csv", keep("need_ratios.csv") + NR); ns = sorted(size); x = np.log2(ns); x0 = x - x.mean()
write("growth.csv", [dict(set=n, boxes=m, rule=r, **three(L[m, r]), status="final") for m in ns for r in ("code", "equal", "ours")] + [dict(set=n, boxes=m, rule="packed", bits=size[m], bits_lo=size[m], bits_hi=size[m], status="final") for m in ns])
SL = [dict(set=n, rule=r, sizes=len(ns), **three(((x0 @ np.stack([L[m, r] for m in ns])) / (x0 @ x0)), "bits_per_doubling")) for r in RULES]; write("growth_slopes.csv", SL + [dict(set=n, rule="packed", sizes=len(ns), bits_per_doubling=float(np.polyfit(x, [size[m] for m in ns], 1)[0]))])
[print("  need", m, r, {k: round(v, 2) for k, v in three(L[m, r]).items()}) for m in ns for r in RULES]; [print("  slope", r["rule"], round(r["bits_per_doubling"], 2), round(r["bits_per_doubling_lo"], 2), round(r["bits_per_doubling_hi"], 2)) for r in SL]; [print("  ours /", r["against"], round(r["ratio"], 3), round(r["low"], 3), round(r["high"], 3)) for r in NR]
# the last two rows of the comparisons that were fixed before the runs (Table S2) name these ratios; the criteria are the old ones: at most 0.85 of equal bits, below 1 of one weight per dimension, and the plan of the short set counts an interval that passes them as reached
FX = rows("fixed.csv")
for r in FX:
    for q in NR:
        if r["comparison"] == "Bits for one page per query: ours / " + dict(equal="equal bits", code="one weight per dimension")[q["against"]]: r["gulls"] = f"{q['ratio']:.2f} [{q['low']:.2f}, {q['high']:.2f}]"; assert r["outcome"].startswith("reached") == (q["ratio"] <= .85 if q["against"] == "equal" else q["ratio"] < 1), "the outcome of a fixed comparison changes: " + r["comparison"]
write("fixed.csv", FX)
