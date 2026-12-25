"""Evaluation of the runs of the revision (BOX-R1a, R1b: counts of runr.py; BOX-R2x: cold disk of run_r2.py) by the rules of PLAN_R1.md, beside the stored runs BOX-S1a, S1b, S3.
usage: eval_r1.py OUTDIR R1a_folder [R1b_folder] [R2x_folder]
Our own pages per query are those of S1a, S1b, S3 (same boxes, queries, memory; the runs compared the checksums); the rivals are new: packed pages, caches filled up, on GBIF behind the whole stream of newer requests.
Forms: ours the one that the log chose; the index without codes: the better of R-tree and block index on the test queries; a published index: one form, chosen by the log. Ratio of means, 95 percent percentile bootstrap, 10,000 samples of units, seed 1."""
import csv, json, os, sys
import numpy as np
OUT = sys.argv[1]; os.makedirs(OUT, exist_ok=True); SH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results"); NEW, COLD = {}, {}
for d in sys.argv[2:]:
    for top, _, fs in sorted(os.walk(d), reverse=True):
        if "result.json" in fs and "per_query.npz" in fs:
            J = json.load(open(os.path.join(top, "result.json"))); z = np.load(os.path.join(top, "per_query.npz"))
            if "from_S" in J: [NEW.__setitem__(s, (J, z)) for s in J["sets"]]
            elif "part" in J: COLD[J["set"]] = (J, z)
OLD = {}
for f, ss in (("S1a", ["gbif8"]), ("S1b", ["ais9", "ais9s", "ais_tw17"]), ("S3", ["gull_f", "gull_g", "gull_h"])): J = json.load(open(f"{SH}/{f}/result.json")); z = np.load(f"{SH}/{f}/per_query.npz"); [OLD.__setitem__(s, (J, z)) for s in ss]
SETS = {"GBIF records": ["gbif8"], "Ship tracks": ["ais9", "ais9s"], "Ship windows": ["ais_tw17"], "Gull tracks": ["gull_f", "gull_g", "gull_h"]}; KIT = dict(crtree="CR-tree", qdtree="query-driven blocks", zonemap="zone maps", colscan8="byte scan"); T = {}
def row(name, **k): T.setdefault(name, []).append(k)
def boot(x, y, unit, k=10000, seed=1):
    x, y = np.asarray(x, float), np.asarray(y, float); g = np.random.default_rng(seed); u, ix = np.unique(unit, return_inverse=True); U = len(u); W = g.multinomial(U, np.full(U, 1 / U), size=k); r = (W @ np.bincount(ix, x, U)) / np.maximum(W @ np.bincount(ix, y, U), 1e-9)
    return dict(ours=float(x.mean()), other=float(y.mean()), ratio=float(min(999, x.sum() / max(y.sum(), 1e-9))), low=float(min(999, np.quantile(r, .025))), high=float(min(999, np.quantile(r, .975))), units=U, queries=len(x))
def verdict(t): return "clearly fewer" if t["high"] < 1 else "clearly more" if t["low"] > 1 else "not clear"
MS = {"pages": ("rpages", "cpages", "pages"), "near": ("rnear", "cnear", "near")}
def own(parts, tag, t, meas):
    v = []
    for s in parts:
        J, z = OLD[s]; m = f"{t}:auto:{J['budgets'][s][tag]}:b"; r = next((r for r in J["sets"][s] if r["method"] == m), None)
        if r is None: return None
        v.append(z[f"{s}|{m}|{'c' if r['kept'][:4] == 'cols' else 'r'}{meas}"])
    return np.concatenate(v).astype(float)
def code(parts, tag, rules, meas):
    c = {}
    for t in "BHR":
        for r in rules:
            for f in "rc":
                k = [(OLD[s][1], f"{s}|{t}:{r}:{OLD[s][0]['budgets'][s][tag]}:b|{f}{meas}") for s in parts]
                if all(n in z.files for z, n in k): c[f"{t}:{r}:{f}"] = np.concatenate([z[n] for z, n in k]).astype(float)
    w = min(c, key=lambda q: c[q].mean()); return w, c[w]
def new(parts, tag, kind, meas, suffix="", whole=False):
    """kind: tree, zone or a published index; suffix 0: the cache as the log left it"""
    v = []
    for s in parts:
        if s not in NEW: return None
        J, z = NEW[s]; G = J["from_S"][s]; S = str(G["S4" if tag == "L/4" else "S2"]); mem = G["memory"][S]; ms = [r["method"] for r in J["sets"][s]]
        m = G["bare"][S]["tree"] if kind == "tree" else next((m for m in ms if m.startswith(f"Z:zone:{mem:.3f}")), None) if kind == "zone" else next((m for m in ms if m == f"K:{kind}:{mem + (2 * G['d'] if kind == 'colscan8' else 0):.3f}"), None)
        k = f"{s}|{m}|{meas}{suffix}"
        if m is None or k not in z.files: return None
        x = z[k]; v.append(x if whole or f"{s}|which" not in z.files else x[z[f"{s}|which"]])
    return np.concatenate(v).astype(float)
R = {}
for n, parts in SETS.items():
    unit = np.concatenate([OLD[s][1][s + "|unit"] + 100_000 * i for i, s in enumerate(parts)])
    for tag in ("L/4", "L/2"):
        for meas in ("pages", "near"):
            o, h = own(parts, tag, "P", meas), own(parts, tag, "H", meas); c = code(parts, tag, ("rot2", "col2"), meas); e = code(parts, tag, ("eqv",), meas); oc = min((c, e), key=lambda q: q[1].mean()); N = {k: new(parts, tag, k, meas) for k in ("tree", "zone", *KIT)}; N = {k: v for k, v in N.items() if v is not None}
            if not N: continue
            b = min((k for k in ("tree", "zone") if k in N), key=lambda k: N[k].mean()); pub = [k for k in ("crtree", "qdtree", "zonemap") if k in N]; p = min(pub, key=lambda k: N[k].mean()); w = dict(set=n, share="1/" + tag[2:], measure="pages" if meas == "pages" else "read operations", equal=e[1].mean(), code=c[1].mean(), code_name=c[0], bare=N[b].mean(), bare_name=b, crtree=N["crtree"].mean(), blocks=N["qdtree"].mean(), zonemaps=N["zonemap"].mean(), scan=N["colscan8"].mean() if "colscan8" in N else "", ours=o.mean(), hilbert=h.mean() if h is not None else "", published_name=KIT[p])
            for own_, x in (("ours", o), ("curve", h)):
                if x is None: continue
                for who, y in (("best other code", oc[1]), ("no codes", N[b]), ("R-tree", N["tree"]), ("block index", N["zone"]), ("best published index", N[p]), *((KIT[k], N[k]) for k in KIT if k in N)): t = boot(x, y, unit); R[n, tag, meas, own_, who] = t; row("ratios_r1.csv", set=n, share="1/" + tag[2:], measure=w["measure"], index="by price" if own_ == "ours" else "along a Hilbert curve", against=who, **t, verdict=verdict(t))
                for who, key in (("best other code", "over_code"), ("no codes", "over_bare"), ("best published index", "over_published")): t = R[n, tag, meas, own_, who]; w.update({f"{key}{'' if own_ == 'ours' else '_curve'}": t["ratio"], f"{key}{'' if own_ == 'ours' else '_curve'}_low": t["low"], f"{key}{'' if own_ == 'ours' else '_curve'}_high": t["high"]})
            for k in ("tree", "zone"): y0 = new(parts, tag, k, meas, "0"); w[k] = N[k].mean(); w[k + "_as_left"] = y0.mean()
            row("main_r1.csv", **w)
if "gbif8" in NEW:                                                                      # the whole stream, repeated requests counted as often as they come
    J, z = NEW["gbif8"]; G = J["from_S"]["gbif8"]; u = z["gbif8|unit"]
    for tag, S in (("L/4", G["S4"]), ("L/2", G["S2"])):
        for meas in ("pages", "near"):
            N = {k: new(["gbif8"], tag, k, meas, whole=True) for k in ("tree", "zone", *KIT)}; b = min(("tree", "zone"), key=lambda k: N[k].mean())
            for t, nm in (("P", "by price"), ("H", "along a Hilbert curve")):
                m = f"{t}:auto:{S}:b"; r = next(r for r in J["sets"]["gbif8"] if r["method"] == m); x = z[f"gbif8|{m}|{'c' if r['kept'][:4] == 'cols' else 'r'}{meas}"].astype(float)
                for who, y in (("no codes", N[b]), *((KIT[k], N[k]) for k in KIT)): t_ = boot(x, y, u); row("stream_r1.csv", share="1/" + tag[2:], measure="pages" if meas == "pages" else "read operations", index=nm, against=who, which=b if who == "no codes" else "", **t_, verdict=verdict(t_), median_ours=float(np.median(x)), median_other=float(np.median(y)))
for s, (J, z) in NEW.items():                                                          # codes with a fifth of the memory as a cache; bytes on disk; use of the caches
    G = J["from_S"][s]
    for r in J["sets"][s]: row("rows_r1.csv", set=s, method=r["method"], memory=r["mem_bytes_per_box"], disk=r["row_bytes_per_box"], pages=r["prof_pages"], operations=r["near"], pages_as_left=r["packed_pages"], kept=r["kept"], wrong=r["wrong"])
    for tag, S in (("L/4", G["S4"]), ("L/2", G["S2"])):
        for t in "PH":
            m = f"{t}:auto:{round(.8 * S)}:k:{(S - round(.8 * S)) / 8:.4f}"
            if f"{s}|{m}|pages" in z.files:
                x = z[f"{s}|{m}|pages"]; x = (x[z[f"{s}|which"]] if f"{s}|which" in z.files else x).astype(float); y = own([s], tag, t, "pages"); un = OLD[s][1][s + "|unit"]; row("split_r1.csv", set=s, share="1/" + tag[2:], index="by price" if t == "P" else "along a Hilbert curve", with_cache=float(x.mean()), without=float(y.mean()), **{"ratio_" + k: v for k, v in boot(x, y, un).items() if k in ("ratio", "low", "high")})
for s, (J, z) in COLD.items():
    P = J["part"]; us = {k[:-3]: z[k].astype(float) / 1000 for k in z.files if k.endswith("|us")}; names = dict(ours=P["ours"], curve=P["curve"], code=P["other"][0], equal=P["equal"], tree=P["none"][0]); rows = {r["method"]: r for r in J["rows"]}; g = np.random.default_rng(1); un, ix = np.unique(z["unit"], return_inverse=True); W = g.multinomial(len(un), np.full(len(un), 1 / len(un)), size=10000); cnt = np.bincount(ix, minlength=len(un))
    for k, m in names.items():
        x = us[m]; b = (W @ np.bincount(ix, x, len(un))) / np.maximum(W @ cnt, 1); r = rows[m]; row("cold_r1.csv", set=s, rule=k, method=m, ms=float(x.mean()), ms_lo=float(np.quantile(b, .025)), ms_hi=float(np.quantile(b, .975)), ms_median=float(np.median(x)), requests=r["disk_reads"], pages=r["disk_pages"], memory=r["mem_bytes_per_box"], disk=r["row_bytes_per_box"], build_s=J["build_seconds"].get(m, ""), control_ms=J["control"]["control_us_after_filler"] / 1000, queries=len(x), wrong=r["wrong"], no_read_percent=100 * float((z[m + "|requests"] == 0).mean()))
        for q in ("ours", "curve"): (q != k) and row("cold_ratios_r1.csv", set=s, index=q, against=k, **{a: v for a, v in boot(us[names[q]], x, z["unit"]).items()}, verdict={"clearly fewer": "clearly shorter", "clearly more": "clearly longer"}.get(verdict(boot(us[names[q]], x, z["unit"])), "not clear"))
for name, rows in T.items():
    head = list(dict.fromkeys(k for r in rows for k in r))
    with open(os.path.join(OUT, name), "w", newline="") as f: w = csv.DictWriter(f, head, restval=""); w.writeheader(); w.writerows(rows)
fm = lambda v: v if isinstance(v, str) else f"{v:.3g}"
for r in T.get("main_r1.csv", []): print(r["set"], r["share"], r["measure"], "|", " ".join(f"{k} {fm(r[k])}" for k in ("equal", "code", "crtree", "blocks", "zonemaps", "scan", "tree", "tree_as_left", "zone", "zone_as_left", "ours", "hilbert")))
for r in T["ratios_r1.csv"]: (r["against"] in ("no codes", "best published index", "zone maps", "best other code")) and print(f"  {r['set']:13s} {r['share']} {r['measure']:15s} {r['index']:22s} / {r['against']:21s} {r['ratio']:.2f} [{r['low']:.2f}, {r['high']:.2f}] {r['verdict']}")
for k in ("stream_r1.csv", "split_r1.csv", "cold_r1.csv", "cold_ratios_r1.csv"): [print(k, {a: fm(b) for a, b in r.items()}) for r in T.get(k, [])]
print("wrong answers:", {s: J["wrong"].get(s) for s, (J, z) in NEW.items()}, {s: sum(r["wrong"] for r in J["rows"]) for s, (J, z) in COLD.items()}, "counts that differ from the loader:", {s: {k: v for k, v in J.get("answers_that_differ", {}).items() if v} for s, (J, z) in NEW.items()})
