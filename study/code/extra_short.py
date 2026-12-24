"""Further numbers for the text, from the saved results of the short set; no hypothesis rests on them. Written after S1a, S1b and S2 had been read (13:15Z), before S3 was back.
usage: extra_short.py CSVDIR SHORTDIR      adds its keys to CSVDIR/keys.json (written by keys_short.py) and writes CSVDIR/main_table.csv, halves.csv, orders.csv, spread.csv, cold_detail.csv
SHORTDIR holds S1a, S1b, S2 and, if they are back, S3 and W1 (each with out/)."""
import csv, json, os, sys
import numpy as np
D, S = sys.argv[1], sys.argv[2]; KP = os.path.join(D, "keys.json"); K = json.load(open(KP)); BASE = "results"; TAB = {}
def put(k, v, unit, src): K[k] = dict(value=float(v) if not isinstance(v, str) else v, unit=unit, source=f"{BASE}/{src}", status="final")
def row(t, **k): TAB.setdefault(t, []).append(k)
def boot(x, y, unit, k=10000, seed=1):                                       # the same as in eval_short.py
    x, y = np.asarray(x, float), np.asarray(y, float); g = np.random.default_rng(seed); u, ix = np.unique(unit, return_inverse=True); U = len(u); W = g.multinomial(U, np.full(U, 1 / U), size=k); r = (W @ np.bincount(ix, x, U)) / np.maximum(W @ np.bincount(ix, y, U), 1e-9)
    return float(x.sum() / max(y.sum(), 1e-9)), float(np.quantile(r, .025)), float(np.quantile(r, .975))
R, Z, SRC = {}, {}, {}
for f in ("S1a", "S1b", "S3"):
    p = f"{S}/{f}/out"
    if not os.path.isfile(f"{p}/result.json"): continue
    J = json.load(open(f"{p}/result.json")); z = np.load(f"{p}/per_query.npz")
    for s in J["budgets"]:
        if "L/2" in J["budgets"][s]: R[s], Z[s], SRC[s] = J, z, f"{f}/out/result.json"
SETS = {"GBIF records": ("gbif", ["gbif8"]), "Ship tracks": ("ships", ["ais9", "ais9s"]), "Ship windows": ("windows", ["ais_tw17"]), "Gull tracks": ("gulls", ["gull_f", "gull_g", "gull_h"])}
by = {s: {r["method"]: r for r in R[s]["sets"][s]} for s in R}
def pages(s, m, own=False):
    """pages per query of one method: the form of the log (own) or the better one; None if it was not run"""
    if f"{s}|{m}|pages" in Z[s].files: return Z[s][f"{s}|{m}|pages"].astype(float)
    if m not in by[s] or f"{s}|{m}|rpages" not in Z[s].files: return None
    a, b = (Z[s][f"{s}|{m}|{f}pages"].astype(float) for f in "rc"); return (b if by[s][m]["kept"][:4] == "cols" else a) if own else (a if a.mean() <= b.mean() else b)
# ---- all answers agree
n = w = m_ = 0
for J in {id(J): J for J in R.values()}.values():
    for s, q in J["sets"].items():
        for r in q:
            if "wrong" in r: n += r["queries"]; w += r["wrong"]; m_ += 1
put("checks.answers", n, "count", "S1a, S1b, S3 result.json: queries x methods of the main sets"); put("checks.wrong", w, "count", "the same"); put("checks.methods", m_, "count", "the same")
# ---- equal memory
hi, lo, names = 0.0, 0.0, []
for s in R:
    B = R[s]["budgets"][s]
    for tag in ("L/4", "L/2"):
        S_ = B[tag]; o = by[s][f"P:auto:{S_}:b"]["mem_bytes_per_box"]; b = B["bare"][str(S_)]; M = [m for m in by[s] if m.endswith(f":{S_}:b")] + [b["tree"], b["zone"]] + [v for k, v in b["kit"].items() if k != "colscan8"]
        for m in M:
            if m not in by[s]: continue
            e = 100 * (by[s][m]["mem_bytes_per_box"] / o - 1); hi = max(hi, e); lo = min(lo, e); e < -1 and names.append((s, tag, m, round(e, 1)))
put("memory.most_above_percent", hi, "percent", "memory per box of every index of the main tables against ours, largest excess"); put("memory.most_below_percent", -lo, "percent", "the same, largest shortfall (codes that end before the budget is used)"); print("memory: at most", round(hi, 2), "percent above ours; more than one percent below:", names)
# ---- main table with intervals (values of eval_short.py, joined)
rat = list(csv.DictReader(open(f"{D}/ratios.csv")))
def rr(s, tag, a): return next((r for r in rat if (r["set"], r["share"], r["measure"], r["against"]) == (s, tag, "pages", a)), None)
less = dict(code=0, bare=0, published=0); all_ = 0
for w_ in csv.DictReader(open(f"{D}/main_wide.csv")):
    tag = "L/" + w_["share"][2:]; a, b, c = rr(w_["set"], tag, "best other code"), rr(w_["set"], tag, "no codes"), rr(w_["set"], tag, "best published method"); ci = lambda r: f"{float(r['ratio']):.2f} [{float(r['low']):.2f}, {float(r['high']):.2f}]" if r else ""
    row("main_table.csv", **{k: w_[k] for k in ("set", "share", "equal", "code", "bare", "crtree", "blocks", "zonemaps", "ours")}, over_code=a["ratio"], over_code_low=a["low"], over_code_high=a["high"], over_code_text=ci(a), over_bare=b["ratio"], over_bare_low=b["low"], over_bare_high=b["high"], over_bare_text=ci(b), over_published=c["ratio"], over_published_text=ci(c), bare_name=w_["bare_name"], status="final"); all_ += 1; less["code"] += float(a["high"]) < 1; less["bare"] += float(b["high"]) < 1; less["published"] += float(c["high"]) < 1
for k, v in less.items(): put(f"main.clear_wins_{k}", v, "count", f"csv/ratios.csv: combinations of set and memory whose 95 percent interval lies below 1, against {k}")
put("main.combinations", all_, "count", "csv/main_wide.csv: sets x budgets")
# ---- our codes in other orders of the boxes, and how the pages spread over the queries
for name, (n_, parts) in SETS.items():
    h = [s for s in parts if s in R]
    if not h: continue
    unit = np.concatenate([Z[s][s + "|unit"] + 100_000 * i for i, s in enumerate(h)])
    for tag, w_ in (("L/4", "quarter"), ("L/2", "half")):
        get = lambda t, r, own: [pages(s, f"{t}:{r}:{R[s]['budgets'][s][tag]}:b", own) for s in h]; o = np.concatenate(get("P", "auto", True))
        for t, lab in (("R", "rtree"), ("H", "hilbert")):
            v = get(t, "auto", True)
            if any(x is None for x in v): continue
            v = np.concatenate(v); q, a, b = boot(v, o, unit); row("orders.csv", set=name, share="1/" + tag[2:], order=lab, pages=v.mean(), pages_by_price=o.mean(), ratio=q, low=a, high=b, status="final"); put(f"orders.{n_}.{lab}_{w_}_pages", v.mean(), "pages", f"{SRC[h[0]]}: {t}:auto, {tag}"); put(f"orders.{n_}.{lab}_over_price_{w_}", q, "ratio", "csv/orders.csv"); put(f"orders.{n_}.{lab}_over_price_{w_}_ci_lo", a, "ratio", "csv/orders.csv"); put(f"orders.{n_}.{lab}_over_price_{w_}_ci_hi", b, "ratio", "csv/orders.csv")
        bn = rr(name, tag, "no codes")["which"]; bx = np.concatenate([pages(s, R[s]["budgets"][s]["bare"][str(R[s]["budgets"][s][tag])]["tree" if bn.startswith("R-tree") else "zone"]) for s in h]); cn = rr(name, tag, "best other code")["which"].split()[0].split(":"); cx = np.concatenate([pages(s, f"{cn[0]}:{cn[1]}:{R[s]['budgets'][s][tag]}:b") for s in h])
        for lab, v in (("ours", o), ("other", cx), ("bare", bx)):
            y = np.sort(v)[::-1]; k = max(1, round(.01 * len(y))); row("spread.csv", set=name, share="1/" + tag[2:], rule=lab, mean=v.mean(), median=float(np.median(v)), no_page_percent=100 * float((v == 0).mean()), top_percent=100 * float(y[:k].sum() / max(y.sum(), 1e-9)), total=float(v.sum()), queries=len(v), status="final")
            for f, x, u in (("median", np.median(v), "pages"), ("no_page", 100 * (v == 0).mean(), "percent"), ("top_share", 100 * y[:k].sum() / max(y.sum(), 1e-9), "percent"), ("total", v.sum(), "pages")): put(f"spread.{n_}.{lab}_{w_}_{f}", x, u, f"csv/spread.csv: {name}, {tag}, {lab}")
        put(f"spread.{n_}.fewer_than_bare_{w_}", 100 * (o < bx).mean(), "percent", f"{SRC[h[0]]}: share of the queries with fewer pages than the index without codes, {tag}"); put(f"spread.{n_}.more_than_bare_{w_}", 100 * (o > bx).mean(), "percent", f"{SRC[h[0]]}: share of the queries with more pages than the index without codes, {tag}")
# ---- the two halves of the ship tracks
for s, lab in (("ais9", "first"), ("ais9s", "second")):
    if s not in R: continue
    for tag, w_ in (("L/4", "quarter"), ("L/2", "half")):
        S_ = R[s]["budgets"][s][tag]; b = R[s]["budgets"][s]["bare"][str(S_)]; v = dict(ours=pages(s, f"P:auto:{S_}:b", True), hilbert=pages(s, f"H:auto:{S_}:b", True), code=pages(s, f"{'R' if tag == 'L/4' else 'H'}:col2:{S_}:b"), zone=pages(s, b["zone"]), tree=pages(s, b["tree"])); kept = by[s][f"P:auto:{S_}:b"]["kept"]; own = min(float(x.split()[-1]) for x in kept.split(":")[1].split(",")) if ":" in kept else float("nan"); row("halves.csv", half=lab, share="1/" + tag[2:], **{k: float(x.mean()) for k, x in v.items()}, ours_logged=own, queries=len(v["ours"]), status="final")
        for k, x in v.items(): put(f"halves.{lab}.{k}_{w_}", x.mean(), "pages", f"{SRC[s]}: {s}, {tag}, {k}")
        put(f"halves.{lab}.ours_logged_{w_}", own, "pages", f"{SRC[s]}: {s}, P:auto, pages per logged query, {tag}")
# ---- the cache learns a zone while it answers: pages of the queries of a zone in the order in which they were asked, first quarter against the rest
for tag, w_ in (("L/4", "quarter"), ("L/2", "half")):
    G = {}
    for s in ("ais9", "ais9s"):
        if s not in R: continue
        S_ = R[s]["budgets"][s][tag]; b = R[s]["budgets"][s]["bare"][str(S_)]; zone_of = Z[s][s + "|unit"] // 48
        for lab, v in (("ours", pages(s, f"P:auto:{S_}:b", True)), ("zone", pages(s, b["zone"])), ("tree", pages(s, b["tree"]))):
            for q in np.unique(zone_of): i = np.flatnonzero(zone_of == q); k = len(i) // 4; G.setdefault((lab, "first"), []).append(v[i[:k]]); G.setdefault((lab, "later"), []).append(v[i[k:]])
    for (lab, part), v in G.items(): x = np.concatenate(v); put(f"warm.ships.{lab}_{part}_{w_}", x.mean(), "pages", f"S1b/out: ten zones, {'first quarter of the queries of a zone' if part == 'first' else 'the other three quarters'}, {lab}, {tag}, {len(x)} queries")
# ---- the changed log on the ship tracks in pages, beside equal codes in their best order, which knows the usual log
if "ais9" in R:
    for tag, f_, w_ in (("L/4", "1/4", "quarter"), ("L/2", "1/2", "half")):
        S_ = R["ais9"]["budgets"]["ais9"][tag]; e = min((pages("ais9", f"{t}:eqv:{S_}:b") for t in "BHR"), key=lambda v: v.mean()); put(f"change.ships_equal_usual_{w_}_pages", e.mean(), "pages", f"S1b/out/result.json: ais9, equal bits in the best order, usual log, {tag}")
        for r in csv.DictReader(open(f"{D}/change.csv")):
            if r["set"] == "Ship tracks" and r["share"] == f_ and r["what"].startswith("log of one"): put(f"change.ships_other{'_hilbert' if 'Hilbert' in r['index'] else ''}_{w_}_pages", float(r["ours"]), "pages", f"csv/change.csv: {f_}, {r['index']}, log of one family"); put(f"change.ships_equal_hilbert_{w_}_pages", float(r["other"]), "pages", f"csv/change.csv: {f_}, equal bits on a Hilbert curve")
            if r["set"] == "Ship tracks" and r["share"] == f_ and r["what"].startswith("right log"): put(f"change.ships_usual_{w_}_pages", float(r["ours"]), "pages", f"csv/change.csv: {f_}, ours with the usual log")
    for w_, f_ in (("quarter", "1/4"), ("half", "1/2")):
        for lab, k in (("ours, usual log", "usual"), ("ours, other log", "other"), ("ours on a Hilbert curve, other log", "other_hilbert"), ("equal bits, usual log", "equal_usual"), ("equal bits on a Hilbert curve", "equal_hilbert")): row("change_pages.csv", set="Ship tracks", share=f_, bar=lab, pages=K[f"change.ships_{k}_{w_}_pages"]["value"], status="final")
# ---- pages at each of the seven budgets, and ours against the better index without codes and the best other code there
M = list(csv.DictReader(open(f"{D}/memory.csv"))); LAB = ((1 / 16, "1_16"), (1 / 12, "1_12"), (1 / 8, "1_8"), (1 / 4, "1_4"), (3 / 8, "3_8"), (1 / 2, "1_2"), (3 / 4, "3_4"), (1.0, "1_1"))
for name, (n_, _) in SETS.items():
    for kind in ("counting", "fetching"):
        P_ = {}; [P_.setdefault(r["budget"], {}).__setitem__(r["rule"], (float(r["pages"]), float(r["share"]))) for r in M if r["set"] == name and r["kind"] == kind]
        if len(P_) < 5: continue
        for b_, q in P_.items():
            sh = next(iter(q.values()))[1]; lab = min(LAB, key=lambda t: abs(np.log(t[0] / sh)))[1]
            for ru, (v, _) in q.items(): put(f"curve.{n_}.{kind}.{ru}_{lab}", v, "pages", f"csv/memory.csv: {name}, {kind}, {ru}, {b_} bits, share {sh:.3f}")
            if "ours" in q and "bare" in q: put(f"curve.{n_}.{kind}.over_bare_{lab}", q["ours"][0] / max(q["bare"][0], 1e-9), "ratio", f"csv/memory.csv: {name}, {kind}, ours / better index without codes, {b_} bits"); row("curve.csv", set=name, kind=kind, bits=b_, share=sh, ours=q["ours"][0], bare=q["bare"][0], code=q.get("code", ("",))[0], equal=q.get("equal", ("",))[0], ours_over_bare=q["ours"][0] / max(q["bare"][0], 1e-9), ours_over_code=q["ours"][0] / max(q["code"][0], 1e-9) if "code" in q else "", status="final")
# ---- blocks that a request makes the index look at
if "gbif8" in R:
    S_ = R["gbif8"]["budgets"]["gbif8"]["L/2"]; [put(f"looks.gbif.{lab}", round(by["gbif8"][f"{t}:{r}:{S_}:b"]["blocks"]), "blocks", f"S1a/out/result.json: {t}:{r}, blocks whose codes a request compares") for t, r, lab in (("P", "auto", "price"), ("H", "auto", "hilbert"), ("B", "col2", "log"))]; put("looks.gbif.all", np.ceil(R["gbif8"]["facts"]["gbif8"]["n"] / 512), "blocks", "boxes / 512"); put("few.gbif.queries", float((Z["gbif8"]["gbif8|answers"] <= .01 * R["gbif8"]["facts"]["gbif8"]["n"]).sum()), "count", "S1a: requests with at most one percent of the boxes as answer")
# ---- cold disk, more than the means
for d, n_, pk in (("gbif50", "scale50", "GBIF, 50 million"), ("ais9", "ships", "Ship tracks")):
    p = f"{S}/S2/out/{d}"; J = json.load(open(f"{p}/result.json")); z = np.load(f"{p}/per_query.npz"); C = {r["method"]: r for r in J["rows"]}; o = J["part"]["ours"]; t, zo = J["part"]["none"]; oth = min(J["part"]["other"], key=lambda m: C[m]["us_mean"]); us = lambda m: z[f"{m}|us"].astype(float) / 1e3; rq = lambda m: z[f"{m}|requests"].astype(float); c = next(r for r in csv.DictReader(open(f"{D}/cost.csv")) if r["set"] == pk); src = f"S2/out/{d}"
    put(f"cold.{n_}.v11.budget_percent", 100 * float(c["budget_bits"]) / float(c["packed_bits"]), "percent", "csv/cost.csv: budget / packed size in the order of the log"); put(f"cold.{n_}.v11.cache_of_packed_percent", 100 * float(t.split(":")[-1]) / C[t]["row_bytes_per_box"], "percent", src + ": page cache of the R-tree / packed boxes"); put(f"cold.{n_}.v11.tree_from_cache_percent", 100 * (1 - C[t]["disk_pages"] / C[t]["pages"]), "percent", src + ": pages of the R-tree found in its cache"); put(f"cold.{n_}.v11.tree_touched_pages", C[t]["pages"], "pages", src); put(f"cold.{n_}.v11.tree_read_pages", C[t]["disk_pages"], "pages", src + ": pages of the R-tree read from the disk, those in its cache not counted"); put(f"cold.{n_}.v11.zone_read_pages", C[zo]["disk_pages"], "pages", src)
    for lab, m in (("ours", o), ("code", oth), ("tree", t), ("zone", zo), ("equal", J["part"]["equal"])): v, r = us(m), rq(m); q0 = r == 0; row("cold_detail.csv", set=pk, rule=lab, method=m, mean_ms=v.mean(), median_ms=float(np.median(v)), no_read_percent=100 * float(q0.mean()), no_read_ms=float(v[q0].mean()) if q0.any() else "", requests=r.mean(), ours_faster_percent=100 * float((us(o) < v).mean()) if m != o else "", status="final"); put(f"cold.{n_}.v11.{lab}_no_read_percent", 100 * q0.mean(), "percent", src); q0.any() and put(f"cold.{n_}.v11.{lab}_no_read_ms", v[q0].mean(), "ms", src + ": mean time of the queries without a read"); m != o and put(f"cold.{n_}.v11.ours_faster_than_{lab}_percent", 100 * (us(o) < v).mean(), "percent", src)
# ---- what stays open when the codes are as large as the packed boxes: answers whose values share a cell with a limit
for s_, n_ in (("gbif8", "gbif"), ("gull_f", "gulls")):
    if s_ not in R: continue
    q = [r for m, r in by[s_].items() if m.startswith("P:auto:")]; r = max(q, key=lambda r: r["bits_per_box"]); put(f"open.{n_}.ours_1_1", r["open"], "boxes", f"{SRC[s_]}: {r['method']}, open boxes per query"); put(f"open.{n_}.ours_1_1_no_answer", r.get("wrong_open", 0), "boxes", f"{SRC[s_]}: {r['method']}, open boxes that are no answer")
# ---- how many more doublings until our codes on the gull tracks would be as long as the packed box, at the measured rates
if all(k in K for k in ("need.gulls.ours", "need.gulls.packed", "need.gulls.slope_ours", "need.gulls.slope_packed")): put("need.gulls.doublings_left", (K["need.gulls.packed"]["value"] - K["need.gulls.ours"]["value"]) / (K["need.gulls.slope_ours"]["value"] - K["need.gulls.slope_packed"]["value"]), "doublings", "csv/need.csv and growth_slopes.csv: (packed - ours) / (slope of ours - slope of the packed box)")
o_ = list(csv.DictReader(open(f"{D}/orders.csv"))) if os.path.isfile(f"{D}/orders.csv") and "orders.csv" not in TAB else TAB.get("orders.csv", []); h_ = [r for r in o_ if r["order"] == "hilbert"]; put("orders.cases", len(h_), "count", "csv/orders.csv: sets x budgets"); put("orders.hilbert_better", sum(float(r["high"]) < 1 for r in h_), "count", "csv/orders.csv: interval of curve / grouping below 1"); put("orders.price_better", sum(float(r["low"]) > 1 for r in h_), "count", "csv/orders.csv: interval of curve / grouping above 1")
# ---- the comparisons that were fixed before the runs, with their outcome (a table for the supplement)
rows_ = lambda f: list(csv.DictReader(open(f"{D}/{f}"))) if os.path.isfile(f"{D}/{f}") else []
def fixed(what, limit, good, bad, cells, need):
    """cells: {column: (ratio, low, high) or None}; reached if every column of `need` is there and at most `good`; failed if one of them is above `bad`"""
    v = [cells.get(c) for c in need]; miss = any(x is None for x in v); out = "open" if miss else "failed" if any(x[0] > bad for x in v) else "reached" if all(x[0] <= g for x, g in zip(v, good)) else "not reached"; row("fixed.csv", comparison=what, criterion=limit, **{c: "" if cells.get(c) is None else f"{cells[c][0]:.2f} [{cells[c][1]:.2f}, {cells[c][2]:.2f}]" for c in ("gbif", "ships", "windows", "gulls")}, outcome=out, status="final")
t3 = lambda r: (float(r["ratio"]), float(r["low"]), float(r["high"])) if r else None
for tag, w_ in (("L/4", "a quarter"), ("L/2", "half")):
    ce = lambda a: {n_: t3(rr(name, tag, a)) for name, (n_, _) in SETS.items()}   # noqa: B023
    fixed(f"Pages, {w_}: ours / best other code", "at most 0.80 on GBIF and on both ship sets", (.8, .8, .8), 99, ce("best other code"), ("gbif", "ships", "windows")); TAB["fixed.csv"][-1]["outcome"] = "failed" if (lambda c: c["gbif"] and c["gbif"][0] > .95 or (c["ships"] and c["windows"] and min(c["ships"][0], c["windows"][0]) > .95))(ce("best other code")) else TAB["fixed.csv"][-1]["outcome"]
    fixed(f"Pages, {w_}: ours / better index without codes", "at most 0.50 on GBIF and on the ship tracks", (.5, .5), .9, ce("no codes"), ("gbif", "ships")); fixed(f"Pages, {w_}: ours / best published index", "at most 0.50 on GBIF and on the ship tracks", (.5, .5), .9, ce("best published method"), ("gbif", "ships"))
cr = {(r["set"], r["against"]): r for r in rows_("cold_ratios.csv") if r["measure"] == "time"}
for a, lim, bad in (("best other code", .8, .95), ("no codes", .5, 99)): fixed(f"Time from a cold disk, half: ours / {'best other code' if a[0] == 'b' else 'better index without codes'}", f"at most {lim:.2f}", (lim, lim), bad, {n_: t3(cr.get((s, a))) for s, n_ in (("GBIF, 50 million", "gbif"), ("Ship tracks", "ships"))}, ("gbif", "ships"))
for tag, w_ in (("1/4", "a quarter"), ("1/2", "half")):
    ch = {(r["set"], r["share"], r["index"], r["what"][:3]): r for r in rows_("change.csv")}; fixed(f"Pages, {w_}: old requests in the log / requests of the test years", "at most 1.25", (1.25,), 2.0, dict(gbif=t3(ch.get(("GBIF records", tag, "ours", "log")))), ("gbif",)); fixed(f"Pages, {w_}: log of one kind of query, ours / equal bits on a Hilbert curve", "at most 1.25", (1.25,), 1.5, dict(ships=t3(ch.get(("Ship tracks", tag, "ours", "log")))), ("ships",))
nr = {(r["set"], r["against"]): r for r in rows_("need_ratios.csv")}; ok = lambda r: t3(r) if r and r["ratio"] not in ("", "nan") else None
for a, nm in (("equal", "equal bits"), ("code", "one weight per dimension")): fixed(f"Bits for one page per query: ours / {nm}", "at most 0.85" if a == "equal" else "below 1", (.85 if a == "equal" else 1.0,) * 3, .95 if a == "equal" else 99, {n_: ok(nr.get((name, a))) for name, (n_, _) in SETS.items() if n_ == "gulls"}, ("gulls",)); TAB["fixed.csv"][-1]["outcome"] += ", decided on the gull tracks only (GBIF: no index reaches one page within the packed size; ship tracks: the run ended before all budgets were counted)"
nb_ = f"{S}/N08b/out/result.json"
if os.path.isfile(nb_): j_ = json.load(open(nb_)); put("repro.quick_minutes", float(np.ceil(j_["minutes"])), "minutes", f"N08b/out/result.json: the readers' notebook in Colab on {j_['allowed']} processors, {j_['minutes']} minutes, rounded up")
for t, q in TAB.items():
    with open(os.path.join(D, t), "w", newline="") as f: h = list(dict.fromkeys(k for r in q for k in r)); w = csv.DictWriter(f, h, restval=""); w.writeheader(); w.writerows(q)
json.dump(K, open(KP, "w"), indent=0); print(len(K), "keys now;", {t: len(q) for t, q in TAB.items()})
