"""Evaluation of BOX-S3_second_sample (rules: PLAN_S3.md, points 5 to 8; written before the run). usage: eval_s3.py FOLDER [OUT.csv]      FOLDER holds out/result.json, weekly.npz, per_query.npz
Ratio of means over all test requests, 95 percent interval from 10,000 bootstrap samples of whole calendar weeks (seed 1), as in eval_short.py with the web pages of the list. Ours takes the page form that the log chose, a rival the better one on the test requests, for each measure anew."""
import csv, json, sys
import numpy as np
D = sys.argv[1] + "/"; OUT = sys.argv[2] if len(sys.argv) > 2 else sys.argv[1] + "/eval.csv"; J = json.load(open(D + "result.json")); W, Z = np.load(D + "weekly.npz"), np.load(D + "per_query.npz"); W, Z = {k: W[k] for k in W.files}, {k: Z[k] for k in Z.files}
SIZE = {12: "1/8", 23: "1/4", 46: "1/2"}; MEAS = {"pages": "pages", "near": "read operations"}; MAIN = ("eqv", "rot2", "col2"); MORE = ("eqs", "iq", "asym", "atree", "var", "rotem", "all", "epr")
PRINTED = {("price", "best other rule", 12, "pages"): "0.45 [0.40, 0.52]", ("price", "best other rule", 23, "pages"): "0.36 [0.28, 0.47]", ("price", "best other rule", 46, "pages"): "0.71 [0.56, 0.92]", ("price", "no codes", 12, "pages"): "0.59 [0.47, 0.87]", ("price", "no codes", 23, "pages"): "0.93 [0.71, 1.28]", ("price", "no codes", 46, "pages"): "0.95 [0.66, 1.43]",
           ("price", "CR-tree", 23, "pages"): "0.14 [0.09, 0.27]", ("price", "CR-tree", 46, "pages"): "0.54 [0.37, 0.86]", ("price", "zone maps", 23, "pages"): "0.22 [0.14, 0.41]", ("price", "zone maps", 46, "pages"): "1.00 [0.73, 1.42]", ("price", "query-driven blocks", 23, "pages"): "0.32 [0.20, 0.61]", ("price", "query-driven blocks", 46, "pages"): "0.39 [0.24, 0.68]",
           ("price", "best other rule", 23, "near"): "1.06 [0.81, 1.34]", ("price", "best other rule", 46, "near"): "0.69 [0.61, 0.79]", ("price", "no codes", 12, "near"): "1.81 [1.18, 2.89]", ("price", "no codes", 23, "near"): "1.62 [1.01, 2.71]", ("price", "no codes", 46, "near"): "2.20 [1.76, 2.89]", ("curve", "no codes", 23, "pages"): "1.06 [0.78, 1.52]", ("curve", "no codes", 46, "pages"): "0.72 [0.53, 1.06]",
           ("curve alone", "learned weight, same blocks", 23, "pages"): "0.57 [0.49, 0.63]", ("curve alone", "learned weight, same blocks", 46, "pages"): "0.70 [0.60, 0.84]"}
def boot(x, y, k=10000, seed=1): g = np.random.default_rng(seed); U = len(x); w = g.multinomial(U, np.full(U, 1 / U), size=k); r = (w @ x) / np.maximum(w @ y, 1e-9); return float(x.sum() / max(y.sum(), 1e-9)), float(np.quantile(r, .025)), float(np.quantile(r, .975))
rows = []; verdict = lambda t: "fewer" if t[2] < 1 else "more" if t[1] > 1 else "not clear"
for s in [x for x in ("gbifA", "gbifB") if x in J["sets"]]:
    n = W[s + "|requests"]; N = int(n.sum()); kept = {r["method"] + r.get("mark", ""): r["kept"] for r in J["sets"][s]}; wk = Z[s + "|week"]; ix = np.unique(wk, return_inverse=True)[1]; U = len(n); F = J["facts"][s]
    print(f"\n===== {s}: log {F['log']} {F['train']} requests, test {F['asked']} {N} requests in {U} weeks; left out: {F['left_out']}"); print("checks:", J["checks"].get(s), "| wrong:", J["wrong"].get(s))
    def own(t, b, me, rule="auto", mark=""): m = f"{t}:{rule}:{b}:b{mark}"; return f"{m}|{'c' if kept[m][:4] == 'cols' else 'r'}{me}"
    def best(keys): keys = [k for k in keys if f"{s}|{k}" in W]; return min(keys, key=lambda k: W[f"{s}|{k}"].sum()) if keys else None
    def rule(b, me, rules, orders="BHR", mark=""): return best([f"{t}:{r}:{b}:b{mark}|{f}{me}" for t in orders for r in rules for f in "rc"])
    def perq(k, me): m, nm = k.split("|"); return Z[f"{s}|{m}|{nm}5"] / 5 if ":b" not in m else Z.get(f"{s}|{m}|{nm}")
    for b in (12, 23, 46):
        for me in MEAS:
            riv = {"best other rule": rule(b, me, MAIN + (MORE if b == 46 else ())), "no codes": best([f"tree:{b}|{me}", f"zone:{b}|{me}"]), "CR-tree": best([f"crtree:{b}|{me}"]), "zone maps": best([f"zonemap:{b}|{me}"]), "query-driven blocks": best([f"qdtree:{b}|{me}"]), "R-tree, cache": best([f"tree:{b}|{me}"]), "block index, cache": best([f"zone:{b}|{me}"])}
            for who, t in (("price", "P"), ("curve", "H")):
                if f"{t}:auto:{b}:b" not in kept: continue
                o = own(t, b, me); x = W[f"{s}|{o}"]
                for name, k in riv.items():
                    if not k: continue
                    y = W[f"{s}|{k}"]; r = boot(x, y); q = dict(set=s, size=SIZE[b], measure=MEAS[me], ours=who, against=name, which=k, ours_mean=x.sum() / N, other_mean=y.sum() / N, ratio=r[0], low=r[1], high=r[2], verdict=verdict(r), printed=PRINTED.get((who, name, b, me), ""), weeks=U, requests=N); u, v = perq(o, me), perq(k, me)
                    if u is not None and v is not None:
                        q.update(ours_fewer=100 * float((u < v - 1e-6).mean()), other_fewer=100 * float((v < u - 1e-6).mean()), ours_median=float(np.median(u)), other_median=float(np.median(v))); f = Z[s + "|first"] == 1; d = boot(np.bincount(ix[f], u[f], U), np.bincount(ix[f], v[f], U)); q.update(different_only=f"{d[0]:.2f} [{d[1]:.2f}, {d[2]:.2f}]")
                        if me == "pages" and name in ("best other rule", "no codes"): L = Z[s + "|limited"]; q["by_limits"] = "; ".join(f"{h}: {z[0]:.2f} [{z[1]:.2f}, {z[2]:.2f}] of {int(c.sum())}" for h in (1, 2, 3, 4) for c in [L == h if h < 4 else L >= 4] for z in [boot(np.bincount(ix[c], u[c], U), np.bincount(ix[c], v[c], U))])
                    rows.append(q)
            if me == "pages" and f"H:autou:{b}:b" in kept: x, k = W[f"{s}|{own('H', b, me, 'autou')}"], best([f"H:col2:{b}:b|{f}{me}" for f in "rc"]); y = W[f"{s}|{k}"]; r = boot(x, y); rows.append(dict(set=s, size=SIZE[b], measure=MEAS[me], ours="curve alone", against="learned weight, same blocks", which=k, ours_mean=x.sum() / N, other_mean=y.sum() / N, ratio=r[0], low=r[1], high=r[2], verdict=verdict(r), printed=PRINTED.get(("curve alone", "learned weight, same blocks", b, me), ""), weeks=U, requests=N))
            for who, t in (("price", "P"), ("curve", "H")):
                if me == "pages" and f"{t}:auto:{b}:b whole log" in kept:
                    x = W[f"{s}|{own(t, b, me, mark=' whole log')}"]
                    for name, k in (("ours from 2,048 logged requests", own(t, b, me)), ("learned weight from the whole log", rule(b, me, ("col2",), mark=" whole log")), ("no codes, whole log", best([f"tree:{b} whole log|{me}", f"zone:{b} whole log|{me}"]))): y = W[f"{s}|{k}"]; r = boot(x, y); rows.append(dict(set=s, size=SIZE[b], measure=MEAS[me], ours=who + ", whole log", against=name, which=k, ours_mean=x.sum() / N, other_mean=y.sum() / N, ratio=r[0], low=r[1], high=r[2], verdict=verdict(r), weeks=U, requests=N))
    for q in [r for r in rows if r["set"] == s]:
        extra = f" | fewer pages: ours {q['ours_fewer']:.0f} %, other {q['other_fewer']:.0f} % | medians {q['ours_median']:.4g}, {q['other_median']:.4g} | different boxes {q['different_only']}" if "ours_fewer" in q else ""
        print(f"{q['size']} {q['measure']:15s} {q['ours']:16s} / {q['against']:33s} {q['ours_mean']:8.4g} / {q['other_mean']:8.4g} = {q['ratio']:.3f} [{q['low']:.3f}, {q['high']:.3f}] {q['verdict']:9s} printed {q.get('printed') or '-':18s} {q['which']}{extra}"); q.get("by_limits") and print("      by number of limited dimensions:", q["by_limits"])
head = list(dict.fromkeys(k for r in rows for k in r))
with open(OUT, "w", newline="") as h: w = csv.DictWriter(h, head, restval=""); w.writeheader(); w.writerows(rows)
print(len(rows), "rows ->", OUT)
